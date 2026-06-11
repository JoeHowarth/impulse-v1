//! Runtime LUT loader and interpolator; see `orbital-spec.md` section 5.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use super::route_precompute::{CandidateSample, FrontierTable, RouteTable};
use super::strategic_graph_def::RouteId;
use crate::orbital_mechanics::lambert::TransferDirection;

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
pub enum RouteMode {
    Minimal,
    Normal,
    High,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RouteSample {
    pub tof: f64,
    pub dv_total: f64,
    pub dv_depart: f64,
    pub dv_arrive: f64,
    pub window_efficiency: f64,
    pub residual: f64,
    pub iterations: f64,
    pub branch: TransferDirection,
    pub fallback_used: bool,
}

#[derive(Debug, Clone)]
pub struct BudgetQueryResult {
    pub min_dv: CandidateSample,
    pub fastest_within_budget: Option<CandidateSample>,
    pub balanced: CandidateSample,
}

#[derive(Debug, Clone)]
pub struct RouteLeg {
    pub from: String,
    pub to: String,
    pub table: RouteTable,
}

#[derive(Debug, Clone, Default)]
pub struct MultiRoute {
    pub legs: Vec<RouteLeg>,
    pub zero_rev_only: bool,
    pub allow_long_way: bool,
}

#[derive(Debug, Clone)]
pub struct LegSample {
    pub leg_index: usize,
    pub sample: RouteSample,
}

#[derive(Debug, Clone)]
pub struct ComposedRoute {
    pub total_tof: f64,
    pub total_dv: f64,
    pub legs: Vec<LegSample>,
    pub had_fallback: bool,
    pub max_residual: f64,
    pub is_healthy: bool,
    pub unhealthy_reason: Option<String>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct RouteDB {
    pub routes: HashMap<RouteId, RouteTable>,
    pub t0: f64,
}

impl RouteDB {
    pub fn from_tables(tables: Vec<RouteTable>, t0: f64) -> Result<Self, String> {
        let mut routes = HashMap::new();
        for table in tables {
            if routes.contains_key(&table.route_id) {
                return Err(format!("duplicate route table id {}", table.route_id));
            }
            routes.insert(table.route_id.clone(), table);
        }
        Ok(Self { routes, t0 })
    }

    pub fn query_route(
        &self,
        route_id: &RouteId,
        mode: RouteMode,
        t_now: f64,
    ) -> Option<RouteSample> {
        let table = self.routes.get(route_id)?;
        sample_table(table, mode, self.t0, t_now)
    }
}

/// Query a Pareto-frontier table by delta-v budget.
pub fn query_frontier_budget(
    table: &FrontierTable,
    t0: f64,
    t_now: f64,
    dv_budget: f64,
    alpha_balanced: f64,
) -> Option<BudgetQueryResult> {
    if table.departure_offsets.is_empty() || table.fronts.is_empty() {
        return None;
    }
    let phase = wrap_phase(t_now - t0, table.synodic_period);
    if let Some((i0, i1, _u)) = bracket(&table.departure_offsets, phase, table.synodic_period) {
        let r0 = budget_from_front(&table.fronts[i0], dv_budget, alpha_balanced);
        let r1 = budget_from_front(&table.fronts[i1], dv_budget, alpha_balanced);
        return pick_better_budget(r0, r1);
    }
    // fallback to nearest
    let (idx, _) = nearest_departure(&table.departure_offsets, phase, table.synodic_period)?;
    budget_from_front(table.fronts.get(idx)?, dv_budget, alpha_balanced)
}

fn budget_from_front(
    frontier: &[CandidateSample],
    dv_budget: f64,
    alpha_balanced: f64,
) -> Option<BudgetQueryResult> {
    if frontier.is_empty() {
        return None;
    }
    let min_dv = frontier.first().cloned().unwrap();
    let fastest_within_budget = frontier
        .iter()
        .rev()
        .find(|c| c.dv_total <= dv_budget)
        .cloned();
    let min_tof = frontier.iter().map(|c| c.tof).fold(f64::INFINITY, f64::min);
    let score = |c: &CandidateSample| {
        alpha_balanced * (c.tof / min_tof) + (1.0 - alpha_balanced) * (c.dv_total / min_dv.dv_total)
    };
    let balanced = frontier
        .iter()
        .min_by(|a, b| score(a).partial_cmp(&score(b)).unwrap_or(std::cmp::Ordering::Equal))
        .cloned()
        .unwrap_or(min_dv.clone());
    Some(BudgetQueryResult {
        min_dv,
        fastest_within_budget,
        balanced,
    })
}

fn pick_better_budget(a: Option<BudgetQueryResult>, b: Option<BudgetQueryResult>) -> Option<BudgetQueryResult> {
    match (a, b) {
        (Some(x), Some(y)) => {
            match (x.fastest_within_budget.as_ref(), y.fastest_within_budget.as_ref()) {
                (Some(fx), Some(fy)) => {
                    if fx.tof <= fy.tof { Some(x) } else { Some(y) }
                }
                (Some(_), None) => Some(x),
                (None, Some(_)) => Some(y),
                (None, None) => {
                    if x.min_dv.dv_total <= y.min_dv.dv_total { Some(x) } else { Some(y) }
                }
            }
        }
        (Some(x), None) => Some(x),
        (None, Some(y)) => Some(y),
        (None, None) => None,
    }
}

/// Query a raw RouteTable without needing a RouteDB.
pub fn sample_table(
    table: &RouteTable,
    mode: RouteMode,
    t0: f64,
    t_now: f64,
) -> Option<RouteSample> {
    let mtable = match mode {
        RouteMode::Minimal => &table.minimal,
        RouteMode::Normal => &table.normal,
        RouteMode::High => &table.high,
    };

    let phase = wrap_phase(t_now - t0, table.synodic_period);
    let (i0, i1, u) = bracket(&mtable.departure_offsets, phase, table.synodic_period)?;

    let lerp = |xs: &[f64]| xs[i0] + u * (xs[i1] - xs[i0]);

    let tof = lerp(&mtable.tof);
    let dv_total = lerp(&mtable.dv_total);
    let dv_depart = lerp(&mtable.dv_depart);
    let dv_arrive = lerp(&mtable.dv_arrive);
    let residual = lerp(&mtable.residual);
    let iterations = mtable.iterations[i0] as f64
        + u * (mtable.iterations[i1] as f64 - mtable.iterations[i0] as f64);
    // Branch: pick nearer endpoint to avoid interpolating enums.
    let branch = if u < 0.5 {
        mtable.branch[i0]
    } else {
        mtable.branch[i1]
    };
    let fallback_used = if u < 0.5 {
        mtable.fallback_used[i0]
    } else {
        mtable.fallback_used[i1]
    };
    let dv_best = mtable
        .dv_total
        .iter()
        .cloned()
        .fold(f64::INFINITY, f64::min);
    let window_efficiency = dv_best / dv_total;

    Some(RouteSample {
        tof,
        dv_total,
        dv_depart,
        dv_arrive,
        window_efficiency,
        residual,
        iterations,
        branch,
        fallback_used,
    })
}

fn wrap_phase(dt: f64, period: f64) -> f64 {
    let mut p = dt % period;
    if p < 0.0 {
        p += period;
    }
    p
}

fn bracket(samples: &[f64], phase: f64, period: f64) -> Option<(usize, usize, f64)> {
    if samples.is_empty() {
        return None;
    }
    for idx in 0..samples.len() - 1 {
        let a = samples[idx];
        let b = samples[idx + 1];
        if phase >= a && phase <= b {
            let u = if b != a { (phase - a) / (b - a) } else { 0.0 };
            return Some((idx, idx + 1, u));
        }
    }
    // wrap end to start using period offset
    let a = samples[samples.len() - 1];
    let b = samples[0] + period;
    if phase >= a && phase <= b {
        let u = if b != a { (phase - a) / (b - a) } else { 0.0 };
        return Some((samples.len() - 1, 0, u));
    }
    None
}

fn nearest_departure(samples: &[f64], phase: f64, period: f64) -> Option<(usize, f64)> {
    if samples.is_empty() {
        return None;
    }
    let mut best_idx = 0;
    let mut best_dist = f64::INFINITY;
    for (i, &s) in samples.iter().enumerate() {
        let mut d = (phase - s).abs();
        // consider wrap
        d = d.min((phase - (s + period)).abs());
        d = d.min((phase - (s - period)).abs());
        if d < best_dist {
            best_dist = d;
            best_idx = i;
        }
    }
    Some((best_idx, best_dist))
}

/// Validate that legs are contiguous (to matches next from) and non-empty.
pub fn validate_multi_route(route: &MultiRoute) -> Result<(), String> {
    if route.legs.is_empty() {
        return Err("multi-route has no legs".into());
    }
    for window in route.legs.windows(2) {
        let a = &window[0];
        let b = &window[1];
        if a.to != b.from {
            return Err(format!(
                "leg {}->{} does not connect to next leg {}->{}",
                a.from, a.to, b.from, b.to
            ));
        }
        if a.table.central_body != b.table.central_body {
            return Err(format!(
                "leg {} and {} central bodies differ ({} vs {})",
                a.table.route_id, b.table.route_id, a.table.central_body, b.table.central_body
            ));
        }
    }
    Ok(())
}

pub fn multi_route_from_legs(legs: Vec<RouteLeg>) -> MultiRoute {
    let zero_rev_only = legs.iter().all(|l| l.table.zero_rev_only);
    let allow_long_way = legs.iter().any(|l| l.table.allow_long_way);
    MultiRoute {
        legs,
        zero_rev_only,
        allow_long_way,
    }
}

pub fn best_sample_under_budget(
    table: &RouteTable,
    mode: RouteMode,
    budget: f64,
) -> Option<RouteSample> {
    let mtable = match mode {
        RouteMode::Minimal => &table.minimal,
        RouteMode::Normal => &table.normal,
        RouteMode::High => &table.high,
    };
    let mut best: Option<(usize, RouteSample)> = None;
    for (i, &dv) in mtable.dv_total.iter().enumerate() {
        if dv > budget {
            continue;
        }
        let sample = RouteSample {
            tof: mtable.tof[i],
            dv_total: dv,
            dv_depart: mtable.dv_depart[i],
            dv_arrive: mtable.dv_arrive[i],
            window_efficiency: mtable
                .dv_total
                .iter()
                .cloned()
                .fold(f64::INFINITY, f64::min)
                / dv,
            residual: mtable.residual[i],
            iterations: mtable.iterations[i] as f64,
            branch: mtable.branch[i],
            fallback_used: mtable.fallback_used[i],
        };
        let better = match &best {
            None => true,
            Some((_, b)) => dv < b.dv_total || (dv == b.dv_total && sample.tof < b.tof),
        };
        if better {
            best = Some((i, sample));
        }
    }
    best.map(|(_, s)| s)
}

/// Compose multiple legs, accumulating TOF/dV; returns samples per leg and summary flags.
pub fn compose_legs(route: &MultiRoute, mode: RouteMode, t0: f64) -> Option<ComposedRoute> {
    compose_legs_with_limits(route, mode, t0, 1e-5, true)
}

pub fn compose_legs_with_limits(
    route: &MultiRoute,
    mode: RouteMode,
    t0: f64,
    residual_limit: f64,
    allow_fallback: bool,
) -> Option<ComposedRoute> {
    validate_multi_route(route).ok()?;
    let mut t_cur = t0;
    let mut legs_out = Vec::new();
    let mut total_dv = 0.0;
    let mut total_tof = 0.0;
    let mut max_residual: f64 = 0.0;
    let mut had_fallback = false;
    let mut unhealthy_reason: Option<String> = None;

    for (idx, leg) in route.legs.iter().enumerate() {
        let sample = sample_table(&leg.table, mode, 0.0, t_cur)?;
        total_dv += sample.dv_total;
        total_tof += sample.tof;
        t_cur += sample.tof;
        max_residual = max_residual.max(sample.residual);
        had_fallback |= sample.fallback_used;
        if unhealthy_reason.is_none() {
            if sample.residual > residual_limit {
                unhealthy_reason = Some(format!(
                    "residual {} exceeds limit {}",
                    sample.residual, residual_limit
                ));
            } else if sample.fallback_used && !allow_fallback {
                unhealthy_reason = Some("fallback solution used".into());
            }
        }
        legs_out.push(LegSample {
            leg_index: idx,
            sample,
        });
    }

    Some(ComposedRoute {
        total_tof,
        total_dv,
        legs: legs_out,
        had_fallback,
        max_residual,
        is_healthy: unhealthy_reason.is_none(),
        unhealthy_reason,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbital_mechanics::lambert::TransferDirection;

    #[test]
    fn from_tables_rejects_duplicate_ids() {
        let t = RouteTable {
            route_id: "r".into(),
            central_body: "C".into(),
            zero_rev_only: true,
            allow_long_way: true,
            synodic_period: 10.0,
            minimal: super::super::route_precompute::ModeTable::default(),
            normal: Default::default(),
            high: Default::default(),
        };
        let dup = RouteDB::from_tables(vec![t.clone(), t], 0.0);
        assert!(dup.is_err());
    }

    #[test]
    fn interpolation_wraps_and_picks_branch() {
        let table = RouteTable {
            route_id: "r".into(),
            central_body: "C".into(),
            zero_rev_only: true,
            allow_long_way: true,
            synodic_period: 10.0,
            minimal: super::super::route_precompute::ModeTable {
                departure_offsets: vec![0.0, 10.0],
                tof: vec![10.0, 20.0],
                dv_total: vec![10.0, 20.0],
                dv_depart: vec![4.0, 6.0],
                dv_arrive: vec![6.0, 14.0],
                residual: vec![0.0, 0.0],
                iterations: vec![5, 7],
                branch: vec![TransferDirection::ShortWay, TransferDirection::LongWay],
                fallback_used: vec![false, true],
            },
            normal: Default::default(),
            high: Default::default(),
        };
        let mut db = RouteDB::default();
        db.routes.insert("r".into(), table);

        let sample = db
            .query_route(&"r".into(), RouteMode::Minimal, 5.0)
            .expect("sample");
        assert!((sample.dv_total - 15.0).abs() < 1e-6);
        assert_eq!(sample.branch, TransferDirection::LongWay); // u == 0.5 -> choose upper
        assert!((sample.iterations - 6.0).abs() < 1e-6);
    }

    #[test]
    fn bracket_wraps_end_to_start() {
        let samples = vec![0.0, 3.0, 6.0];
        let (i0, i1, u) = bracket(&samples, 2.5, 9.0).unwrap();
        assert_eq!((i0, i1), (0, 1));
        assert!(u > 0.8 && u < 0.9);

        let (i0b, i1b, ub) = bracket(&samples, 8.0, 9.0).unwrap();
        assert_eq!((i0b, i1b), (2, 0)); // wrap last to first
        assert!(ub > 0.5);
    }

    fn simple_mode_table(
        tof: f64,
        dv: f64,
        fallback: bool,
    ) -> super::super::route_precompute::ModeTable {
        super::super::route_precompute::ModeTable {
            departure_offsets: vec![0.0, 10.0],
            tof: vec![tof, tof],
            dv_total: vec![dv, dv],
            dv_depart: vec![dv * 0.4, dv * 0.4],
            dv_arrive: vec![dv * 0.6, dv * 0.6],
            residual: vec![0.0, 0.0],
            iterations: vec![1, 1],
            branch: vec![TransferDirection::ShortWay, TransferDirection::ShortWay],
            fallback_used: vec![fallback, fallback],
        }
    }

    #[test]
    fn compose_two_legs_accumulates() {
        let leg1 = RouteLeg {
            from: "A".into(),
            to: "B".into(),
            table: RouteTable {
                route_id: "leg1".into(),
                central_body: "C".into(),
                zero_rev_only: true,
                allow_long_way: true,
                synodic_period: 100.0,
                minimal: simple_mode_table(10.0, 1.0, false),
                normal: Default::default(),
                high: Default::default(),
            },
        };
        let leg2 = RouteLeg {
            from: "B".into(),
            to: "C".into(),
            table: RouteTable {
                route_id: "leg2".into(),
                central_body: "C".into(),
                zero_rev_only: true,
                allow_long_way: true,
                synodic_period: 100.0,
                minimal: simple_mode_table(20.0, 2.0, true),
                normal: Default::default(),
                high: Default::default(),
            },
        };
        let multi = MultiRoute {
            legs: vec![leg1, leg2],
            zero_rev_only: true,
            allow_long_way: true,
        };
        let composed =
            compose_legs_with_limits(&multi, RouteMode::Minimal, 0.0, 1e-5, true).expect("compose");
        assert!((composed.total_tof - 30.0).abs() < 1e-6);
        assert!((composed.total_dv - 3.0).abs() < 1e-6);
        assert!(composed.had_fallback);
        assert_eq!(composed.legs.len(), 2);
        assert!(composed.is_healthy);
    }

    #[test]
    fn validate_multi_route_catches_break() {
        let leg1 = RouteLeg {
            from: "A".into(),
            to: "B".into(),
            table: RouteTable {
                route_id: "leg1".into(),
                central_body: "C".into(),
                zero_rev_only: true,
                allow_long_way: true,
                synodic_period: 10.0,
                minimal: simple_mode_table(1.0, 1.0, false),
                normal: Default::default(),
                high: Default::default(),
            },
        };
        let leg2 = RouteLeg {
            from: "X".into(),
            to: "C".into(),
            table: RouteTable {
                route_id: "leg2".into(),
                central_body: "C".into(),
                zero_rev_only: true,
                allow_long_way: true,
                synodic_period: 10.0,
                minimal: simple_mode_table(1.0, 1.0, false),
                normal: Default::default(),
                high: Default::default(),
            },
        };
        let multi = MultiRoute {
            legs: vec![leg1, leg2],
            zero_rev_only: true,
            allow_long_way: true,
        };
        assert!(validate_multi_route(&multi).is_err());
    }

    #[test]
    fn best_sample_under_budget_picks_lowest_dv() {
        let table = RouteTable {
            route_id: "r".into(),
            central_body: "C".into(),
            zero_rev_only: true,
            allow_long_way: true,
            synodic_period: 10.0,
            minimal: super::super::route_precompute::ModeTable {
                departure_offsets: vec![0.0, 5.0, 10.0],
                tof: vec![10.0, 9.0, 8.0],
                dv_total: vec![5.0, 4.0, 6.0],
                dv_depart: vec![2.0, 1.5, 3.0],
                dv_arrive: vec![3.0, 2.5, 3.0],
                residual: vec![0.0, 0.0, 0.0],
                iterations: vec![1, 1, 1],
                branch: vec![
                    TransferDirection::ShortWay,
                    TransferDirection::ShortWay,
                    TransferDirection::ShortWay,
                ],
                fallback_used: vec![false, false, false],
            },
            normal: Default::default(),
            high: Default::default(),
        };
        let s = best_sample_under_budget(&table, RouteMode::Minimal, 4.5).expect("sample");
        assert!((s.dv_total - 4.0).abs() < 1e-6);
        assert!((s.tof - 9.0).abs() < 1e-6);
    }

    #[test]
    fn frontier_budget_query_picks_fastest_under_budget() {
        let frontier = vec![
            CandidateSample {
                tof: 300.0,
                dv_total: 5.0,
                dv_depart: 2.5,
                dv_arrive: 2.5,
                residual: 0.0,
                iterations: 1,
                branch: TransferDirection::ShortWay,
                fallback_used: false,
            },
            CandidateSample {
                tof: 150.0,
                dv_total: 8.0,
                dv_depart: 4.0,
                dv_arrive: 4.0,
                residual: 0.0,
                iterations: 1,
                branch: TransferDirection::ShortWay,
                fallback_used: false,
            },
        ];
        let table = super::super::route_precompute::FrontierTable {
            route_id: "f".into(),
            central_body: "C".into(),
            zero_rev_only: true,
            allow_long_way: true,
            synodic_period: 100.0,
            departure_offsets: vec![0.0],
            fronts: vec![frontier],
        };
        let res = query_frontier_budget(&table, 0.0, 10.0, 7.0, 0.5).unwrap();
        assert_eq!(res.min_dv.dv_total, 5.0);
        assert!(res.fastest_within_budget.is_some());
        assert_eq!(res.fastest_within_budget.unwrap().dv_total, 5.0);

        let res2 = query_frontier_budget(&table, 0.0, 10.0, 8.5, 0.5).unwrap();
        assert_eq!(res2.fastest_within_budget.unwrap().dv_total, 8.0);
    }

    #[test]
    fn budget_query_chooses_nonfallback_across_bracket() {
        // frontier 0: only fallback
        let f0 = vec![CandidateSample {
            tof: 200.0,
            dv_total: 6.0,
            dv_depart: 3.0,
            dv_arrive: 3.0,
            residual: 0.0,
            iterations: 0,
            branch: TransferDirection::ShortWay,
            fallback_used: true,
        }];
        // frontier 1: has a valid Lambert faster under budget
        let f1 = vec![
            CandidateSample {
                tof: 210.0,
                dv_total: 6.0,
                dv_depart: 3.0,
                dv_arrive: 3.0,
                residual: 0.0,
                iterations: 5,
                branch: TransferDirection::ShortWay,
                fallback_used: true,
            },
            CandidateSample {
                tof: 150.0,
                dv_total: 7.0,
                dv_depart: 3.5,
                dv_arrive: 3.5,
                residual: 1e-6,
                iterations: 10,
                branch: TransferDirection::ShortWay,
                fallback_used: false,
            },
        ];
        let table = super::super::route_precompute::FrontierTable {
            route_id: "f".into(),
            central_body: "C".into(),
            zero_rev_only: true,
            allow_long_way: true,
            synodic_period: 100.0,
            departure_offsets: vec![0.0, 10.0],
            fronts: vec![f0, f1],
        };
        let res = query_frontier_budget(&table, 0.0, 9.0, 10.0, 0.5).unwrap();
        assert!(res.fastest_within_budget.is_some());
        assert!(!res.fastest_within_budget.as_ref().unwrap().fallback_used);
    }
}
