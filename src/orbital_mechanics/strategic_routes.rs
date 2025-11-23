//! Runtime LUT loader and interpolator; see `orbital-spec.md` section 5.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use super::route_precompute::RouteTable;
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
pub struct RouteLeg {
    pub from: String,
    pub to: String,
    pub table: RouteTable,
}

#[derive(Debug, Clone, Default)]
pub struct MultiRoute {
    pub legs: Vec<RouteLeg>,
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
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct RouteDB {
    pub routes: HashMap<RouteId, RouteTable>,
    pub t0: f64,
}

impl RouteDB {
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

/// Query a raw RouteTable without needing a RouteDB.
pub fn sample_table(table: &RouteTable, mode: RouteMode, t0: f64, t_now: f64) -> Option<RouteSample> {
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
    let branch = if u < 0.5 { mtable.branch[i0] } else { mtable.branch[i1] };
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
    }
    Ok(())
}

/// Compose multiple legs, accumulating TOF/dV; returns samples per leg and summary flags.
pub fn compose_legs(route: &MultiRoute, mode: RouteMode, t0: f64) -> Option<ComposedRoute> {
    validate_multi_route(route).ok()?;
    let mut t_cur = t0;
    let mut legs_out = Vec::new();
    let mut total_dv = 0.0;
    let mut total_tof = 0.0;
    let mut max_residual: f64 = 0.0;
    let mut had_fallback = false;

    for (idx, leg) in route.legs.iter().enumerate() {
        let sample = sample_table(&leg.table, mode, 0.0, t_cur)?;
        total_dv += sample.dv_total;
        total_tof += sample.tof;
        t_cur += sample.tof;
        max_residual = max_residual.max(sample.residual);
        had_fallback |= sample.fallback_used;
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
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbital_mechanics::lambert::TransferDirection;

    #[test]
    fn interpolation_wraps_and_picks_branch() {
        let table = RouteTable {
            route_id: "r".into(),
            central_body: "C".into(),
            zero_rev_only: true,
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

    fn simple_mode_table(tof: f64, dv: f64, fallback: bool) -> super::super::route_precompute::ModeTable {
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
                synodic_period: 100.0,
                minimal: simple_mode_table(20.0, 2.0, true),
                normal: Default::default(),
                high: Default::default(),
            },
        };
        let multi = MultiRoute {
            legs: vec![leg1, leg2],
        };
        let composed = compose_legs(&multi, RouteMode::Minimal, 0.0).expect("compose");
        assert!((composed.total_tof - 30.0).abs() < 1e-6);
        assert!((composed.total_dv - 3.0).abs() < 1e-6);
        assert!(composed.had_fallback);
        assert_eq!(composed.legs.len(), 2);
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
                synodic_period: 10.0,
                minimal: simple_mode_table(1.0, 1.0, false),
                normal: Default::default(),
                high: Default::default(),
            },
        };
        let multi = MultiRoute {
            legs: vec![leg1, leg2],
        };
        assert!(validate_multi_route(&multi).is_err());
    }
}
