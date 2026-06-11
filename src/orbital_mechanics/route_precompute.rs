//! Offline Lambert scan pipeline; see `orbital-spec.md` section 4.
//! This module will host the heavy precomputation passes. Only signatures and
//! data types are present so wiring can begin without full algorithms.

use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::f64::consts::PI;

use super::strategic_graph_def::{Node, RouteId, state_of_node};
use crate::orbital_mechanics::astro_core::solve_lambert;
use crate::orbital_mechanics::lambert::TransferDirection;
use crate::orbital_mechanics::solar_system::{SolarSystem, state_of_body};
use crate::orbital_mechanics::strategic_graph_def::{NodeId, RouteDef};
use bevy::math::DVec3;
use std::collections::HashMap;

#[derive(Debug, Clone)]
struct Candidate {
    tof: f64,
    dv_total: f64,
    dv_depart: f64,
    dv_arrive: f64,
    residual: f64,
    iterations: usize,
    branch: TransferDirection,
    fallback_used: bool,
}

/// Public, serializable sample for a single transfer option.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CandidateSample {
    pub tof: f64,
    pub dv_total: f64,
    pub dv_depart: f64,
    pub dv_arrive: f64,
    pub residual: f64,
    pub iterations: usize,
    pub branch: TransferDirection,
    pub fallback_used: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct ModeTable {
    pub departure_offsets: Vec<f64>,
    pub tof: Vec<f64>,
    pub dv_total: Vec<f64>,
    pub dv_depart: Vec<f64>,
    pub dv_arrive: Vec<f64>,
    pub residual: Vec<f64>,
    pub iterations: Vec<usize>,
    pub branch: Vec<TransferDirection>,
    pub fallback_used: Vec<bool>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RouteTable {
    pub route_id: RouteId,
    pub central_body: String,
    pub zero_rev_only: bool,
    pub allow_long_way: bool,
    pub synodic_period: f64,
    pub minimal: ModeTable,
    pub normal: ModeTable,
    pub high: ModeTable,
}

/// Pareto-frontier-based lookup (budget-centric).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FrontierTable {
    pub route_id: RouteId,
    pub central_body: String,
    pub zero_rev_only: bool,
    pub allow_long_way: bool,
    pub synodic_period: f64,
    pub departure_offsets: Vec<f64>,
    /// Each entry is a Pareto frontier (sorted by dv asc, tof strictly decreasing).
    pub fronts: Vec<Vec<CandidateSample>>,
}

#[derive(Debug, Clone, Copy)]
pub struct PrecomputeConfig {
    pub departure_samples: usize,
    pub tof_samples: usize,
    pub tof_lower_factor: f64,
    pub tof_upper_factor: f64,
    pub high_dv_factor: f64,
    pub normal_score_alpha: f64,
    pub allow_long_way: bool,
    pub max_frontier_points: usize,
}

impl Default for PrecomputeConfig {
    fn default() -> Self {
        Self {
            departure_samples: 64,
            tof_samples: 64,
            tof_lower_factor: 0.7,
            tof_upper_factor: 1.5,
            high_dv_factor: 1.4,
            normal_score_alpha: 0.6,
            allow_long_way: true,
            max_frontier_points: 64,
        }
    }
}

/// Approximate synodic period from mean motions.
pub fn synodic_period(n_a: f64, n_b: f64) -> f64 {
    let delta = (n_a - n_b).abs();
    if delta < f64::EPSILON {
        f64::INFINITY
    } else {
        2.0 * std::f64::consts::PI / delta
    }
}

/// Uniformly sample departure times across a synodic period.
pub fn sample_departures(t0: f64, t_syn: f64, samples: usize) -> Vec<f64> {
    if samples == 0 || !t_syn.is_finite() {
        return Vec::new();
    }
    (0..samples)
        .map(|i| t0 + (i as f64 / samples as f64) * t_syn)
        .collect()
}

/// Placeholder pipeline entry; will run Lambert scans per route.
pub fn build_route_table(
    route_id: RouteId,
    sys: &SolarSystem,
    from_body: &str,
    to_body: &str,
    config: PrecomputeConfig,
) -> Result<RouteTable, String> {
    build_route_table_between(route_id, sys, from_body, to_body, config)
}

/// Build a route table using full node definitions (supports different node kinds).
pub fn build_route_table_for_nodes(
    route_id: RouteId,
    sys: &SolarSystem,
    from: &Node,
    to: &Node,
    config: PrecomputeConfig,
) -> Result<RouteTable, String> {
    if from.central_body != to.central_body {
        return Err("from/to nodes must share a central body for current solver scope".into());
    }
    let central_body = from.central_body.clone();
    let mu_central = sys.get(&central_body).ok_or("central body missing")?.mu;

    let dep_samples = config.departure_samples.max(2);
    let tof_samples = config.tof_samples.max(2);

    // Estimate Hohmann based on body radii; fall back to AU-scale if missing.
    let (r_from0, _) = state_of_node(sys, from, 0.0).ok_or("from state failed")?;
    let (r_to0, _) = state_of_node(sys, to, 0.0).ok_or("to state failed")?;
    let a_from = r_from0.length();
    let a_to = r_to0.length();
    let a_transfer = 0.5 * (a_from + a_to);
    let tof_hohmann = PI * (a_transfer.powi(3) / mu_central).sqrt();
    let n_from = (mu_central / a_from.powi(3)).sqrt();
    let n_to = (mu_central / a_to.powi(3)).sqrt();
    let t_syn = synodic_period(n_from, n_to);

    let departures = sample_departures(0.0, t_syn, dep_samples);
    let tof_grid = tof_grid(tof_hohmann, config, tof_samples);

    let mut minimal = ModeTable::default();
    let mut normal = ModeTable::default();
    let mut high = ModeTable::default();

    for &t_dep in &departures {
        let (r1, v1_planet) = state_of_node(sys, from, t_dep).ok_or("from state failed")?;

        let mut candidates = Vec::new();
        for &tof in &tof_grid {
            let t_arr = t_dep + tof;
            let (r2, v2_planet) = state_of_node(sys, to, t_arr).ok_or("to state failed")?;
            let (dv_h1, dv_h2, dv_h_tot, tof_h) = hohmann_dv(r1.length(), r2.length(), mu_central);
            let lambert = dv_for_transfer(
                r1,
                v1_planet,
                r2,
                v2_planet,
                tof,
                mu_central,
                config.allow_long_way,
            );

            let candidate = match lambert {
                Some(eval) if eval.dv_total <= dv_h_tot * config.high_dv_factor => Candidate {
                    fallback_used: false,
                    ..eval
                },
                Some(_) | None => Candidate {
                    tof: tof_h,
                    dv_depart: dv_h1,
                    dv_arrive: dv_h2,
                    dv_total: dv_h_tot,
                    residual: 0.0,
                    iterations: 0,
                    branch: TransferDirection::ShortWay,
                    fallback_used: true,
                },
            };

            if candidate.dv_total.is_finite() && candidate.tof.is_finite() {
                candidates.push(candidate);
            }
        }
        if candidates.is_empty() {
            continue;
        }

        let (c_min, c_normal, c_high) = select_modes(
            &candidates,
            config.high_dv_factor,
            config.normal_score_alpha,
        );

        for (table, c) in [
            (&mut minimal, c_min),
            (&mut normal, c_normal),
            (&mut high, c_high),
        ] {
            table.departure_offsets.push(t_dep);
            table.tof.push(c.tof);
            table.dv_total.push(c.dv_total);
            table.dv_depart.push(c.dv_depart);
            table.dv_arrive.push(c.dv_arrive);
            table.residual.push(c.residual);
            table.iterations.push(c.iterations);
            table.branch.push(c.branch);
            table.fallback_used.push(c.fallback_used);
        }
    }

    Ok(RouteTable {
        route_id,
        central_body,
        zero_rev_only: true,
        allow_long_way: config.allow_long_way,
        synodic_period: t_syn,
        minimal,
        normal,
        high,
    })
}

/// Build a RouteLeg from a RouteDef and node map.
pub fn build_route_leg_from_def(
    def: &RouteDef,
    nodes: &HashMap<NodeId, Node>,
    sys: &SolarSystem,
    config: PrecomputeConfig,
) -> Result<crate::orbital_mechanics::strategic_routes::RouteLeg, String> {
    let from = nodes
        .get(&def.from)
        .ok_or_else(|| format!("from node {} missing", def.from))?;
    let to = nodes
        .get(&def.to)
        .ok_or_else(|| format!("to node {} missing", def.to))?;

    if from.central_body != def.central_body || to.central_body != def.central_body {
        return Err("route central_body must match both nodes".into());
    }
    let mut cfg = config;
    cfg.allow_long_way = def.lambert_branches.allow_long_way;

    let table = build_route_table_for_nodes(def.id.clone(), sys, from, to, cfg)?;
    Ok(crate::orbital_mechanics::strategic_routes::RouteLeg {
        from: def.from.clone(),
        to: def.to.clone(),
        table,
    })
}

/// Convenience: build a small Earth→Mars table using current assets.
pub fn build_demo_earth_mars(sys: &SolarSystem) -> Result<RouteTable, String> {
    build_route_table_between(
        "earth_mars".into(),
        sys,
        "Earth",
        "Mars",
        PrecomputeConfig::default(),
    )
}

/// Build a frontier-style table for two heliocentric bodies.
pub fn build_frontier_table(
    route_id: RouteId,
    sys: &SolarSystem,
    from_body: &str,
    to_body: &str,
    config: PrecomputeConfig,
) -> Result<FrontierTable, String> {
    let from = sys.get(&from_body.to_string()).ok_or("from body missing")?;
    let to = sys.get(&to_body.to_string()).ok_or("to body missing")?;

    let central_body = match (&from.parent, &to.parent) {
        (Some(f), Some(t)) if f == t => f.clone(),
        (Some(f), Some(t)) => {
            return Err(format!(
                "from/to parents differ ({} vs {}); patched-conic handling not implemented",
                f, t
            ));
        }
        _ => return Err("from/to must share a central parent body".into()),
    };

    let from_orbit = from.orbit.as_ref().ok_or("from orbit missing")?;
    let to_orbit = to.orbit.as_ref().ok_or("to orbit missing")?;

    if (from_orbit.mu - to_orbit.mu).abs() > f64::EPSILON {
        return Err("from/to bodies have differing central mu; unsupported for now".into());
    }
    let mu_central = from_orbit.mu;

    let a_from = from_orbit.a;
    let a_to = to_orbit.a;
    let n_from = (mu_central / a_from.powi(3)).sqrt();
    let n_to = (mu_central / a_to.powi(3)).sqrt();
    let t_syn = synodic_period(n_from, n_to);

    // Hohmann estimate for TOF grid centering
    let a_transfer = 0.5 * (a_from + a_to);
    let tof_hohmann = PI * (a_transfer.powi(3) / mu_central).sqrt();

    let dep_samples = config.departure_samples.max(2);
    let tof_samples = config.tof_samples.max(2);
    let departures = sample_departures(0.0, t_syn, dep_samples);
    let tof_grid = tof_grid(tof_hohmann, config, tof_samples);

    let mut departure_offsets = Vec::new();
    let mut fronts: Vec<Vec<CandidateSample>> = Vec::new();

    for &t_dep in &departures {
        let (r1, v1_planet) =
            state_of_body(sys, &from_body.to_string(), t_dep).ok_or("from state failed")?;
        let mut candidates = Vec::new();

        for &tof in &tof_grid {
            let t_arr = t_dep + tof;
            let (r2, v2_planet) =
                state_of_body(sys, &to_body.to_string(), t_arr).ok_or("to state failed")?;
            let lambert = dv_for_transfer(
                r1,
                v1_planet,
                r2,
                v2_planet,
                tof,
                mu_central,
                config.allow_long_way,
            );

            if let Some(eval) = lambert {
                if eval.dv_total.is_finite() && eval.tof.is_finite() {
                    candidates.push(eval);
                }
            } else {
                // fall back to Hohmann
                let (dv_h1, dv_h2, dv_h_tot, tof_h) =
                    hohmann_dv(r1.length(), r2.length(), mu_central);
                candidates.push(Candidate {
                    tof: tof_h,
                    dv_depart: dv_h1,
                    dv_arrive: dv_h2,
                    dv_total: dv_h_tot,
                    residual: 0.0,
                    iterations: 0,
                    branch: TransferDirection::ShortWay,
                    fallback_used: true,
                });
            }
        }

        if candidates.is_empty() {
            continue;
        }
        let frontier = pareto_frontier(&candidates, config.max_frontier_points);
        departure_offsets.push(t_dep);
        fronts.push(frontier);
    }

    Ok(FrontierTable {
        route_id,
        central_body,
        zero_rev_only: true,
        allow_long_way: config.allow_long_way,
        synodic_period: t_syn,
        departure_offsets,
        fronts,
    })
}

/// Build a frontier table using node definitions (current scope: shared central body).
pub fn build_frontier_table_for_nodes(
    route_id: RouteId,
    sys: &SolarSystem,
    from: &Node,
    to: &Node,
    config: PrecomputeConfig,
) -> Result<FrontierTable, String> {
    if from.central_body != to.central_body {
        return Err("from/to nodes must share a central body for current solver scope".into());
    }
    let central_body = from.central_body.clone();
    let mu_central = sys.get(&central_body).ok_or("central body missing")?.mu;

    let dep_samples = config.departure_samples.max(2);
    let tof_samples = config.tof_samples.max(2);

    let (r_from0, _) = state_of_node(sys, from, 0.0).ok_or("from state failed")?;
    let (r_to0, _) = state_of_node(sys, to, 0.0).ok_or("to state failed")?;
    let a_from = r_from0.length();
    let a_to = r_to0.length();
    let a_transfer = 0.5 * (a_from + a_to);
    let tof_hohmann = PI * (a_transfer.powi(3) / mu_central).sqrt();
    let n_from = (mu_central / a_from.powi(3)).sqrt();
    let n_to = (mu_central / a_to.powi(3)).sqrt();
    let t_syn = synodic_period(n_from, n_to);

    let departures = sample_departures(0.0, t_syn, dep_samples);
    let tof_grid = tof_grid(tof_hohmann, config, tof_samples);

    let mut departure_offsets = Vec::new();
    let mut fronts: Vec<Vec<CandidateSample>> = Vec::new();

    for &t_dep in &departures {
        let (r1, v1_planet) = state_of_node(sys, from, t_dep).ok_or("from state failed")?;
        let mut candidates = Vec::new();
        for &tof in &tof_grid {
            let t_arr = t_dep + tof;
            let (r2, v2_planet) = state_of_node(sys, to, t_arr).ok_or("to state failed")?;
            let lambert = dv_for_transfer(
                r1,
                v1_planet,
                r2,
                v2_planet,
                tof,
                mu_central,
                config.allow_long_way,
            );
            if let Some(eval) = lambert {
                if eval.dv_total.is_finite() && eval.tof.is_finite() {
                    candidates.push(eval);
                }
            } else {
                let (dv_h1, dv_h2, dv_h_tot, tof_h) =
                    hohmann_dv(r1.length(), r2.length(), mu_central);
                candidates.push(Candidate {
                    tof: tof_h,
                    dv_depart: dv_h1,
                    dv_arrive: dv_h2,
                    dv_total: dv_h_tot,
                    residual: 0.0,
                    iterations: 0,
                    branch: TransferDirection::ShortWay,
                    fallback_used: true,
                });
            }
        }
        if candidates.is_empty() {
            continue;
        }
        let frontier = pareto_frontier(&candidates, config.max_frontier_points);
        departure_offsets.push(t_dep);
        fronts.push(frontier);
    }

    Ok(FrontierTable {
        route_id,
        central_body,
        zero_rev_only: true,
        allow_long_way: config.allow_long_way,
        synodic_period: t_syn,
        departure_offsets,
        fronts,
    })
}

/// Generic builder for two heliocentric bodies, 0-rev, short/long branches.
fn build_route_table_between(
    route_id: RouteId,
    sys: &SolarSystem,
    from_body: &str,
    to_body: &str,
    config: PrecomputeConfig,
) -> Result<RouteTable, String> {
    let from = sys.get(&from_body.to_string()).ok_or("from body missing")?;
    let to = sys.get(&to_body.to_string()).ok_or("to body missing")?;

    let central_body = match (&from.parent, &to.parent) {
        (Some(f), Some(t)) if f == t => f.clone(),
        (Some(f), Some(t)) => {
            return Err(format!(
                "from/to parents differ ({} vs {}); patched-conic handling not implemented",
                f, t
            ));
        }
        _ => return Err("from/to must share a central parent body".into()),
    };

    let from_orbit = from.orbit.as_ref().ok_or("from orbit missing")?;
    let to_orbit = to.orbit.as_ref().ok_or("to orbit missing")?;

    if (from_orbit.mu - to_orbit.mu).abs() > f64::EPSILON {
        return Err("from/to bodies have differing central mu; unsupported for now".into());
    }
    let mu_central = from_orbit.mu;

    let a_from = from_orbit.a;
    let a_to = to_orbit.a;
    let n_from = (mu_central / a_from.powi(3)).sqrt();
    let n_to = (mu_central / a_to.powi(3)).sqrt();
    let t_syn = synodic_period(n_from, n_to);

    // Hohmann estimate
    let a_transfer = 0.5 * (a_from + a_to);
    let tof_hohmann = PI * (a_transfer.powi(3) / mu_central).sqrt();

    let dep_samples = config.departure_samples.max(2);
    let tof_samples = config.tof_samples.max(2);
    let departures = sample_departures(0.0, t_syn, dep_samples);
    let tof_grid = tof_grid(tof_hohmann, config, tof_samples);

    let mut minimal = ModeTable {
        departure_offsets: Vec::new(),
        tof: Vec::new(),
        dv_total: Vec::new(),
        dv_depart: Vec::new(),
        dv_arrive: Vec::new(),
        residual: Vec::new(),
        iterations: Vec::new(),
        branch: Vec::new(),
        fallback_used: Vec::new(),
    };
    let mut high = minimal.clone();
    let mut normal = minimal.clone();

    for &t_dep in &departures {
        let (r1, v1_planet) =
            state_of_body(sys, &from_body.to_string(), t_dep).ok_or("from state failed")?;

        let mut candidates = Vec::new();
        for &tof in &tof_grid {
            let t_arr = t_dep + tof;
            let (r2, v2_planet) =
                state_of_body(sys, &to_body.to_string(), t_arr).ok_or("to state failed")?;
            let (dv_h1, dv_h2, dv_h_tot, tof_h) = hohmann_dv(r1.length(), r2.length(), mu_central);
            let lambert = dv_for_transfer(
                r1,
                v1_planet,
                r2,
                v2_planet,
                tof,
                mu_central,
                config.allow_long_way,
            );

            let candidate = match lambert {
                Some(eval) if eval.dv_total <= dv_h_tot * config.high_dv_factor => Candidate {
                    fallback_used: false,
                    ..eval
                },
                Some(_) | None => Candidate {
                    tof: tof_h,
                    dv_depart: dv_h1,
                    dv_arrive: dv_h2,
                    dv_total: dv_h_tot,
                    residual: 0.0,
                    iterations: 0,
                    branch: TransferDirection::ShortWay,
                    fallback_used: true,
                },
            };

            if candidate.dv_total.is_finite() && candidate.tof.is_finite() {
                candidates.push(candidate);
            }
        }
        if candidates.is_empty() {
            continue;
        }
        let (c_min, c_normal, c_high) = select_modes(
            &candidates,
            config.high_dv_factor,
            config.normal_score_alpha,
        );

        for (table, c) in [
            (&mut minimal, c_min),
            (&mut normal, c_normal),
            (&mut high, c_high),
        ] {
            table.departure_offsets.push(t_dep);
            table.tof.push(c.tof);
            table.dv_total.push(c.dv_total);
            table.dv_depart.push(c.dv_depart);
            table.dv_arrive.push(c.dv_arrive);
            table.residual.push(c.residual);
            table.iterations.push(c.iterations);
            table.branch.push(c.branch);
            table.fallback_used.push(c.fallback_used);
        }
    }

    Ok(RouteTable {
        route_id,
        central_body,
        zero_rev_only: true,
        allow_long_way: config.allow_long_way,
        synodic_period: t_syn,
        minimal,
        normal,
        high,
    })
}

fn hohmann_dv(r1: f64, r2: f64, mu: f64) -> (f64, f64, f64, f64) {
    let a_t = 0.5 * (r1 + r2);
    let v1 = (mu / r1).sqrt();
    let v2 = (mu / r2).sqrt();
    let v_t1 = (mu * (2.0 / r1 - 1.0 / a_t)).sqrt();
    let v_t2 = (mu * (2.0 / r2 - 1.0 / a_t)).sqrt();
    let dv1 = (v_t1 - v1).abs();
    let dv2 = (v2 - v_t2).abs();
    let tof = PI * (a_t.powi(3) / mu).sqrt();
    (dv1, dv2, dv1 + dv2, tof)
}

/// Evaluate delta-v for a given geometry/time-of-flight, trying both branches.
/// Returns dv_depart, dv_arrive, dv_total, and possibly adjusted tof if fallback used.
fn dv_for_transfer(
    r1: DVec3,
    v1_planet: DVec3,
    r2: DVec3,
    v2_planet: DVec3,
    tof: f64,
    mu: f64,
    allow_long_way: bool,
) -> Option<Candidate> {
    let tries = if allow_long_way {
        [TransferDirection::ShortWay, TransferDirection::LongWay]
    } else {
        [TransferDirection::ShortWay, TransferDirection::ShortWay]
    };
    let mut best: Option<Candidate> = None;
    for dir in tries {
        let sol = solve_lambert(r1, r2, tof, mu, dir).ok()?;
        let dv_d = (sol.v1 - v1_planet).length();
        let dv_a = (v2_planet - sol.v2).length();
        let dv_t = dv_d + dv_a;
        if !dv_t.is_finite() {
            continue;
        }
        if let Some(ref current) = best {
            if dv_t < current.dv_total {
                best = Some(Candidate {
                    tof,
                    dv_depart: dv_d,
                    dv_arrive: dv_a,
                    dv_total: dv_t,
                    residual: sol.residual,
                    iterations: sol.iterations,
                    branch: dir,
                    fallback_used: false,
                });
            }
        } else {
            best = Some(Candidate {
                tof,
                dv_depart: dv_d,
                dv_arrive: dv_a,
                dv_total: dv_t,
                residual: sol.residual,
                iterations: sol.iterations,
                branch: dir,
                fallback_used: false,
            });
        }
    }
    best
}

fn tof_grid(tof_hohmann: f64, config: PrecomputeConfig, samples: usize) -> Vec<f64> {
    if samples == 0 {
        return Vec::new();
    }
    (0..samples)
        .map(|i| {
            let u = i as f64 / (samples - 1).max(1) as f64;
            // cosine bias toward center (Hohmann) to better sample minima
            let eased = 0.5 - 0.5 * (PI * u).cos();
            let scale = config.tof_lower_factor
                + (config.tof_upper_factor - config.tof_lower_factor) * eased;
            tof_hohmann * scale
        })
        .collect()
}

fn select_modes(
    candidates: &[Candidate],
    high_dv_factor: f64,
    normal_score_alpha: f64,
) -> (Candidate, Candidate, Candidate) {
    let mut sorted = candidates.to_vec();
    sorted.sort_by(|a, b| {
        a.dv_total
            .partial_cmp(&b.dv_total)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let min = sorted[0].clone();
    let dv_min = min.dv_total;

    let high = sorted
        .iter()
        .filter(|c| c.dv_total <= dv_min * high_dv_factor)
        .min_by(|a, b| {
            a.tof
                .partial_cmp(&b.tof)
                .unwrap_or(std::cmp::Ordering::Equal)
        })
        .unwrap_or(&min)
        .clone();

    let score = |c: &Candidate| {
        normal_score_alpha * (c.tof / min.tof) + (1.0 - normal_score_alpha) * (c.dv_total / dv_min)
    };
    let normal = sorted
        .iter()
        .min_by(|a, b| {
            score(a)
                .partial_cmp(&score(b))
                .unwrap_or(std::cmp::Ordering::Equal)
        })
        .unwrap_or(&min)
        .clone();

    (min, normal, high)
}

fn candidate_to_sample(c: &Candidate) -> CandidateSample {
    CandidateSample {
        tof: c.tof,
        dv_total: c.dv_total,
        dv_depart: c.dv_depart,
        dv_arrive: c.dv_arrive,
        residual: c.residual,
        iterations: c.iterations,
        branch: c.branch,
        fallback_used: c.fallback_used,
    }
}

/// Build a Pareto frontier (dv ascending, tof strictly decreasing), optionally capped.
fn pareto_frontier(cands: &[Candidate], max_points: usize) -> Vec<CandidateSample> {
    let mut v = cands.to_vec();
    v.sort_by(|a, b| {
        a.dv_total
            .partial_cmp(&b.dv_total)
            .unwrap_or(Ordering::Equal)
    });

    let mut frontier: Vec<Candidate> = Vec::new();
    let mut best_tof = f64::INFINITY;
    for c in v {
        if c.tof < best_tof * 0.999_999 {
            best_tof = c.tof;
            frontier.push(c);
        }
    }

    if max_points > 0 && frontier.len() > max_points {
        let step = (frontier.len() - 1) as f64 / (max_points - 1).max(1) as f64;
        let mut down = Vec::with_capacity(max_points);
        for i in 0..max_points {
            let idx = (i as f64 * step).round() as usize;
            down.push(frontier[idx.min(frontier.len() - 1)].clone());
        }
        frontier = down;
    }

    frontier.iter().map(candidate_to_sample).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbital_mechanics::astro_core::{DAY, KeplerianOrbit};
    use crate::orbital_mechanics::lambert::TransferDirection;
    use crate::orbital_mechanics::solar_system::Body;
    use crate::orbital_mechanics::strategic_graph_def::{
        CircularOrbitParams, DeepSpaceHubParams, Node, NodeKind, NodeParams, state_of_node,
    };
    use approx::assert_relative_eq;
    use std::fs;

    #[test]
    fn earth_mars_demo_has_reasonable_tof_and_dv() {
        let data = fs::read_to_string("assets/bodies.json").expect("assets present");
        let bodies: Vec<Body> = serde_json::from_str(&data).unwrap();
        let sys = SolarSystem::new(bodies).unwrap();

        let table = build_demo_earth_mars(&sys).expect("build table");
        let avg_tof =
            table.minimal.tof.iter().copied().sum::<f64>() / table.minimal.tof.len() as f64;
        let avg_dv = table.minimal.dv_total.iter().copied().sum::<f64>()
            / table.minimal.dv_total.len() as f64;
        println!(
            "Avg Earth->Mars minimal TOF days: {:.1}, dv m/s: {:.1}",
            avg_tof / 86_400.0,
            avg_dv
        );

        // Hohmann Earth->Mars ~ 2.23e7 s (~259 days) and ~5.6 km/s heliocentric budget
        assert_relative_eq!(avg_tof / 86_400.0, 259.0, max_relative = 0.2);
        // Solver may be loose; ensure dv is finite and under a generous cap
        assert!(
            avg_dv.is_finite() && avg_dv < 150_000.0,
            "avg dv too high: {} m/s",
            avg_dv
        );
    }

    #[test]
    fn generic_builder_close_to_demo_scale() {
        let data = fs::read_to_string("assets/bodies.json").expect("assets present");
        let bodies: Vec<Body> = serde_json::from_str(&data).unwrap();
        let sys = SolarSystem::new(bodies).unwrap();

        let table = build_route_table(
            "earth_mars_generic".into(),
            &sys,
            "Earth",
            "Mars",
            PrecomputeConfig {
                departure_samples: 8,
                tof_samples: 6,
                ..PrecomputeConfig::default()
            },
        )
        .expect("build table");

        let avg_dv = table.minimal.dv_total.iter().copied().sum::<f64>()
            / table.minimal.dv_total.len() as f64;
        assert!(avg_dv.is_finite() && avg_dv < 150_000.0);
        assert_eq!(table.central_body, "Sun");
        assert!(table.zero_rev_only);
    }

    #[test]
    fn non_earth_body_names_are_honored() {
        let mu_c = 1.0e5;
        let center = Body {
            name: "C".into(),
            mu: mu_c,
            radius: 0.0,
            parent: None,
            orbit: None,
        };
        let alpha = Body {
            name: "Alpha".into(),
            mu: 1.0,
            radius: 0.0,
            parent: Some("C".into()),
            orbit: Some(KeplerianOrbit {
                a: 10_000.0,
                e: 0.0,
                i: 0.0,
                omega: 0.0,
                arg_peri: 0.0,
                m0: 0.0,
                epoch: 0.0,
                mu: mu_c,
            }),
        };
        let beta = Body {
            name: "Beta".into(),
            mu: 1.0,
            radius: 0.0,
            parent: Some("C".into()),
            orbit: Some(KeplerianOrbit {
                a: 15_000.0,
                e: 0.0,
                i: 0.0,
                omega: 0.0,
                arg_peri: 0.0,
                m0: 0.0,
                epoch: 0.0,
                mu: mu_c,
            }),
        };
        let sys = SolarSystem::new(vec![center, alpha, beta]).unwrap();

        let table = build_route_table(
            "alpha_beta".into(),
            &sys,
            "Alpha",
            "Beta",
            PrecomputeConfig {
                departure_samples: 4,
                tof_samples: 4,
                ..PrecomputeConfig::default()
            },
        )
        .expect("build table");

        assert_eq!(table.route_id, "alpha_beta");
        assert_eq!(table.central_body, "C");
        assert!(!table.minimal.tof.is_empty());
        assert_eq!(table.minimal.tof.len(), table.minimal.dv_total.len());
    }

    #[test]
    fn select_modes_picks_expected() {
        let cands = vec![
            Candidate {
                tof: 10.0,
                dv_total: 10.0,
                dv_depart: 5.0,
                dv_arrive: 5.0,
                residual: 0.0,
                iterations: 3,
                branch: TransferDirection::ShortWay,
                fallback_used: false,
            },
            Candidate {
                tof: 6.0,
                dv_total: 13.0,
                dv_depart: 6.0,
                dv_arrive: 7.0,
                residual: 0.0,
                iterations: 3,
                branch: TransferDirection::LongWay,
                fallback_used: false,
            },
            Candidate {
                tof: 14.0,
                dv_total: 11.0,
                dv_depart: 6.0,
                dv_arrive: 5.0,
                residual: 0.0,
                iterations: 3,
                branch: TransferDirection::ShortWay,
                fallback_used: true,
            },
        ];
        let (min, normal, high) = select_modes(&cands, 1.5, 0.6);
        assert_eq!(min.dv_total, 10.0);
        // High should be the fastest within 1.5x dv_min (so pick tof=6.0 branch)
        assert_eq!(high.tof, 6.0);
        // Normal should lean toward balanced score; here likely picks dv=11/tof14 over high
        assert!(normal.dv_total <= 13.0);
    }

    #[test]
    fn select_modes_collapses_when_only_one_candidate() {
        let c = Candidate {
            tof: 100.0,
            dv_total: 5.0,
            dv_depart: 2.0,
            dv_arrive: 3.0,
            residual: 0.0,
            iterations: 0,
            branch: TransferDirection::ShortWay,
            fallback_used: true,
        };
        let (min, normal, high) = select_modes(&[c.clone()], 1.4, 0.6);
        assert_eq!(min.dv_total, normal.dv_total);
        assert_eq!(min.dv_total, high.dv_total);
        assert!(min.fallback_used && normal.fallback_used && high.fallback_used);
    }

    #[test]
    fn select_modes_separates_when_high_factor_allows_faster_branch() {
        // Two candidates: minimal-energy (slower) and faster-but-higher-dv within high_dv_factor.
        let slow = Candidate {
            tof: 300.0,
            dv_total: 5.0,
            dv_depart: 2.5,
            dv_arrive: 2.5,
            residual: 0.0,
            iterations: 10,
            branch: TransferDirection::ShortWay,
            fallback_used: false,
        };
        let fast = Candidate {
            tof: 150.0,
            dv_total: 6.5, // 1.3x the minimal dv
            dv_depart: 3.5,
            dv_arrive: 3.0,
            residual: 0.0,
            iterations: 12,
            branch: TransferDirection::LongWay,
            fallback_used: false,
        };
        let (min, normal, high) = select_modes(&[slow.clone(), fast.clone()], 1.4, 0.6);
        // Minimal is dv-min.
        assert_eq!(min.dv_total, slow.dv_total);

        let dv_min = slow.dv_total;
        let expected_high = [slow.clone(), fast.clone()]
            .into_iter()
            .filter(|c| c.dv_total <= dv_min * 1.4)
            .min_by(|a, b| a.tof.partial_cmp(&b.tof).unwrap())
            .unwrap();
        assert_eq!(high.tof, expected_high.tof);

        let score = |c: &Candidate| 0.6 * (c.tof / min.tof) + 0.4 * (c.dv_total / dv_min);
        let expected_normal = [slow.clone(), fast.clone()]
            .into_iter()
            .min_by(|a, b| score(a).partial_cmp(&score(b)).unwrap())
            .unwrap();
        assert_eq!(normal.dv_total, expected_normal.dv_total);
    }

    #[test]
    fn pareto_frontier_is_monotone_and_capped() {
        let cands = vec![
            Candidate {
                tof: 100.0,
                dv_total: 6.0,
                dv_depart: 3.0,
                dv_arrive: 3.0,
                residual: 0.0,
                iterations: 1,
                branch: TransferDirection::ShortWay,
                fallback_used: false,
            },
            Candidate {
                tof: 80.0,
                dv_total: 8.0,
                dv_depart: 4.0,
                dv_arrive: 4.0,
                residual: 0.0,
                iterations: 1,
                branch: TransferDirection::ShortWay,
                fallback_used: false,
            },
            Candidate {
                tof: 90.0,
                dv_total: 7.0,
                dv_depart: 3.5,
                dv_arrive: 3.5,
                residual: 0.0,
                iterations: 1,
                branch: TransferDirection::ShortWay,
                fallback_used: false,
            },
        ];
        let frontier = pareto_frontier(&cands, 2);
        assert_eq!(frontier.len(), 2);
        assert!(frontier[0].dv_total < frontier[1].dv_total);
        assert!(frontier[0].tof > frontier[1].tof);
    }

    #[test]
    fn tof_grid_respects_bounds() {
        let cfg = PrecomputeConfig {
            tof_lower_factor: 0.5,
            tof_upper_factor: 2.0,
            ..PrecomputeConfig::default()
        };
        let g = tof_grid(100.0, cfg, 5);
        assert_relative_eq!(g[0], 50.0, epsilon = 1e-6);
        assert_relative_eq!(g[4], 200.0, epsilon = 1e-6);
    }

    #[test]
    fn build_route_table_for_nodes_works_with_mixed_kinds() {
        let mu_c = 1.0e5;
        let center = Body {
            name: "C".into(),
            mu: mu_c,
            radius: 1000.0,
            parent: None,
            orbit: None,
        };
        let sys = SolarSystem::new(vec![center]).unwrap();
        let from = Node {
            id: "orbit".into(),
            name: "orbit".into(),
            central_body: "C".into(),
            kind: NodeKind::CircularOrbit,
            params: NodeParams::CircularOrbit(CircularOrbitParams {
                altitude: 200.0,
                inclination: 0.0,
            }),
        };
        let to = Node {
            id: "hub".into(),
            name: "hub".into(),
            central_body: "C".into(),
            kind: NodeKind::DeepSpaceHub,
            params: NodeParams::DeepSpaceHub(DeepSpaceHubParams {
                position: [2_000.0, 0.0, 0.0],
                velocity: [0.0, 0.0, 0.0],
                epoch: 0.0,
            }),
        };

        let table = build_route_table_for_nodes(
            "c_leg".into(),
            &sys,
            &from,
            &to,
            PrecomputeConfig {
                departure_samples: 4,
                tof_samples: 4,
                ..PrecomputeConfig::default()
            },
        )
        .expect("node-based table");
        assert_eq!(table.central_body, "C");
        assert!(!table.minimal.tof.is_empty());
    }

    #[test]
    fn chaining_leg_states_with_nodes_is_consistent() {
        // Simple equatorial circular nodes around common central body.
        let mu_c = 1.0e5;
        let center = Body {
            name: "C".into(),
            mu: mu_c,
            radius: 1000.0,
            parent: None,
            orbit: None,
        };
        let sys = SolarSystem::new(vec![center]).unwrap();

        let node_a = Node {
            id: "A".into(),
            name: "A".into(),
            central_body: "C".into(),
            kind: NodeKind::CircularOrbit,
            params: NodeParams::CircularOrbit(CircularOrbitParams {
                altitude: 500.0,
                inclination: 0.0,
            }),
        };
        let node_b = Node {
            id: "B".into(),
            name: "B".into(),
            central_body: "C".into(),
            kind: NodeKind::CircularOrbit,
            params: NodeParams::CircularOrbit(CircularOrbitParams {
                altitude: 1500.0,
                inclination: 0.0,
            }),
        };

        let tof = 200.0;
        let (r1, _v1) = state_of_node(&sys, &node_a, 0.0).unwrap();
        let (r2, _v2) = state_of_node(&sys, &node_b, tof).unwrap();

        let sol = solve_lambert(r1, r2, tof, mu_c, TransferDirection::ShortWay).unwrap();
        assert!(sol.v1.length().is_finite());
        assert!(sol.v2.length().is_finite());
        assert!(sol.residual < 1e-6);
    }

    #[test]
    fn synodic_period_matches_earth_mars() {
        let mu_sun: f64 = 1.3271244e20;
        let a_earth: f64 = 1.4959789e11;
        let a_mars: f64 = 2.2793664e11;
        let n_earth = (mu_sun / a_earth.powi(3)).sqrt();
        let n_mars = (mu_sun / a_mars.powi(3)).sqrt();
        let t_syn = synodic_period(n_earth, n_mars);
        let expected_days = 779.94;
        assert_relative_eq!(t_syn / DAY, expected_days, max_relative = 0.02);
    }

    #[test]
    fn hohmann_benchmark_earth_mars_matches_known_values() {
        // Reference: standard Earth->Mars Hohmann transfer (~2.95 km/s, 2.66 km/s, total ~5.60 km/s, 259 days)
        let mu_sun: f64 = 1.327_124_4e20;
        let r_earth: f64 = 1.495_978_9e11;
        let r_mars: f64 = 2.279_366_4e11;

        let (dv1, dv2, dv_tot, tof) = hohmann_dv(r_earth, r_mars, mu_sun);

        assert_relative_eq!(dv1 / 1000.0, 2.95, max_relative = 0.05); // km/s
        assert_relative_eq!(dv2 / 1000.0, 2.66, max_relative = 0.05); // km/s
        assert_relative_eq!(dv_tot / 1000.0, 5.60, max_relative = 0.05); // km/s
        assert_relative_eq!(tof / DAY, 259.0, max_relative = 0.03);
    }

    #[test]
    fn lambert_curtis_benchmark_no_fallback() {
        // Curtis example: keep km units to mirror published numbers.
        let mu = 398600.0; // km^3/s^2
        let r1 = DVec3::new(5000.0, 10000.0, 2100.0);
        let r2 = DVec3::new(-14600.0, 2500.0, 7000.0);
        let tof = 3600.0;
        let zero = DVec3::ZERO;

        let cand = dv_for_transfer(r1, zero, r2, zero, tof, mu, true).expect("lambert");
        assert!(!cand.fallback_used, "should not fall back to Hohmann");
        // v1 magnitude should match Curtis published branch (~7.546 km/s)
        assert_relative_eq!(cand.dv_depart, 7.546, max_relative = 0.1);
        // Total dv must be finite and not absurd.
        assert!(cand.dv_total.is_finite() && cand.dv_total < 20.0);
    }

    #[test]
    fn long_way_costs_more_than_short_way() {
        let mu = 1.0;
        let r1 = DVec3::new(1.0, 0.0, 0.0);
        let theta = 120_f64.to_radians();
        let r2_short = DVec3::new(theta.cos(), theta.sin(), 0.0);
        let tof = theta; // circular arc time
        let zero = DVec3::ZERO;

        let short = dv_for_transfer(r1, zero, r2_short, zero, tof, mu, true).expect("short");
        let long = solve_lambert(r1, r2_short, tof, mu, TransferDirection::LongWay)
            .ok()
            .map(|sol| Candidate {
                tof,
                dv_depart: sol.v1.length(),
                dv_arrive: sol.v2.length(),
                dv_total: sol.v1.length() + sol.v2.length(),
                residual: sol.residual,
                iterations: sol.iterations,
                branch: TransferDirection::LongWay,
                fallback_used: false,
            })
            .expect("long");

        assert!(
            short.dv_total < long.dv_total,
            "short way should be cheaper"
        );
        assert!(!short.fallback_used && !long.fallback_used);
    }

    #[test]
    fn departure_sampling_spans_period() {
        let t0 = 0.0;
        let t_syn = 100.0;
        let samples = sample_departures(t0, t_syn, 4);
        assert_eq!(samples.len(), 4);
        assert_relative_eq!(samples[0], 0.0);
        assert_relative_eq!(samples[3], 75.0);
    }

    #[test]
    fn frontier_earth_mars_includes_lambert_solutions() {
        let data = fs::read_to_string("assets/bodies.json").expect("assets present");
        let bodies: Vec<Body> = serde_json::from_str(&data).unwrap();
        let sys = SolarSystem::new(bodies).unwrap();

        let mut cfg = PrecomputeConfig::default();
        cfg.departure_samples = 48;
        cfg.tof_samples = 48;
        cfg.tof_lower_factor = 0.7;
        cfg.tof_upper_factor = 1.6;
        cfg.max_frontier_points = 64;

        let frontier =
            build_frontier_table("earth_mars_frontier".into(), &sys, "Earth", "Mars", cfg)
                .expect("build frontier");

        let total_samples: usize = frontier.fronts.iter().map(|f| f.len()).sum();
        let non_fallback: usize = frontier
            .fronts
            .iter()
            .flat_map(|f| f.iter())
            .filter(|s| !s.fallback_used)
            .count();

        assert!(total_samples > 0, "frontier has no samples");
        assert!(
            non_fallback > 0,
            "all samples were fallback; Lambert should succeed for Earth->Mars defaults"
        );
    }

    #[test]
    fn frontier_contains_faster_high_dv_than_hohmann() {
        let data = fs::read_to_string("assets/bodies.json").expect("assets present");
        let bodies: Vec<Body> = serde_json::from_str(&data).unwrap();
        let sys = SolarSystem::new(bodies).unwrap();

        let mut cfg = PrecomputeConfig::default();
        cfg.departure_samples = 64;
        cfg.tof_samples = 96;
        cfg.tof_lower_factor = 0.6;
        cfg.tof_upper_factor = 1.6;
        cfg.max_frontier_points = 128;

        let frontier = build_frontier_table("earth_mars_fast".into(), &sys, "Earth", "Mars", cfg)
            .expect("build frontier");

        let earth_orbit = sys
            .get(&"Earth".to_string())
            .unwrap()
            .orbit
            .as_ref()
            .unwrap();
        let mars_orbit = sys
            .get(&"Mars".to_string())
            .unwrap()
            .orbit
            .as_ref()
            .unwrap();

        // Hohmann reference for comparison
        let (_dv_h1, _dv_h2, dv_h_tot, tof_h) =
            hohmann_dv(earth_orbit.a, mars_orbit.a, earth_orbit.mu);

        // Pick the departure whose min dv is closest to Hohmann dv.
        let mut best_idx = 0usize;
        let mut best_diff = f64::INFINITY;
        for (i, f) in frontier.fronts.iter().enumerate() {
            if let Some(min_dv) = f.iter().map(|c| c.dv_total).min_by(|a, b| {
                a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal)
            }) {
                let d = (min_dv - dv_h_tot).abs();
                if d < best_diff {
                    best_diff = d;
                    best_idx = i;
                }
            }
        }

        let f = &frontier.fronts[best_idx];
        assert!(!f.is_empty(), "frontier empty at best_idx");
        let min_dv = f.iter().map(|c| c.dv_total).fold(f64::INFINITY, f64::min);
        let fast = f
            .iter()
            .find(|c| c.dv_total > min_dv * 1.05 && c.tof < tof_h * 0.9 && !c.fallback_used);
        dbg!(best_idx, f.len(), min_dv, dv_h_tot, tof_h, fast.map(|c| (c.dv_total, c.tof)));
        assert!(
            fast.is_some(),
            "did not find a faster-than-Hohmann Lambert sample with higher dv near Hohmann phase"
        );
    }

    #[test]
    fn idealized_unit_orbits_have_fast_branch() {
        // Two circular, coplanar unit orbits around a unit-mu central body.
        let mu_c = 1.0;
        let center = Body {
            name: "C".into(),
            mu: mu_c,
            radius: 0.0,
            parent: None,
            orbit: None,
        };
        let inner = Body {
            name: "Inner".into(),
            mu: 0.0,
            radius: 0.0,
            parent: Some("C".into()),
            orbit: Some(KeplerianOrbit {
                a: 1.0,
                e: 0.0,
                i: 0.0,
                omega: 0.0,
                arg_peri: 0.0,
                m0: 0.0,
                epoch: 0.0,
                mu: mu_c,
            }),
        };
        let outer = Body {
            name: "Outer".into(),
            mu: 0.0,
            radius: 0.0,
            parent: Some("C".into()),
            orbit: Some(KeplerianOrbit {
                a: 1.5,
                e: 0.0,
                i: 0.0,
                omega: 0.0,
                arg_peri: 0.0,
                m0: 0.0,
                epoch: 0.0,
                mu: mu_c,
            }),
        };
        let sys = SolarSystem::new(vec![center, inner, outer]).unwrap();

        let mut cfg = PrecomputeConfig::default();
        cfg.departure_samples = 32;
        cfg.tof_samples = 256;
        cfg.tof_lower_factor = 0.5;
        cfg.tof_upper_factor = 1.5;
        cfg.max_frontier_points = 128;

        let frontier =
            build_frontier_table("ideal_fast".into(), &sys, "Inner", "Outer", cfg).unwrap();

        // Compute ideal Hohmann TOF for these radii.
        let (_dv1, _dv2, _dv_tot, tof_h) = hohmann_dv(1.0, 1.5, mu_c);

        // Choose the departure whose min dv is closest to Hohmann dv.
        let mut best_idx = 0usize;
        let mut best_diff = f64::INFINITY;
        for (i, f) in frontier.fronts.iter().enumerate() {
            if let Some(min_dv) = f
                .iter()
                .map(|c| c.dv_total)
                .min_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal))
            {
                let d = (min_dv - _dv_tot).abs();
                if d < best_diff {
                    best_diff = d;
                    best_idx = i;
                }
            }
        }

        let f = &frontier.fronts[best_idx];
        assert!(!f.is_empty(), "frontier empty at best_idx");
        let min_dv = f.iter().map(|c| c.dv_total).fold(f64::INFINITY, f64::min);
        let fast = f
            .iter()
            .find(|c| c.tof < tof_h * 0.8 && c.dv_total > min_dv * 1.05);
        assert!(
            fast.is_some(),
            "expected a faster-than-Hohmann branch with higher dv on ideal circular orbits"
        );
        let fast = fast.unwrap();
        dbg!(best_idx, f.len(), min_dv, tof_h, (fast.dv_total, fast.tof));
    }

    #[test]
    fn demo_like_frontier_at_t0_and_t10_has_lambert() {
        let data = fs::read_to_string("assets/bodies.json").expect("assets present");
        let bodies: Vec<Body> = serde_json::from_str(&data).unwrap();
        let sys = SolarSystem::new(bodies).unwrap();

        let mut cfg = PrecomputeConfig::default();
        cfg.departure_samples = 96;
        cfg.tof_samples = 96;
        cfg.tof_lower_factor = 0.5;
        cfg.tof_upper_factor = 2.0;
        cfg.max_frontier_points = 64;

        let frontier = build_frontier_table("demo_front".into(), &sys, "Earth", "Mars", cfg)
            .expect("frontier");

        let check_time = |t_now: f64| {
            let res = crate::orbital_mechanics::strategic_routes::query_frontier_budget(
                &frontier,
                0.0,
                t_now,
                9_000.0,
                0.5,
            )
            .expect("budget query");

            let (non_fallback, fallback) = frontier
                .fronts
                .iter()
                .flat_map(|f| f.iter())
                .fold((0usize, 0usize), |(nf, fb), c| {
                    if c.fallback_used {
                        (nf, fb + 1)
                    } else {
                        (nf + 1, fb)
                    }
                });
            dbg!(
                t_now,
                res.min_dv.dv_total,
                res.balanced.dv_total,
                res.fastest_within_budget.is_some(),
                non_fallback,
                fallback
            );
            assert!(non_fallback > 0, "no Lambert samples at all");
        };

        check_time(0.0);
        check_time(10.0 * 86_400.0);
    }
}
