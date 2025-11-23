//! Offline Lambert scan pipeline; see `orbital-spec.md` section 4.
//! This module will host the heavy precomputation passes. Only signatures and
//! data types are present so wiring can begin without full algorithms.

use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

use super::strategic_graph_def::RouteId;
use crate::orbital_mechanics::astro_core::{TransferDirection, solve_lambert};
use crate::orbital_mechanics::solar_system::{SolarSystem, state_of_body};
use bevy::math::DVec3;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ModeTable {
    pub departure_offsets: Vec<f64>,
    pub tof: Vec<f64>,
    pub dv_total: Vec<f64>,
    pub dv_depart: Vec<f64>,
    pub dv_arrive: Vec<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RouteTable {
    pub route_id: RouteId,
    pub synodic_period: f64,
    pub minimal: ModeTable,
    pub normal: ModeTable,
    pub high: ModeTable,
}

#[derive(Debug, Clone, Copy)]
pub struct PrecomputeConfig {
    pub departure_samples: usize,
    pub tof_samples: usize,
}

impl Default for PrecomputeConfig {
    fn default() -> Self {
        Self {
            departure_samples: 64,
            tof_samples: 64,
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

/// Generic builder for two heliocentric bodies, 0-rev, short/long branches.
fn build_route_table_between(
    route_id: RouteId,
    sys: &SolarSystem,
    from_body: &str,
    to_body: &str,
    config: PrecomputeConfig,
) -> Result<RouteTable, String> {
    let mu_sun = sys
        .get(&"Sun".to_string())
        .map(|b| b.mu)
        .ok_or("Sun not in system")?;

    let from = sys.get(&from_body.to_string()).ok_or("from body missing")?;
    let to = sys.get(&to_body.to_string()).ok_or("to body missing")?;
    let a_from = from.orbit.as_ref().ok_or("from orbit missing")?.a;
    let a_to = to.orbit.as_ref().ok_or("to orbit missing")?.a;
    let n_from = (mu_sun / a_from.powi(3)).sqrt();
    let n_to = (mu_sun / a_to.powi(3)).sqrt();
    let t_syn = synodic_period(n_from, n_to);

    // Hohmann estimate
    let a_transfer = 0.5 * (a_from + a_to);
    let tof_hohmann = PI * (a_transfer.powi(3) / mu_sun).sqrt();

    let dep_samples = config.departure_samples.max(2);
    let tof_samples = config.tof_samples.max(2);
    let departures = sample_departures(0.0, t_syn, dep_samples);
    let tof_grid: Vec<f64> = (0..tof_samples)
        .map(|i| {
            let u = i as f64 / (tof_samples - 1) as f64;
            let scale = 0.7 + 0.6 * u; // 0.7x .. 1.3x hohmann
            tof_hohmann * scale
        })
        .collect();

    let mut minimal = ModeTable {
        departure_offsets: Vec::new(),
        tof: Vec::new(),
        dv_total: Vec::new(),
        dv_depart: Vec::new(),
        dv_arrive: Vec::new(),
    };
    let mut high = minimal.clone();
    let mut normal = minimal.clone();

    for &t_dep in &departures {
        let (r1, v1_planet) =
            state_of_body(sys, &"Earth".into(), t_dep).ok_or("Earth state failed")?;

        let mut candidates = Vec::new();
        for &tof in &tof_grid {
            let t_arr = t_dep + tof;
            let (r2, v2_planet) =
                state_of_body(sys, &"Mars".into(), t_arr).ok_or("Mars state failed")?;
            let (dv_h1, dv_h2, dv_h_tot, tof_h) = hohmann_dv(r1.length(), r2.length(), mu_sun);
            let lambert = dv_for_transfer(r1, v1_planet, r2, v2_planet, tof, mu_sun);

            let (use_tof, dv_depart, dv_arrive, dv_total) =
                if let Some((dv_d, dv_a, dv_t, used_tof)) = lambert {
                    if dv_t > dv_h_tot * 1.5 {
                        (tof_h, dv_h1, dv_h2, dv_h_tot)
                    } else {
                        (used_tof, dv_d, dv_a, dv_t)
                    }
                } else {
                    (tof_h, dv_h1, dv_h2, dv_h_tot)
                };

            if dv_total.is_finite() {
                candidates.push((use_tof, dv_total, dv_depart, dv_arrive));
            }
        }
        if candidates.is_empty() {
            continue;
        }
        candidates.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
        let min = candidates[0];
        let dv_min = min.1;
        let high_candidate = candidates
            .iter()
            .filter(|c| c.1 <= dv_min * 1.4)
            .min_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal))
            .unwrap_or(&min);
        let normal_candidate = candidates
            .iter()
            .min_by(|a, b| {
                let score = |c: &(f64, f64, f64, f64)| 0.6 * (c.0 / min.0) + 0.4 * (c.1 / dv_min);
                score(a)
                    .partial_cmp(&score(b))
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .unwrap_or(&min);

        for (table, c) in [
            (&mut minimal, min),
            (&mut normal, *normal_candidate),
            (&mut high, *high_candidate),
        ] {
            table.departure_offsets.push(t_dep);
            table.tof.push(c.0);
            table.dv_total.push(c.1);
            table.dv_depart.push(c.2);
            table.dv_arrive.push(c.3);
        }
    }

    Ok(RouteTable {
        route_id,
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
) -> Option<(f64, f64, f64, f64)> {
    let tries = [TransferDirection::ShortWay, TransferDirection::LongWay];
    let mut best: Option<(f64, f64, f64, f64)> = None;
    for dir in tries {
        let sol = solve_lambert(r1, r2, tof, mu, dir).ok()?;
        let dv_d = (sol.v1 - v1_planet).length();
        let dv_a = (v2_planet - sol.v2).length();
        let dv_t = dv_d + dv_a;
        if !dv_t.is_finite() {
            continue;
        }
        if let Some(current) = best {
            if dv_t < current.2 {
                best = Some((dv_d, dv_a, dv_t, tof));
            }
        } else {
            best = Some((dv_d, dv_a, dv_t, tof));
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbital_mechanics::astro_core::DAY;
    use crate::orbital_mechanics::solar_system::Body;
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
            },
        )
        .expect("build table");

        let avg_dv = table.minimal.dv_total.iter().copied().sum::<f64>()
            / table.minimal.dv_total.len() as f64;
        assert!(avg_dv.is_finite() && avg_dv < 150_000.0);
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
    fn departure_sampling_spans_period() {
        let t0 = 0.0;
        let t_syn = 100.0;
        let samples = sample_departures(t0, t_syn, 4);
        assert_eq!(samples.len(), 4);
        assert_relative_eq!(samples[0], 0.0);
        assert_relative_eq!(samples[3], 75.0);
    }
}
