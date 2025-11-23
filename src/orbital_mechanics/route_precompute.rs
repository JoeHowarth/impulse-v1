//! Offline Lambert scan pipeline; see `orbital-spec.md` section 4.
//! This module will host the heavy precomputation passes. Only signatures and
//! data types are present so wiring can begin without full algorithms.

use serde::{Deserialize, Serialize};

use super::strategic_graph_def::RouteId;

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
    _route_id: RouteId,
    _config: PrecomputeConfig,
) -> Result<RouteTable, String> {
    Err("route precompute not implemented".into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use crate::orbital_mechanics::astro_core::DAY;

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
