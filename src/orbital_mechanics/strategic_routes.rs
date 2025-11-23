//! Runtime LUT loader and interpolator; see `orbital-spec.md` section 5.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use super::route_precompute::RouteTable;
use super::strategic_graph_def::RouteId;

#[derive(Debug, Clone, Serialize, Deserialize)]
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
        let mtable = match mode {
            RouteMode::Minimal => &table.minimal,
            RouteMode::Normal => &table.normal,
            RouteMode::High => &table.high,
        };

        let phase = wrap_phase(t_now - self.t0, table.synodic_period);
        let (i0, i1, u) = bracket(&mtable.departure_offsets, phase, table.synodic_period)?;

        let lerp = |xs: &[f64]| xs[i0] + u * (xs[i1] - xs[i0]);

        let tof = lerp(&mtable.tof);
        let dv_total = lerp(&mtable.dv_total);
        let dv_depart = lerp(&mtable.dv_depart);
        let dv_arrive = lerp(&mtable.dv_arrive);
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
        })
    }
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
