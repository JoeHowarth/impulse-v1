//! Player-facing summaries and helpers; see `orbital-spec.md` section 6.

use serde::{Deserialize, Serialize};

use super::strategic_graph_def::RouteId;
use super::strategic_routes::{RouteDB, RouteMode};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ModeSummary {
    pub mode: RouteMode,
    pub tof_days: f64,
    pub dv_km_s: f64,
    pub window_efficiency: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RouteSummary {
    pub route_id: RouteId,
    pub current_time: f64,
    pub modes: Vec<ModeSummary>,
}

pub fn summarize_route(db: &RouteDB, route_id: &RouteId, t_now: f64) -> Option<RouteSummary> {
    let sample_for = |mode: RouteMode| db.query_route(route_id, mode.clone(), t_now);

    let modes = [RouteMode::Minimal, RouteMode::Normal, RouteMode::High]
        .iter()
        .filter_map(|m| sample_for(m.clone()).map(|s| (m.clone(), s)))
        .map(|(mode, s)| ModeSummary {
            mode,
            tof_days: s.tof / 86_400.0,
            dv_km_s: s.dv_total / 1000.0,
            window_efficiency: s.window_efficiency,
        })
        .collect::<Vec<_>>();

    if modes.is_empty() {
        return None;
    }

    Some(RouteSummary {
        route_id: route_id.clone(),
        current_time: t_now,
        modes,
    })
}
