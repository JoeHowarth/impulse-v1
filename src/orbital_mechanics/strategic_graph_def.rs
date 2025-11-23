//! Strategic node and route definitions; see `orbital-spec.md` section 3.

use serde::{Deserialize, Serialize};

use super::solar_system::BodyId;

pub type NodeId = String;
pub type RouteId = String;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum NodeKind {
    CircularOrbit,
    LagrangePoint,
    FixedBodyFrame,
    DeepSpaceHub,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CircularOrbitParams {
    pub altitude: f64,
    pub inclination: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub enum NodeParams {
    CircularOrbit(CircularOrbitParams),
    #[default]
    None,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Node {
    pub id: NodeId,
    pub name: String,
    pub central_body: BodyId,
    pub kind: NodeKind,
    #[serde(default)]
    pub params: NodeParams,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LambertBranchConfig {
    pub max_revs: u32,
    pub allow_long_way: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RouteDef {
    pub id: RouteId,
    pub from: NodeId,
    pub to: NodeId,
    pub central_body: BodyId,
    pub max_tof: f64,
    pub lambert_branches: LambertBranchConfig,
}
