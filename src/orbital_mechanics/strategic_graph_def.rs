//! Strategic node and route definitions; see `orbital-spec.md` section 3.

use bevy::math::DVec3;
use serde::{Deserialize, Serialize};

use crate::orbital_mechanics::astro_core::{KeplerianOrbit, state_at};
use crate::orbital_mechanics::solar_system::{BodyId, SolarSystem, state_of_body};

pub type NodeId = String;
pub type RouteId = String;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum NodeKind {
    CircularOrbit,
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
    FixedBodyFrame(FixedBodyFrameParams),
    DeepSpaceHub(DeepSpaceHubParams),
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
pub struct FixedBodyFrameParams {
    /// Altitude above the body's surface (m).
    pub altitude: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DeepSpaceHubParams {
    /// Inertial position offset from central body at epoch (m).
    pub position: [f64; 3],
    /// Inertial velocity relative to central body (m/s).
    pub velocity: [f64; 3],
    /// Epoch for the position/velocity (s).
    pub epoch: f64,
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

/// Resolve a node to inertial position/velocity at time `t` using its central body frame.
/// Currently supports circular parking orbits; other kinds return the parent body state.
pub fn state_of_node(sys: &SolarSystem, node: &Node, t: f64) -> Option<(DVec3, DVec3)> {
    let (body_r, body_v) = state_of_body(sys, &node.central_body, t)?;

    match (&node.kind, &node.params) {
        (NodeKind::CircularOrbit, NodeParams::CircularOrbit(params)) => {
            let body = sys.get(&node.central_body)?;
            let r_mag = body.radius + params.altitude;
            let orbit = KeplerianOrbit {
                a: r_mag,
                e: 0.0,
                i: params.inclination,
                omega: 0.0,
                arg_peri: 0.0,
                m0: 0.0,
                epoch: 0.0,
                mu: body.mu,
            };
            let (local_r, local_v) = state_at(&orbit, t);
            Some((body_r + local_r, body_v + local_v))
        }
        (NodeKind::FixedBodyFrame, NodeParams::FixedBodyFrame(params)) => {
            let body = sys.get(&node.central_body)?;
            let radial = DVec3::new(body.radius + params.altitude, 0.0, 0.0);
            Some((body_r + radial, body_v))
        }
        (NodeKind::DeepSpaceHub, NodeParams::DeepSpaceHub(params)) => {
            let dt = t - params.epoch;
            let r0 = DVec3::from(params.position);
            let v0 = DVec3::from(params.velocity);
            Some((body_r + r0 + v0 * dt, body_v + v0))
        }
        _ => Some((body_r, body_v)),
    }
}

/// Basic validation: check unique IDs and central-body existence.
pub fn validate_nodes(sys: &SolarSystem, nodes: &[Node]) -> Result<(), String> {
    use std::collections::HashSet;
    let mut ids = HashSet::new();
    for n in nodes {
        if !ids.insert(&n.id) {
            return Err(format!("duplicate node id {}", n.id));
        }
        if sys.get(&n.central_body).is_none() {
            return Err(format!(
                "node {} central body {} missing",
                n.id, n.central_body
            ));
        }
        match (&n.kind, &n.params) {
            (NodeKind::CircularOrbit, NodeParams::CircularOrbit(p)) => {
                if p.altitude <= 0.0 {
                    return Err(format!("node {} altitude must be >0", n.id));
                }
            }
            (NodeKind::FixedBodyFrame, NodeParams::FixedBodyFrame(p)) => {
                if p.altitude < 0.0 {
                    return Err(format!("node {} altitude must be >=0", n.id));
                }
            }
            (NodeKind::DeepSpaceHub, NodeParams::DeepSpaceHub(p)) => {
                if !p.epoch.is_finite() {
                    return Err(format!("node {} hub epoch not finite", n.id));
                }
            }
            _ => {}
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbital_mechanics::solar_system::Body;
    use approx::assert_relative_eq;

    #[test]
    fn state_of_node_circular_matches_radius() {
        let mu_c = 1.0e5;
        let center = Body {
            name: "C".into(),
            mu: mu_c,
            radius: 1000.0,
            parent: None,
            orbit: None,
        };
        let sys = SolarSystem::new(vec![center]).unwrap();
        let node = Node {
            id: "n1".into(),
            name: "N1".into(),
            central_body: "C".into(),
            kind: NodeKind::CircularOrbit,
            params: NodeParams::CircularOrbit(CircularOrbitParams {
                altitude: 500.0,
                inclination: 0.0,
            }),
        };
        let (r, _v) = state_of_node(&sys, &node, 0.0).unwrap();
        assert_relative_eq!(r.length(), 1500.0, max_relative = 1e-6);
    }

    #[test]
    fn state_of_node_fixed_body_frame_offsets() {
        let mu_c = 1.0e5;
        let center = Body {
            name: "C".into(),
            mu: mu_c,
            radius: 1000.0,
            parent: None,
            orbit: None,
        };
        let sys = SolarSystem::new(vec![center]).unwrap();
        let node = Node {
            id: "n1".into(),
            name: "N1".into(),
            central_body: "C".into(),
            kind: NodeKind::FixedBodyFrame,
            params: NodeParams::FixedBodyFrame(FixedBodyFrameParams { altitude: 50.0 }),
        };
        let (r, v) = state_of_node(&sys, &node, 0.0).unwrap();
        assert_relative_eq!(r.length(), 1050.0, max_relative = 1e-6);
        assert_relative_eq!(v.length(), 0.0, max_relative = 1e-12);
    }

    #[test]
    fn state_of_node_hub_propagates_linearly() {
        let center = Body {
            name: "C".into(),
            mu: 0.0,
            radius: 0.0,
            parent: None,
            orbit: None,
        };
        let sys = SolarSystem::new(vec![center]).unwrap();
        let node = Node {
            id: "hub".into(),
            name: "Hub".into(),
            central_body: "C".into(),
            kind: NodeKind::DeepSpaceHub,
            params: NodeParams::DeepSpaceHub(DeepSpaceHubParams {
                position: [10.0, 0.0, 0.0],
                velocity: [1.0, 0.0, 0.0],
                epoch: 0.0,
            }),
        };
        let (r0, v0) = state_of_node(&sys, &node, 0.0).unwrap();
        let (r1, v1) = state_of_node(&sys, &node, 5.0).unwrap();
        assert_relative_eq!(r0.x, 10.0, epsilon = 1e-6);
        assert_relative_eq!(v0.x, 1.0, epsilon = 1e-6);
        assert_relative_eq!(r1.x, 15.0, epsilon = 1e-6);
        assert_relative_eq!(v1.x, 1.0, epsilon = 1e-6);
    }

    #[test]
    fn validate_nodes_catches_missing_body_and_dupe() {
        let sys = SolarSystem::new(vec![Body {
            name: "A".into(),
            mu: 1.0,
            radius: 1.0,
            parent: None,
            orbit: None,
        }])
        .unwrap();
        let nodes = vec![
            Node {
                id: "x".into(),
                name: "X".into(),
                central_body: "A".into(),
                kind: NodeKind::CircularOrbit,
                params: NodeParams::CircularOrbit(CircularOrbitParams {
                    altitude: 10.0,
                    inclination: 0.0,
                }),
            },
            Node {
                id: "x".into(),
                name: "Dup".into(),
                central_body: "B".into(),
                kind: NodeKind::DeepSpaceHub,
                params: NodeParams::None,
            },
        ];
        assert!(validate_nodes(&sys, &nodes).is_err());
    }
}
