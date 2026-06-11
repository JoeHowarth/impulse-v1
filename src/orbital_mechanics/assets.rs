//! Lightweight JSON loading and validation helpers for bodies, nodes, routes, and LUTs.
//! These keep file I/O and validation in one place so the rest of the code can assume
//! the data is well-formed. No schema/versioning fuss—if a file doesn't match the
//! current structs, serde will error and bubble up.

use std::{collections::HashMap, fs, path::Path};

use serde::de::DeserializeOwned;

use crate::orbital_mechanics::{
    route_precompute::RouteTable,
    solar_system::{Body, SolarSystem},
    strategic_graph_def::{Node, NodeId, RouteDef, validate_nodes},
    strategic_routes::RouteDB,
};

/// Generic JSON reader with friendly string errors.
fn read_json_file<T: DeserializeOwned>(path: impl AsRef<Path>) -> Result<T, String> {
    let data = fs::read_to_string(&path)
        .map_err(|e| format!("read {}: {}", path.as_ref().display(), e))?;
    serde_json::from_str(&data).map_err(|e| format!("parse {}: {}", path.as_ref().display(), e))
}

/// Load bodies and build a SolarSystem map.
pub fn load_bodies(path: impl AsRef<Path>) -> Result<SolarSystem, String> {
    let bodies: Vec<Body> = read_json_file(path)?;
    SolarSystem::new(bodies)
}

/// Build a node map with duplicate detection.
pub fn node_map(nodes: &[Node]) -> Result<HashMap<NodeId, Node>, String> {
    let mut map = HashMap::new();
    for n in nodes {
        if map.contains_key(&n.id) {
            return Err(format!("duplicate node id {}", n.id));
        }
        map.insert(n.id.clone(), n.clone());
    }
    Ok(map)
}

/// Load nodes and validate against the provided solar system.
pub fn load_nodes(path: impl AsRef<Path>, sys: &SolarSystem) -> Result<Vec<Node>, String> {
    let nodes: Vec<Node> = read_json_file(path)?;
    validate_nodes(sys, &nodes)?;
    Ok(nodes)
}

/// Validate route definitions against known nodes (ids, central body, 0-rev scope).
pub fn validate_routes(routes: &[RouteDef], nodes: &HashMap<NodeId, Node>) -> Result<(), String> {
    use std::collections::HashSet;
    let mut ids = HashSet::new();
    for r in routes {
        if !ids.insert(&r.id) {
            return Err(format!("duplicate route id {}", r.id));
        }
        let from = nodes
            .get(&r.from)
            .ok_or_else(|| format!("route {} from node {} missing", r.id, r.from))?;
        let to = nodes
            .get(&r.to)
            .ok_or_else(|| format!("route {} to node {} missing", r.id, r.to))?;
        if from.central_body != r.central_body || to.central_body != r.central_body {
            return Err(format!(
                "route {} central_body {} must match both nodes ({} vs {})",
                r.id, r.central_body, from.central_body, to.central_body
            ));
        }
        if r.lambert_branches.max_revs > 0 {
            return Err(format!(
                "route {} requests {} revs; only 0-rev supported",
                r.id, r.lambert_branches.max_revs
            ));
        }
    }
    Ok(())
}

/// Load route definitions and validate them.
pub fn load_routes(
    path: impl AsRef<Path>,
    nodes: &HashMap<NodeId, Node>,
) -> Result<Vec<RouteDef>, String> {
    let routes: Vec<RouteDef> = read_json_file(path)?;
    validate_routes(&routes, nodes)?;
    Ok(routes)
}

/// Load a bundle of route tables into a RouteDB (t0 provided by caller).
pub fn load_route_tables(path: impl AsRef<Path>, t0: f64) -> Result<RouteDB, String> {
    let tables: Vec<RouteTable> = read_json_file(path)?;
    RouteDB::from_tables(tables, t0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbital_mechanics::strategic_graph_def::{
        CircularOrbitParams, DeepSpaceHubParams, LambertBranchConfig, NodeKind, NodeParams,
    };
    use tempfile::NamedTempFile;

    fn write_temp_json<T: serde::Serialize>(value: &T) -> NamedTempFile {
        let file = NamedTempFile::new().unwrap();
        serde_json::to_writer_pretty(&file, value).unwrap();
        file
    }

    #[test]
    fn load_nodes_rejects_bad_body() {
        let sys = SolarSystem::new(vec![Body {
            name: "Sun".into(),
            mu: 1.0,
            radius: 1.0,
            parent: None,
            orbit: None,
        }])
        .unwrap();

        let nodes = vec![Node {
            id: "n1".into(),
            name: "n1".into(),
            central_body: "Missing".into(),
            kind: NodeKind::CircularOrbit,
            params: NodeParams::CircularOrbit(CircularOrbitParams {
                altitude: 10.0,
                inclination: 0.0,
            }),
        }];
        let f = write_temp_json(&nodes);
        let err = load_nodes(f.path(), &sys).unwrap_err();
        assert!(err.contains("missing") || err.contains("Missing"));
    }

    #[test]
    fn validate_routes_checks_central_body_and_ids() {
        let sys = SolarSystem::new(vec![Body {
            name: "Sun".into(),
            mu: 1.0,
            radius: 1.0,
            parent: None,
            orbit: None,
        }])
        .unwrap();
        let nodes = vec![
            Node {
                id: "A".into(),
                name: "A".into(),
                central_body: "Sun".into(),
                kind: NodeKind::CircularOrbit,
                params: NodeParams::CircularOrbit(CircularOrbitParams {
                    altitude: 10.0,
                    inclination: 0.0,
                }),
            },
            Node {
                id: "B".into(),
                name: "B".into(),
                central_body: "Sun".into(),
                kind: NodeKind::DeepSpaceHub,
                params: NodeParams::DeepSpaceHub(DeepSpaceHubParams {
                    position: [0.0, 0.0, 0.0],
                    velocity: [0.0, 0.0, 0.0],
                    epoch: 0.0,
                }),
            },
        ];
        validate_nodes(&sys, &nodes).unwrap();
        let map = node_map(&nodes).unwrap();
        let routes = vec![
            RouteDef {
                id: "r1".into(),
                from: "A".into(),
                to: "B".into(),
                central_body: "Sun".into(),
                max_tof: 1.0,
                lambert_branches: LambertBranchConfig {
                    max_revs: 0,
                    allow_long_way: true,
                },
            },
            RouteDef {
                id: "r1".into(), // duplicate id
                from: "A".into(),
                to: "B".into(),
                central_body: "Sun".into(),
                max_tof: 1.0,
                lambert_branches: LambertBranchConfig {
                    max_revs: 0,
                    allow_long_way: true,
                },
            },
        ];
        assert!(validate_routes(&routes, &map).is_err());

        let bad_central = vec![RouteDef {
            id: "r2".into(),
            from: "A".into(),
            to: "B".into(),
            central_body: "Mars".into(),
            max_tof: 1.0,
            lambert_branches: LambertBranchConfig {
                max_revs: 0,
                allow_long_way: true,
            },
        }];
        assert!(validate_routes(&bad_central, &map).is_err());
    }

    #[test]
    fn load_route_tables_builds_db() {
        let table = RouteTable {
            route_id: "r".into(),
            central_body: "C".into(),
            zero_rev_only: true,
            allow_long_way: true,
            synodic_period: 10.0,
            minimal: Default::default(),
            normal: Default::default(),
            high: Default::default(),
        };
        let file = write_temp_json(&vec![table]);
        let db = load_route_tables(file.path(), 0.0).unwrap();
        assert!(db.routes.contains_key("r"));
    }
}
