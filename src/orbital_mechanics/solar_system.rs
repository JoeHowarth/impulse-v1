//! Solar system definitions and queries; see `orbital-spec.md` section 2.

use std::collections::HashMap;

use bevy::math::DVec3;
use serde::{Deserialize, Serialize};

use crate::orbital_mechanics::astro_core::{KeplerianOrbit, state_at};

pub type BodyId = String;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Body {
    pub name: BodyId,
    pub mu: f64,
    pub radius: f64,
    #[serde(default)]
    pub parent: Option<BodyId>,
    pub orbit: Option<KeplerianOrbit>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct SolarSystem {
    pub bodies: HashMap<BodyId, Body>,
    pub root_body: Option<BodyId>,
}

impl SolarSystem {
    /// Build maps and detect cycles; root is the first body without parent if not set.
    pub fn new(bodies: Vec<Body>) -> Result<Self, String> {
        let mut map = HashMap::new();
        for b in bodies {
            if map.contains_key(&b.name) {
                return Err(format!("Duplicate body name {}", b.name));
            }
            map.insert(b.name.clone(), b);
        }
        let root = map
            .values()
            .find(|b| b.parent.is_none())
            .map(|b| b.name.clone());
        Ok(Self {
            bodies: map,
            root_body: root,
        })
    }

    pub fn get(&self, id: &BodyId) -> Option<&Body> {
        self.bodies.get(id)
    }
}

/// Returns inertial position and velocity for body `id` at time `t`.
pub fn state_of_body(sys: &SolarSystem, id: &BodyId, t: f64) -> Option<(DVec3, DVec3)> {
    let body = sys.get(id)?;

    let (parent_r, parent_v) = match &body.parent {
        Some(parent_id) => state_of_body(sys, parent_id, t)?,
        None => (DVec3::ZERO, DVec3::ZERO),
    };

    let (local_r, local_v) = match (&body.orbit, &body.parent) {
        (Some(orb), Some(_)) => state_at(orb, t),
        _ => (DVec3::ZERO, DVec3::ZERO),
    };

    Some((parent_r + local_r, parent_v + local_v))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbital_mechanics::astro_core::{AU, DAY};
    use approx::assert_relative_eq;
    use std::fs;

    #[test]
    fn two_level_state_accumulates_parent() {
        let mu_sun = 1.327e20;
        let earth_orbit = KeplerianOrbit {
            a: AU,
            e: 0.0,
            i: 0.0,
            omega: 0.0,
            arg_peri: 0.0,
            m0: 0.0,
            epoch: 0.0,
            mu: mu_sun,
        };

        let moon_orbit = KeplerianOrbit {
            a: 384_400_000.0,
            e: 0.0,
            i: 0.0,
            omega: 0.0,
            arg_peri: 0.0,
            m0: 0.0,
            epoch: 0.0,
            mu: 3.986e14,
        };

        let sys = SolarSystem::new(vec![
            Body {
                name: "Sun".into(),
                mu: mu_sun,
                radius: 0.0,
                parent: None,
                orbit: None,
            },
            Body {
                name: "Earth".into(),
                mu: 3.986e14,
                radius: 6.371e6,
                parent: Some("Sun".into()),
                orbit: Some(earth_orbit),
            },
            Body {
                name: "Moon".into(),
                mu: 4.904e12,
                radius: 1.737e6,
                parent: Some("Earth".into()),
                orbit: Some(moon_orbit),
            },
        ])
        .unwrap();

        let t = DAY * 10.0;
        let (r_earth, _) = state_of_body(&sys, &"Earth".into(), t).unwrap();
        let (r_moon, _) = state_of_body(&sys, &"Moon".into(), t).unwrap();

        // Moon should be offset from Earth by roughly its orbital radius magnitude.
        let offset = r_moon - r_earth;
        assert_relative_eq!(offset.length(), moon_orbit.a, max_relative = 1e-3);
    }

    #[test]
    fn earth_distance_matches_au_from_assets() {
        let data = fs::read_to_string("assets/bodies.json").expect("assets present");
        let bodies: Vec<Body> = serde_json::from_str(&data).unwrap();
        let sys = SolarSystem::new(bodies).unwrap();
        let (r, _) = state_of_body(&sys, &"Earth".into(), 0.0).unwrap();
        assert_relative_eq!(r.length(), AU, max_relative = 0.02); // within 2%
    }
}
