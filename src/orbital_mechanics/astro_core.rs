//! Astrodynamics and math utilities; see `orbital-spec.md` section 1.
//! Uses Bevy's double precision math types to avoid reinventing vector algebra.

use std::f64::consts::PI;

use bevy::math::{DMat3, DVec3};
use serde::{Deserialize, Serialize};

    pub use crate::orbital_mechanics::lambert::{solve_lambert, LambertResult, TransferDirection};

/// Gravitational constant (m^3 kg^-1 s^-2)
pub const G: f64 = 6.67430e-11;
/// Astronomical unit in meters.
pub const AU: f64 = 1.495_978_707e11;
/// Day in seconds.
pub const DAY: f64 = 86_400.0;

/// Keplerian orbit elements (classical, J2000-like frame).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct KeplerianOrbit {
    pub a: f64,        // semi-major axis (m)
    pub e: f64,        // eccentricity (0..1 for ellipse)
    pub i: f64,        // inclination (rad)
    pub omega: f64,    // longitude of ascending node (rad)
    pub arg_peri: f64, // argument of periapsis (rad)
    pub m0: f64,       // mean anomaly at epoch (rad)
    pub epoch: f64,    // epoch time (s)
    pub mu: f64,       // standard gravitational parameter (m^3/s^2)
}

/// Propagate an orbit to time `t`, returning position and velocity in the inertial frame.
pub fn state_at(orbit: &KeplerianOrbit, t: f64) -> (DVec3, DVec3) {
    let n = (orbit.mu / orbit.a.powi(3)).sqrt(); // mean motion
    let m = normalize_angle(orbit.m0 + n * (t - orbit.epoch));

    // Solve Kepler's equation for eccentric anomaly (elliptic only).
    let e_anom = solve_kepler_elliptic(m, orbit.e);
    let (sin_e, cos_e) = e_anom.sin_cos();

    // Position in orbital plane (PQW frame)
    let r_pqw = DVec3::new(
        orbit.a * (cos_e - orbit.e),
        orbit.a * (1.0 - orbit.e * orbit.e).sqrt() * sin_e,
        0.0,
    );
    // Velocity in PQW
    let n_over = (orbit.mu / orbit.a.powi(3)).sqrt();
    let factor = n_over * orbit.a / (1.0 - orbit.e * cos_e);
    let v_pqw = DVec3::new(
        -factor * sin_e,
        factor * (1.0 - orbit.e * orbit.e).sqrt() * cos_e,
        0.0,
    );

    let rot = rotation_matrix(orbit.i, orbit.omega, orbit.arg_peri);
    let r_eci = rot * r_pqw;
    let v_eci = rot * v_pqw;
    (r_eci, v_eci)
}

/// Create orbital elements from position/velocity at epoch.
/// Currently supports only elliptic, non-degenerate orbits.
pub fn orbit_from_state(r: DVec3, v: DVec3, mu: f64, epoch: f64) -> KeplerianOrbit {
    let r_norm = r.length();
    let v_norm = v.length();
    let h = r.cross(v);
    let h_norm = h.length();
    let k = DVec3::Z;
    let n_vec = k.cross(h);
    let n_norm = n_vec.length();

    let e_vec = (v.cross(h) / mu) - (r / r_norm);
    let e = e_vec.length();

    let energy = v_norm * v_norm / 2.0 - mu / r_norm;
    let a = -mu / (2.0 * energy);

    let i = (h.z / h_norm).acos();
    let omega = if n_norm > 1e-12 {
        n_vec.y.atan2(n_vec.x)
    } else {
        0.0
    };

    let arg_peri = if n_norm > 1e-12 && e > 1e-12 {
        let mut val = (n_vec.dot(e_vec) / (n_norm * e)).acos();
        if e_vec.z < 0.0 {
            val = 2.0 * PI - val;
        }
        val
    } else {
        0.0
    };

    let true_anom = if e > 1e-12 {
        let mut nu = (e_vec.dot(r) / (e * r_norm)).acos();
        if r.dot(v) < 0.0 {
            nu = 2.0 * PI - nu;
        }
        nu
    } else {
        // Circular: measure from ascending node
        let mut nu = if n_norm > 1e-12 {
            (n_vec.dot(r) / (n_norm * r_norm)).acos()
        } else {
            (r.x / r_norm).acos()
        };
        if r.z < 0.0 {
            nu = 2.0 * PI - nu;
        }
        nu
    };

    let e_anom = 2.0 * ((true_anom / 2.0).tan() * ((1.0 - e) / (1.0 + e)).sqrt()).atan();
    let m0 = e_anom - e * e_anom.sin();

    KeplerianOrbit {
        a,
        e,
        i,
        omega,
        arg_peri,
        m0: normalize_angle(m0),
        epoch,
        mu,
    }
}

fn normalize_angle(theta: f64) -> f64 {
    let mut t = theta % (2.0 * PI);
    if t < 0.0 {
        t += 2.0 * PI;
    }
    t
}

fn solve_kepler_elliptic(m: f64, e: f64) -> f64 {
    // Newton-Raphson with safe iteration count
    let mut e_anom = m;
    for _ in 0..15 {
        let f = e_anom - e * e_anom.sin() - m;
        let fp = 1.0 - e * e_anom.cos();
        let delta = f / fp;
        e_anom -= delta;
        if delta.abs() < 1e-12 {
            break;
        }
    }
    e_anom
}

fn rotation_matrix(i: f64, omega: f64, arg_peri: f64) -> DMat3 {
    let (sin_o, cos_o) = omega.sin_cos();
    let (sin_i, cos_i) = i.sin_cos();
    let (sin_w, cos_w) = arg_peri.sin_cos();

    // Combined rotation: Rz(omega) * Rx(i) * Rz(arg_peri)
    let r11 = cos_o * cos_w - sin_o * sin_w * cos_i;
    let r12 = -cos_o * sin_w - sin_o * cos_w * cos_i;
    let r13 = sin_o * sin_i;
    let r21 = sin_o * cos_w + cos_o * sin_w * cos_i;
    let r22 = -sin_o * sin_w + cos_o * cos_w * cos_i;
    let r23 = -cos_o * sin_i;
    let r31 = sin_w * sin_i;
    let r32 = cos_w * sin_i;
    let r33 = cos_i;

    DMat3::from_cols(
        DVec3::new(r11, r21, r31),
        DVec3::new(r12, r22, r32),
        DVec3::new(r13, r23, r33),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn circular_orbit_quarter_period() {
        let mu_sun = 1.327e20;
        let a = AU;
        let n = (mu_sun / a.powi(3)).sqrt();
        let period = 2.0 * PI / n;

        let orbit = KeplerianOrbit {
            a,
            e: 0.0,
            i: 0.0,
            omega: 0.0,
            arg_peri: 0.0,
            m0: 0.0,
            epoch: 0.0,
            mu: mu_sun,
        };

        let (r0, _) = state_at(&orbit, 0.0);
        let (r_quarter, _) = state_at(&orbit, period / 4.0);

        assert_relative_eq!(r0.x, a, max_relative = 1e-12);
        assert_relative_eq!(r0.y, 0.0, max_relative = 1e-12);

        assert_relative_eq!(r_quarter.x, 0.0, epsilon = 1e-5);
        assert_relative_eq!(r_quarter.y, a, epsilon = 1e-5);
    }

    #[test]
    fn eccentric_periapsis_radius_matches_geometry() {
        let mu = 3.986e14;
        let a = 10_000_000.0;
        let e = 0.1;
        let orbit = KeplerianOrbit {
            a,
            e,
            i: 0.0,
            omega: 0.0,
            arg_peri: 0.0,
            m0: 0.0, // periapsis at epoch
            epoch: 0.0,
            mu,
        };
        let (r, v) = state_at(&orbit, 0.0);
        assert_relative_eq!(r.length(), a * (1.0 - e), max_relative = 1e-12);
        // Specific orbital energy should match -mu/(2a)
        let energy = v.length_squared() / 2.0 - mu / r.length();
        assert_relative_eq!(energy, -mu / (2.0 * a), max_relative = 1e-12);
    }

    #[test]
    fn orbit_from_state_round_trip_preserves_elements() {
        let mu = 1.3271244e20;
        let orbit = KeplerianOrbit {
            a: AU,
            e: 0.0167,
            i: 0.05,
            omega: 1.0,
            arg_peri: 0.3,
            m0: 0.8,
            epoch: 0.0,
            mu,
        };
        let (r, v) = state_at(&orbit, orbit.epoch);
        let recon = orbit_from_state(r, v, mu, orbit.epoch);

        assert_relative_eq!(recon.a, orbit.a, max_relative = 1e-6);
        assert_relative_eq!(recon.e, orbit.e, max_relative = 1e-6);
        assert_relative_eq!(recon.i, orbit.i, max_relative = 1e-6);
    }

    #[test]
    fn lambert_matches_coplanar_hohmann_speeds() {
        // Circular arc 60 degrees; time set to circular travel time on 1 AU orbit.
        let mu = 1.0;
        let r1 = DVec3::new(1.0, 0.0, 0.0);
        let theta = PI / 3.0;
        let r2 = DVec3::new(theta.cos(), theta.sin(), 0.0);
        let n = (mu / 1.0_f64.powi(3)).sqrt(); // =1
        let tof = theta / n; // time to move 60deg on circular path

        let sol = solve_lambert(r1, r2, tof, mu, TransferDirection::ShortWay).expect("lambert");
        let v1_mag = sol.v1.length();
        let v2_mag = sol.v2.length();
        let v_circ = 1.0;

        assert!(v1_mag.is_finite() && v2_mag.is_finite());
        assert_relative_eq!(v1_mag, v_circ, max_relative = 0.1);
        assert_relative_eq!(v2_mag, v_circ, max_relative = 0.1);
    }
}
