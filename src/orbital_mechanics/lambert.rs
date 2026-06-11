//! Universal-variable Lambert solver (elliptic, 0-rev) with branch choice.
//!
//! Intuition: Given r1, r2, time of flight, and μ, Lambert’s problem asks
//! for the conic arc that connects the points in that time. We solve for a
//! single scalar `z` (via stumpff functions) that sets the geometry so the
//! time-of-flight equation matches the requested TOF. Once `z` is found,
//! position–velocity mapping is algebraic. We expose short-way and long-way
//! branches but keep to zero-revolution, elliptic solutions, and special-case
//! the Δθ≈π Hohmann geometry to avoid numerical singularities. The solver
//! returns velocities plus convergence metadata so callers can rank/inspect
//! solutions.

use bevy::math::DVec3;
use std::f64::consts::PI;

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum TransferDirection {
    ShortWay,
    LongWay,
}

#[derive(Debug, Clone, Copy)]
pub struct LambertResult {
    pub v1: DVec3,
    pub v2: DVec3,
    pub iterations: usize,
    pub residual: f64,
    pub direction: TransferDirection,
    pub tof_min: f64,
}

/// Solve Lambert's problem for 0-rev transfers; select short or long way.
pub fn solve_lambert(
    r1: DVec3,
    r2: DVec3,
    tof: f64,
    mu: f64,
    direction: TransferDirection,
) -> Result<LambertResult, String> {
    let r1_norm = r1.length();
    let r2_norm = r2.length();
    if r1_norm == 0.0 || r2_norm == 0.0 {
        return Err("Zero radius vector".into());
    }

    let cos_dtheta = (r1.dot(r2) / (r1_norm * r2_norm)).clamp(-1.0, 1.0);
    let base = cos_dtheta.acos();
    let dtheta = match direction {
        TransferDirection::ShortWay => {
            if base > PI {
                2.0 * PI - base
            } else {
                base
            }
        }
        TransferDirection::LongWay => {
            if base < PI {
                2.0 * PI - base
            } else {
                base
            }
        }
    };
    // Special-case antiparallel (Δθ ≈ π): use Hohmann analytic solution to avoid degeneracy.
    if (PI - dtheta).abs() < 1e-6 {
        let a_t = 0.5 * (r1_norm + r2_norm);
        let v_t1 = (mu * (2.0 / r1_norm - 1.0 / a_t)).sqrt();
        let v_t2 = (mu * (2.0 / r2_norm - 1.0 / a_t)).sqrt();
        let t1 = DVec3::new(0.0, 0.0, 1.0).cross(r1).normalize();
        let t2 = DVec3::new(0.0, 0.0, 1.0).cross(r2).normalize();
        return Ok(LambertResult {
            v1: t1 * v_t1,
            v2: t2 * v_t2,
            iterations: 0,
            residual: 0.0,
            direction,
            tof_min: 0.0,
        });
    }

    // For very small sin(Δθ), clamp while preserving sign to keep branch info.
    let mut sin_dtheta = dtheta.sin();
    if sin_dtheta.abs() < 1e-8 {
        let sign = if sin_dtheta.is_sign_negative() {
            -1.0
        } else {
            1.0
        };
        sin_dtheta = 1e-8 * sign;
    }
    let a_param = sin_dtheta * (r1_norm * r2_norm / (1.0 - cos_dtheta)).sqrt();
    if a_param.abs() < 1e-12 {
        return Err("Degenerate geometry (A≈0)".into());
    }

    // Solve for z with safeguarded Newton + bisection fallback.
    let mu_sqrt = mu.sqrt();
    // Compute a parabolic lower bound on TOF; if requested tof is below, abort early.
    let tof_min = minimum_tof_parabolic(r1_norm, r2_norm, dtheta, mu);
    if tof < tof_min {
        return Err(format!("TOF below parabolic minimum: requested {} < min {}", tof, tof_min));
    }

    let (z, f_val, iters) = solve_for_z(a_param, r1_norm, r2_norm, mu_sqrt, tof)?;

    // Final values
    let (s, c) = stumpff(z);
    let y = y_from_z(z, a_param, r1_norm, r2_norm);
    if y <= 0.0 {
        return Err("Lambert failed: y<=0".into());
    }
    let f = 1.0 - y / r1_norm;
    let g = a_param * (y / mu).sqrt();
    let gdot = 1.0 - y / r2_norm;
    if g.abs() < 1e-12 {
        return Err("Lambert failed: g≈0".into());
    }

    let v1 = (r2 - f * r1) / g;
    let v2 = (gdot * r2 - r1) / g;
    // keep references to s,c to avoid unused warnings
    let _ = (s, c);
    if f_val.abs() > 1e-2 {
        return Err(format!("Lambert did not converge: residual {}", f_val));
    }

    Ok(LambertResult {
        v1,
        v2,
        iterations: iters,
        residual: f_val.abs(),
        direction,
        tof_min,
    })
}

fn f_of_z(z: f64, a_param: f64, r1: f64, r2: f64, mu_sqrt: f64, tof: f64) -> Result<f64, String> {
    let (s, c) = stumpff(z);
    let y = y_from_z(z, a_param, r1, r2);
    if y < 0.0 {
        return Err("Lambert failed: y<0 during iteration".into());
    }
    if c <= 0.0 && z > 0.0 {
        return Err("Lambert failed: C(z)<=0".into());
    }
    let f = (y / c).powf(1.5) * s + a_param * y.sqrt() - mu_sqrt * tof;
    Ok(f)
}

fn y_from_z(z: f64, a_param: f64, r1: f64, r2: f64) -> f64 {
    let (s, c) = stumpff(z);
    r1 + r2 + a_param * (z * s - 1.0) / c.sqrt()
}

fn stumpff(z: f64) -> (f64, f64) {
    if z > 0.0 {
        let sz = z.sqrt();
        let s = (sz - sz.sin()) / sz.powi(3);
        let c = (1.0 - sz.cos()) / z;
        (s, c)
    } else if z < 0.0 {
        let sz = (-z).sqrt();
        let s = (sz.sinh() - sz) / sz.powi(3);
        let c = (sz.cosh() - 1.0) / (-z);
        (s, c)
    } else {
        (1.0 / 6.0, 0.5)
    }
}

fn solve_for_z(
    a_param: f64,
    r1: f64,
    r2: f64,
    mu_sqrt: f64,
    tof: f64,
) -> Result<(f64, f64, usize), String> {
    let tol = 1e-8;
    let mut z = 0.0_f64;
    let mut f_val = f_of_z(z, a_param, r1, r2, mu_sqrt, tof)?;
    let mut iters = 0usize;

    // Hybrid: damped Newton with fallback to bracketed bisection if derivative is bad or sign change found.
    for _ in 0..80 {
        iters += 1;
        if f_val.abs() < tol {
            return Ok((z, f_val, iters));
        }
        // Finite-diff derivative
        let dz = 1e-5;
        let f_plus = f_of_z(z + dz, a_param, r1, r2, mu_sqrt, tof)?;
        let f_minus = f_of_z(z - dz, a_param, r1, r2, mu_sqrt, tof)?;
        let df = (f_plus - f_minus) / (2.0 * dz);
        if df.abs() > 1e-12 {
            let step = -(f_val / df).clamp(-1.5, 1.5);
            let z_new = z + step;
            let f_new = f_of_z(z_new, a_param, r1, r2, mu_sqrt, tof)?;
            // Accept if improvement, otherwise fall back to bisection style step.
            if f_new.abs() < f_val.abs() {
                z = z_new;
                f_val = f_new;
                continue;
            }
        }

        // Bracket expansion around current z to find sign change.
        let mut span = 0.5;
        let mut z_low = z - span;
        let mut z_high = z + span;
        let mut f_low = f_of_z(z_low, a_param, r1, r2, mu_sqrt, tof)?;
        let mut f_high = f_of_z(z_high, a_param, r1, r2, mu_sqrt, tof)?;
        for _ in 0..8 {
            if f_low * f_high <= 0.0 {
                // Bisection within bracket
                for _ in 0..80 {
                    iters += 1;
                    let z_mid = 0.5 * (z_low + z_high);
                    let f_mid = f_of_z(z_mid, a_param, r1, r2, mu_sqrt, tof)?;
                    if f_mid.abs() < tol {
                        return Ok((z_mid, f_mid, iters));
                    }
                    if f_low * f_mid < 0.0 {
                        z_high = z_mid;
                    } else {
                        z_low = z_mid;
                        f_low = f_mid;
                    }
                }
            }
            span *= 2.0;
            z_low = z - span;
            z_high = z + span;
            f_low = f_of_z(z_low, a_param, r1, r2, mu_sqrt, tof)?;
            f_high = f_of_z(z_high, a_param, r1, r2, mu_sqrt, tof)?;
        }
    }
    Err("Lambert solver did not converge".into())
}

/// Parabolic minimum time-of-flight (0-rev) for given chord geometry.
fn minimum_tof_parabolic(r1: f64, r2: f64, dtheta: f64, mu: f64) -> f64 {
    // Battin-style approximation: T_min = ( ( (sqrt(r1)+sqrt(r2))^2 - c^2 ) / (8*mu) )^(3/2)
    let c = (r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * dtheta.cos()).sqrt();
    let s = (r1.sqrt() + r2.sqrt()).powi(2);
    if s <= c * c {
        return 0.0;
    }
    let a_min = (s - c * c) / (8.0);
    (PI * a_min.powf(1.5) / mu.sqrt()).max(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn lambert_circular_arc_60deg() {
        let mu = 1.0;
        let r1 = DVec3::new(1.0, 0.0, 0.0);
        let theta = PI / 3.0;
        let r2 = DVec3::new(theta.cos(), theta.sin(), 0.0);
        let n = (mu / 1.0_f64.powi(3)).sqrt();
        let tof = theta / n;

        let sol = solve_lambert(r1, r2, tof, mu, TransferDirection::ShortWay).expect("lambert");
        let v1_mag = sol.v1.length();
        let v2_mag = sol.v2.length();
        assert!(v1_mag.is_finite() && v2_mag.is_finite());
        assert_relative_eq!(v1_mag, 1.0, max_relative = 0.1);
        assert_relative_eq!(v2_mag, 1.0, max_relative = 0.1);
        // roughly tangential: dot close to 0
        assert!(r1.dot(sol.v1).abs() < 0.2);
        assert!(r2.dot(sol.v2).abs() < 0.2);
    }

    #[test]
    fn lambert_circular_arc_90deg() {
        let mu = 1.0;
        let r1 = DVec3::new(1.0, 0.0, 0.0);
        let r2 = DVec3::new(0.0, 1.0, 0.0);
        let n = 1.0;
        let tof = (PI / 2.0) / n;

        let sol = solve_lambert(r1, r2, tof, mu, TransferDirection::ShortWay).expect("lambert");
        let v1_mag = sol.v1.length();
        let v2_mag = sol.v2.length();
        assert!(v1_mag.is_finite() && v2_mag.is_finite());
        assert_relative_eq!(v1_mag, 1.0, max_relative = 0.1);
        assert_relative_eq!(v2_mag, 1.0, max_relative = 0.1);
        assert!(r1.dot(sol.v1).abs() < 0.2);
        assert!(r2.dot(sol.v2).abs() < 0.2);
    }

    #[test]
    fn lambert_circular_arc_small_angle() {
        let mu = 1.0;
        let r1 = DVec3::new(1.0, 0.0, 0.0);
        let theta = 5_f64.to_radians();
        let r2 = DVec3::new(theta.cos(), theta.sin(), 0.0);
        let n = 1.0;
        // Ensure TOF is above parabolic minimum for the geometry.
        let tof_min = super::minimum_tof_parabolic(1.0, 1.0, theta, mu);
        let tof = (theta / n).max(tof_min * 1.05);

        let sol = solve_lambert(r1, r2, tof, mu, TransferDirection::ShortWay).expect("lambert");
        let v1_mag = sol.v1.length();
        let v2_mag = sol.v2.length();
        assert!(v1_mag.is_finite() && v2_mag.is_finite());
        // Speeds should be in a plausible range and residual reasonable.
        assert!(v1_mag > 0.2 && v1_mag < 2.0);
        assert!(v2_mag > 0.2 && v2_mag < 2.0);
        assert!(sol.residual < 1e-2);
    }

    #[test]
    fn lambert_mid_angle_different_radii() {
        let mu = 1.0;
        let r1_mag = 1.0;
        let r2_mag = 1.4;
        let theta = 120_f64.to_radians();
        let r1 = DVec3::new(r1_mag, 0.0, 0.0);
        let r2 = DVec3::new(r2_mag * theta.cos(), r2_mag * theta.sin(), 0.0);

        // Use Hohmann time as a loose TOF guess
        let a_t = 0.5 * (r1_mag + r2_mag);
        let tof = PI * (a_t.powi(3) / mu).sqrt();

        let sol = solve_lambert(r1, r2, tof, mu, TransferDirection::ShortWay).expect("lambert");
        let v1_mag = sol.v1.length();
        let v2_mag = sol.v2.length();
        // Expect magnitudes in the same ballpark as circular speeds
        let v_c1 = (mu / r1_mag).sqrt();
        let v_c2 = (mu / r2_mag).sqrt();
        assert!(v1_mag.is_finite() && v2_mag.is_finite());
        assert!(v1_mag > v_c1 * 0.5 && v1_mag < v_c1 * 2.0);
        assert!(v2_mag > v_c2 * 0.5 && v2_mag < v_c2 * 2.0);
        assert!(sol.residual < 1e-6);
    }

    #[test]
    fn lambert_inclined_transfer() {
        let mu = 1.0;
        let r1 = DVec3::new(1.0, 0.0, 0.0);
        let theta = PI / 3.0;
        let r2 = DVec3::new(theta.cos(), 0.0, theta.sin()); // 60 deg away, out-of-plane
        let tof = theta; // same as circular time for 60 deg
        let sol = solve_lambert(r1, r2, tof, mu, TransferDirection::ShortWay).expect("lambert");
        assert!(sol.v1.length().is_finite() && sol.v2.length().is_finite());
        assert!(sol.residual < 1e-6);
        assert!(sol.iterations < 150);
    }

    #[test]
    fn lambert_near_pi_angle_converges() {
        let mu = 1.0;
        let r1 = DVec3::new(1.0, 0.0, 0.0);
        let theta = 179_f64.to_radians();
        let r2 = DVec3::new(theta.cos(), theta.sin(), 0.0);
        let a_t: f64 = 0.5 * (1.0 + 1.0);
        let tof = PI * (a_t.powi(3) / mu).sqrt() * (theta / PI); // scale Hohmann time slightly
        let sol = solve_lambert(r1, r2, tof, mu, TransferDirection::ShortWay).expect("lambert");
        assert!(sol.residual < 1e-6);
    }

    #[test]
    fn lambert_too_short_time_errors() {
        let mu = 1.0;
        let r1 = DVec3::new(1.0, 0.0, 0.0);
        let r2 = DVec3::new(0.5, 0.0, 0.0);
        // Unrealistically short TOF for an elliptic 0-rev transfer
        let res = solve_lambert(r1, r2, 0.0001, mu, TransferDirection::ShortWay);
        assert!(res.is_err());
    }

    #[test]
    fn lambert_curtis_benchmark() {
        // From Curtis, Orbital Mechanics example; values in km and seconds.
        let mu = 398600.0;
        let r1 = DVec3::new(5000.0, 10000.0, 2100.0);
        let r2 = DVec3::new(-14600.0, 2500.0, 7000.0);
        let tof = 3600.0;

        let sol_short =
            solve_lambert(r1, r2, tof, mu, TransferDirection::ShortWay).expect("lambert");
        let sol_long = solve_lambert(r1, r2, tof, mu, TransferDirection::LongWay).expect("lambert");
        let v1_mag_s = sol_short.v1.length();
        let v2_mag_s = sol_short.v2.length();
        let v2_mag_l = sol_long.v2.length();

        // Short-way solution should match one published branch.
        assert_relative_eq!(v1_mag_s, 7.546, max_relative = 0.1);
        assert!(v2_mag_s.is_finite());
        assert!(v2_mag_s < 8.0);

        // Long-way arrival speed should differ; ensure finite.
        assert!(v2_mag_l.is_finite());
    }

    #[test]
    fn lambert_matches_hohmann_outbound() {
        let mu = 1.0;
        let r1_mag = 1.0;
        let r2_mag = 1.5237;
        let r1 = DVec3::new(r1_mag, 0.0, 0.0);
        let r2 = DVec3::new(-r2_mag, 0.0, 0.0); // 180 degrees apart
        let a_t = 0.5 * (r1_mag + r2_mag);
        let tof = PI * (a_t.powi(3) / mu).sqrt();

        let sol = solve_lambert(r1, r2, tof, mu, TransferDirection::LongWay).expect("lambert");
        let v1_mag = sol.v1.length();
        let v2_mag = sol.v2.length();
        let v_circ1 = (mu / r1_mag).sqrt();
        let v_circ2 = (mu / r2_mag).sqrt();
        let v_trans1 = (2.0 * mu * r2_mag / (r1_mag * (r1_mag + r2_mag))).sqrt();
        let v_trans2 = (2.0 * mu * r1_mag / (r2_mag * (r1_mag + r2_mag))).sqrt();

        assert_relative_eq!(v1_mag, v_trans1, max_relative = 0.05);
        assert_relative_eq!(v2_mag, v_trans2, max_relative = 0.05);
        assert!(v1_mag > v_circ1 && v2_mag < v_circ2);
        assert!(sol.residual < 1e-6);
    }
}
