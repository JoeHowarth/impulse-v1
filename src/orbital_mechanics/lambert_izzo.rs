//! Izzo-style Lambert solver entry point.
//!
//! This module is intended to host a standalone implementation of the
//! algorithm described in Dario Izzo, “Revisiting Lambert’s Problem,” 2015.
//! For now, to keep the codebase compiling while we stage the new method,
//! we forward to the existing universal-variable solver. This keeps call
//! sites and tests working while we iterate on a true Izzo implementation
//! without touching the current solver.
//!
//! Public signature mirrors `lambert::solve_lambert` so it can be swapped
//! in place once the dedicated algorithm is ready.

use bevy::math::DVec3;

use super::lambert::{solve_lambert, LambertResult, TransferDirection};

/// Solve Lambert's problem using the Izzo entry point.
///
/// Currently delegates to the universal-variable solver to preserve behavior
/// while we land the Izzo implementation in stages.
pub fn solve_lambert_izzo(
    r1: DVec3,
    r2: DVec3,
    tof: f64,
    mu: f64,
    direction: TransferDirection,
    allow_long_way: bool,
) -> Result<LambertResult, String> {
    let dir = if allow_long_way {
        direction
    } else {
        // force short-way if long-way is disallowed
        TransferDirection::ShortWay
    };
    solve_lambert(r1, r2, tof, mu, dir)
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use std::f64::consts::PI;

    // Reuse a simple circular-arc case (60 deg) that the baseline solver
    // already exercises. This ensures the wrapper is plumbing correctly
    // while we iterate toward a standalone Izzo implementation.
    #[test]
    fn izzo_wrapper_matches_universal_short_way() {
        let mu = 1.0;
        let r1 = DVec3::new(1.0, 0.0, 0.0);
        let theta = PI / 3.0;
        let r2 = DVec3::new(theta.cos(), theta.sin(), 0.0);
        let tof = theta; // circular motion with n=1 rad/s

        let res = solve_lambert_izzo(r1, r2, tof, mu, TransferDirection::ShortWay, true).unwrap();
        let res_uv = solve_lambert(r1, r2, tof, mu, TransferDirection::ShortWay).unwrap();

        assert_relative_eq!(res.v1.length(), res_uv.v1.length(), max_relative = 1e-12);
        assert_relative_eq!(res.v2.length(), res_uv.v2.length(), max_relative = 1e-12);
        assert_relative_eq!(res.residual, res_uv.residual, max_relative = 1e-12);
    }
}
