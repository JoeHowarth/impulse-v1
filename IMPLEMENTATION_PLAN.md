# Implementation Plan (Orbit Mechanics System)

We will lean on Bevy’s math types (`bevy_math::DVec3`, `DQuat`, etc.) instead of rolling our own `Vec3`.

## Modules & Steps

- **astro_core**
  - Re-export Bevy double-precision math primitives.
  - Constants (`G`, `AU`, `DAY`) and helpers.
  - Kepler propagation: `state_at(orbit, t)` solving Kepler’s equation (elliptic only to start).
  - Elements from state: `orbit_from_state`.
  - Lambert solver: prograde, short-path, zero-rev universal-variable solver returning `(v1, v2)`.

- **solar_system**
  - Data structs with `serde` derives.
  - Load JSON bodies; build name/ID maps; detect parent cycles.
  - `state_of_body(sys, id, t)` recursively composes parent + local orbits to inertial state.

- **strategic_graph_def**
  - Types for `NodeKind`, per-kind params, `Node`, `RouteDef`.
  - Validation: unique IDs, referenced bodies/nodes exist, sane TOF bounds.

- **route_precompute (offline)**
  - Synodic period helper.
  - Departure sampling across `T_syn`; TOF grid around Hohmann estimate.
  - For each sample: propagate nodes, Lambert solve, compute `dV_depart/arrive/total`.
  - Mode extraction (Minimal/Normal/High) with configurable factors/weights.
  - Build LUT structs and serialize JSON/bin.

- **strategic_routes (runtime)**
  - Load LUTs; `RouteDB`.
  - Phase wrapping and linear interpolation of tables.
  - `query_route` -> `RouteSample` with window efficiency.

- **route_ui**
  - Unit conversions (days, km/s), mode summaries.
  - Next-good-window scan over LUT minima.

## Testing Plan

- **astro_core**
  - Vec math: rely on Bevy tests; add a couple smoke checks.
  - Orbit propagation: circular/eccentric cases match analytic positions (within tolerance).
  - Lambert: Earth–Mars toy case; zero transfer when `r2==r1` and period TOF.

- **solar_system**
  - Parse fixtures; reject unknown parents / cycles.
  - `state_of_body` two-level hierarchy equals direct propagation for known epoch.

- **strategic_graph_def**
  - Validation fails on missing refs and duplicates.

- **route_precompute**
  - Synodic period sanity vs known mean motions.
  - Sampling count/monotonicity.
  - Mode extraction on synthetic candidate set picks correct Minimal/High and sensible Normal.

- **strategic_routes**
  - Interpolation exact at knots; midpoint equals average; phase wrapping handles negatives/overflow.

- **route_ui**
  - Unit conversions; window efficiency formatting; next-good-window finds known minimum in tiny fixture LUT.

## Fixtures/Deps
- Small Sun–Earth–Mars circular system JSON fixture.
- Synthetic candidate arrays for mode extraction tests.
- Add `approx` or `float-cmp` for float assertions (dev-dependency).
