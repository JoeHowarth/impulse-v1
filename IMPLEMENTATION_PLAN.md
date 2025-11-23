# Implementation Plan (Orbit Mechanics System)

We will lean on Bevy’s math types (`bevy_math::DVec3`, `DQuat`, etc.) instead of rolling our own `Vec3`.

## Modules & Steps

- **astro_core**
  - Re-export Bevy double-precision math primitives.
  - Constants (`G`, `AU`, `DAY`) and helpers.
  - Kepler propagation: `state_at(orbit, t)` solving Kepler’s equation (elliptic only to start).
  - Elements from state: `orbit_from_state`.
  - Lambert solver: 0-rev universal-variable with short/long branches, returning velocities plus residual/iteration metadata.

- **solar_system**
  - Data structs with `serde` derives.
  - Load JSON bodies; build name/ID maps; detect parent cycles (TODO).
  - `state_of_body(sys, id, t)` recursively composes parent + local orbits to inertial state.
  - `state_of_node` for circular parking orbits; hubs fall back to central body state.

- **strategic_graph_def**
  - Types for `NodeKind`, per-kind params, `Node`, `RouteDef`.
  - Validation: unique IDs, central body exists, positive altitude for circular orbits; expand to other kinds.

- **route_precompute (offline)**
  - Synodic period helper.
  - Departure sampling across `T_syn`; cosine-biased TOF grid (configurable bounds around Hohmann).
  - For each sample: propagate nodes, try short/long Lambert; fall back to Hohmann if needed; compute `dV_depart/arrive/total`.
  - Mode extraction (Minimal/Normal/High) with configurable factors/weights; store metadata (`residual`, `iterations`, `branch`, `fallback_used`).
  - Build LUT structs (JSON/bin later).

- **strategic_routes (runtime)**
  - Load LUTs; `RouteDB`.
  - Phase wrapping and linear interpolation of tables.
  - `query_route` -> `RouteSample` with window efficiency and solver metadata passthrough.

- **route_ui**
  - Unit conversions (days, km/s), mode summaries.
  - Next-good-window scan over LUT minima.

## Testing Plan

- **astro_core**
  - Vec math: rely on Bevy tests; add a couple smoke checks.
  - Orbit propagation: circular/eccentric cases match analytic positions (within tolerance).
  - Lambert: Earth–Mars toy case; circular arc benchmarks; near-π; Curtis example.

- **solar_system**
  - Parse fixtures; reject unknown parents / cycles.
  - `state_of_body` two-level hierarchy equals direct propagation for known epoch.

- **strategic_graph_def**
  - Validation fails on missing refs, duplicates, bad altitude.

- **route_precompute**
  - Synodic period sanity vs known mean motions.
  - Sampling count/monotonicity.
  - Mode extraction on synthetic candidate set picks correct Minimal/High and sensible Normal; TOF grid bounds respected; fallback flags preserved.

- **strategic_routes**
  - Interpolation exact at knots; midpoint equals average; phase wrapping handles negatives/overflow; metadata (branch, residual, iterations, fallback) propagates sensibly.

- **route_ui**
  - Unit conversions; window efficiency formatting; next-good-window finds known minimum in tiny fixture LUT.

## Fixtures/Deps
  - Small Sun–Earth–Mars J2000-ish fixture (current).
- Synthetic candidate arrays for mode extraction tests.
- Add `approx` or `float-cmp` for float assertions (dev-dependency).

## Near-term Next Steps
- Add node kinds beyond circular (deep-space hubs, fixed-body frames) and extend `state_of_node`.
- Introduce leg structures for multi-leg routes and a chaining helper that accumulates TOF/dV across legs with metadata guardrails.
- Broaden validation to ensure contiguous legs and shared central bodies where required.
