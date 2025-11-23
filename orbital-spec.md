# Strategic Route Precomputation System Spec

This document specifies the architecture and data flow for a **graph-based strategic movement system** built on top of **patched conics and Lambert transfers**, with routes precomputed offline from a **solar system definition file**.

The goal is to provide a **simple, clear strategic graph interface** in game, while maintaining **physically grounded transfer costs and times** under the hood.

> Current implementation scope (Nov 2025): 0-rev Lambert solver with short/long branches, shared central body per leg, cosine-biased TOF sampling around Hohmann, and per-sample metadata (residual, iterations, branch, fallback_used). Hohmann fallback is used when Lambert is expensive/invalid and is tagged in the LUT.

---

## High Level Overview

- The **game** sees:
  - A graph of **nodes** (orbits, hubs, bases).
  - **Routes** (edges) between nodes.
  - For each route and time:
    - Three **modes**: `Minimal`, `Normal`, `High`.
    - Each mode has a **time of flight (TOF)** and **total delta-v (dV)**.

- Offline:
  - A precomputation tool reads:
    - A **solar system definition file** (bodies, orbits).
    - A **strategic graph definition file** (nodes, routes).
  - It:
    - Samples **departure times** over a synodic period.
    - For each sample:
      - Uses **Lambert solving** to compute a cloud of candidate transfers.
      - Derives `Minimal` / `Normal` / `High` modes.
    - Writes results to a **route LUT file** (lookup tables).

- At runtime:
  - The game loads:
    - The **solar system definition**.
    - The **route LUTs**.
  - For any route and current time:
    - It interpolates LUTs to get:
      - Effective **dV**, **TOF**, etc.
    - Provides UI helpers to explain:
      - Current **window efficiency**.
      - Rough **next good window**.

---

## Design Goals

1. **Player facing simplicity**
   - Move fleets by selecting a destination node and choosing a mode (`Minimal`, `Normal`, `High`).
   - Show clear and simple information: time, dV, and window quality.
   - No explicit orbital mechanics required from the player.

2. **Physical plausibility**
   - Under the hood, use:
     - Two body (Keplerian) orbits for bodies and nodes.
     - Patched conics for inter body transfers.
     - Lambert solvers for point to point transfers.

3. **Performance and determinism**
   - All expensive orbital solving done offline.
   - Runtime uses only small LUT interpolations.
   - Strategic movement is deterministic given time and mode choice.

4. **Extensibility**
   - Easy to swap in different solar systems (modding).
   - Easy to change node and route definitions.
   - Allow adding more modes or more detailed transfer data later.

---

## Module Breakdown

### 1. `astro_core`

**Responsibility:** Generic astrodynamics and math utilities, independent of game logic.

**Key components:**

- Vector and matrix types:  
  Use backticks around code inside this document like ```Vec3``` rather than ```` triples.

  - ```Vec3``` with:  
    - ```x, y, z: f64```  
    - Operations: ```add```, ```sub```, ```mul_scalar```, ```dot```, ```cross```, ```norm```, ```normalize```.

- Constants:
  - ```G```, ```AU```, ```DAY```.
  - ```mu``` (GM) for bodies.

- Keplerian orbits:
  Represent orbits with:

  ```
  struct KeplerianOrbit {  
      a: f64,  
      e: f64,  
      i: f64,  
      omega: f64,  
      arg_peri: f64,  
      M0: f64,  
      epoch: f64,  
      mu: f64  
  }
  ```

- Core functions:
  - ```fn state_at(orbit, t) -> (r, v)```  
    Propagate orbit to time ```t```.

  - ```fn orbit_from_state(r, v, mu, epoch) -> KeplerianOrbit```  
    Construct orbital elements from state vectors.

- Lambert solver:
  - ```fn solve_lambert(r1, r2, tof, mu, direction) -> LambertResult```  
    Robust 0-rev universal-variable solver supporting short and long way; returns velocities plus residual/iteration metadata for branch choice and diagnostics.

---

### 2. `solar_system`

**Responsibility:** Define and query bodies and orbits from the **solar system definition file**.

Example body definition (escaped):

```
{  
  "name": "Earth",  
  "mu": 3.986e14,  
  "radius": 6.371e6,  
  "parent": "Sun",  
  "orbit": {  
      "a": 1.49e11,  
      "e": 0.0167,  
      "i": 0.0,  
      "omega": 0.0,  
      "arg_peri": 0.0,  
      "M0": 0.0,  
      "epoch": 0.0,  
      "mu": 1.327e20  
  }  
}
```

Internal types:

- ```struct Body { name, mu, radius, parent, orbit }```  
- ```struct SolarSystem { bodies, root_body }```
- ```fn state_of_body(sys, id, t) -> (r, v)``` inertial.
- ```fn state_of_node(sys, node, t) -> (r, v)``` for circular parking orbits and hubs (falls back to central body state for unsupported kinds).

Function:

- Recursively propagate through parent orbits (two-body per level).  
- Result is inertial position/velocity for transfers.

---

### 3. `strategic_graph_def`

Defines **strategic nodes** and **route definitions**.

Nodes:

- ```enum NodeKind { CircularOrbit, LagrangePoint, FixedBodyFrame, DeepSpaceHub }```

- ```
struct Node {  
      id: NodeId,  
      name: String,  
      central_body: BodyId,  
      kind: NodeKind,  
      params: NodeParams  
  }
  ```

Example circular orbit params:

- ```struct CircularOrbitParams { altitude: f64, inclination: f64 }```

Routes:

- ```
struct RouteDef {  
      id: RouteId,  
      from: NodeId,  
      to: NodeId,  
      central_body: BodyId,  
      max_tof: f64,  
      lambert_branches: LambertBranchConfig  
  }
  ```

This defines **what to compute**, not the transfers themselves.

---

### 4. `route_precompute` (offline tool)

This is the **Lambert-scan engine** (current scope: 0-rev, shared central body per leg; long/short branches tried).

Main pipeline (per route):

#### 4.1 Compute synodic period

Approximate:

- ```T_syn ≈ 2π / |nA - nB|```  
  where ```n``` are mean motions of nodes around their central body.

OR choose a fixed period (e.g. 2 years) for modding convenience.

#### 4.2 Sample departure times

Pick ```N``` samples (64–256):

- ```phase_offset = i / N * T_syn```  
- ```t_depart = t0 + phase_offset```

#### 4.3 For each departure, scan TOF space

1. Compute node A state at ```t_depart``` → ```(rA, vA)```  
2. Define TOF grid:  
   - around the Hohmann estimate (cosine-biased density near center)  
   - e.g. ```tof ∈ [0.7*T_h, 1.5*T_h]```

3. For each ```tof```:
   - Compute B state at ```t_arrive = t_depart + tof```  
     → ```(rB, vB)```
   - Lambert: try short/long branches: ```LambertResult { v1, v2, residual, iterations, branch } = solve_lambert(rA, rB, tof, mu_central, branch)```
   - ```dV_depart = |v1 - vA|```  
   - ```dV_arrive = |vB - v2|```  
   - ```dV_total = dV_depart + dV_arrive```  
   - If Lambert fails or is > high_dv_factor * Hohmann, fall back to Hohmann (flag `fallback_used = true`)
   - Store candidate + metadata

#### 4.4 Extract modes (Minimal, Normal, High)

Given sorted candidates:

- **Minimal:** lowest ```dV_total```
- **High:** lowest TOF with ```dV_total <= high_factor * dV_minimal```
- **Normal:** minimize weighted score:  
  ```score = α*(tof/tof_min) + β*(dV_total/dV_min)```  
  or pick a point around 60–70% between minimal and high TOF.

Store per mode:

- ```departure_offset```  
- ```tof```  
- ```dV_total```  
- ```dV_depart```  
- ```dV_arrive```

#### 4.5 Build LUTs

For each route:

- 
    ```
    struct ModeTable {  
        departure_offsets: Vec<f64>,  
        tof: Vec<f64>,  
        dV_total: Vec<f64>,  
        dV_depart: Vec<f64>,  
        dV_arrive: Vec<f64>,  
        residual: Vec<f64>,  
        iterations: Vec<usize>,  
        branch: Vec<LambertBranch>,  
        fallback_used: Vec<bool>  
    }
    ```

- 
    ```
    struct RouteTable {  
      route_id: RouteId,  
      central_body: BodyId,  
      synodic_period: f64,  
      minimal: ModeTable,  
      normal: ModeTable,  
      high: ModeTable  
  }
  ```

Write out all ```RouteTable``` entries to:

- ```routes_<system>.bin``` or  
- ```routes_<system>.json```

---

### 5. `strategic_routes` (runtime loader + interpolation)

**Responsibility:**  
Load LUTs and provide simple time-based queries.

Core types:

- ```struct RouteDB { routes: HashMap<RouteId, RouteTable>, t0: f64 }```

- ```enum RouteMode { Minimal, Normal, High }```

- ```struct RouteSample { tof, dV_total, dV_depart, dV_arrive, window_efficiency, residual, iterations, branch, fallback_used }```

**Query function:**

```fn query_route(db, route_id, mode, t_now) -> RouteSample```

Steps:

1. Compute phase:  
   ```phase = ((t_now - t0) mod T_syn + T_syn) mod T_syn```

2. Find bracketing indices in ```departure_offsets```  

3. Compute ```u``` = fractional position between them  

4. Interpolate:
   - ```tof = lerp(...)```  
   - ```dV_total = lerp(...)```  
   - etc.

5. Compute ```window_efficiency = dV_best / dV_total```

Return ```RouteSample```.

---

### 6. `route_ui` (runtime UI helpers)

Provides summarized, player friendly data:

```
struct ModeSummary {  
    mode: RouteMode,  
    tof_days: f64,  
    dV_km_s: f64,  
    window_efficiency: f64  
}
```

```
struct RouteSummary {  
    from: NodeId,  
    to: NodeId,  
    current_time: f64,  
    modes: Vec<ModeSummary>,  
    next_good_window_in_days: Option<f64>  
}
```

```fn summarize_route(db, route_id, t_now) -> RouteSummary```

- Converts values to human units  
- Computes “next good window” by scanning LUT for upcoming minima  
- Gives the classic “Minimal / Normal / High” table with efficiency badges.

---

## Runtime Workflow

### Strategic Layer

1. Player selects fleet.
2. Chooses destination node.
3. UI uses `summarize_route` to present:
   - Time of flight (days)
   - Delta-v (km/s)
   - Window efficiency (%)
4. Player picks a mode.
5. Game:
   - Calls `query_route`
   - Deducts delta-v from fleet’s budget
   - Schedules movement along the route

### Tactical Layer

- When entering a battle bubble:
  - Convert fleet’s position on its conic to a 3D state vector.
  - Feed into local Newtonian sim.
- When exiting:
  - New state vector → new orbit or free drift on campaign map.

---

## Extensibility

- Add more modes (Stealth, UltraFast).
- Support low-thrust vs impulsive LUTs.
- Route-specific constraints (danger zones, interception modifiers).
- Multiple solar systems or modded systems via new definition files.

---

## Summary

This spec provides a complete architecture for:

- Precomputing realistic transfer routes using Lambert solvers.
- Storing them as efficient LUTs.
- Exposing them at runtime as a simple strategic graph:
  - Nodes
  - Edges
  - Minimal / Normal / High modes
  - Time & delta-v costs
  - Window efficiency

All expensive orbital math stays offline.  
Runtime stays fast, deterministic, and easy for players to understand.
