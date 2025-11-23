# Orbital Asset Data

- `assets/bodies.json` contains Sun, Earth, and Mars with J2000 osculating elements (SI units, angles in radians) and standard gravitational parameters.
- Values came from NASA/JPL fact sheets and common orbital element tables; they are “close enough” for prototyping.

## Extending
1. Find μ (GM) and mean radius for the body (NASA fact sheet or Horizons).  
2. Grab J2000 orbital elements (`a, e, i, Ω, ω, M0`) referenced to the Sun for planets, or to the parent body for moons.  
3. Convert angles to radians; convert semi-major axis to meters.  
4. Add a new entry to `assets/bodies.json`, setting `parent` to the central body and copying its `mu` into the orbit block.  
5. Keep `epoch` as 0.0 (seconds) if you’re treating J2000 as `t = 0`.  

For higher fidelity later, pull fresh elements from JPL Horizons as of a chosen epoch and update the file; keep the epoch timestamp consistent across bodies.
