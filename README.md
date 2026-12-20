# QuasilinearEnsembles.jl

Ensemble quasilinear (QL) and generalised quasilinear (GQL) simulations, a form of statistical state dynamics (SSD), built on [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl).

The flow is split by a projection `P` into a coherent part and eddies. The eddies are an ensemble of `N` members, each linearised about the coherent flow. Their ensemble-averaged flux drives the coherent flow. Available projections:

| Projection | Coherent flow | Status |
|---|---|---|
| `EnsembleMean()` | ensemble mean, no spatial filter | M0 |
| `ZonalMean()` | zonal mean | M0 |
| `ZonalCutoff(K)` | zonal wavenumbers \|m\| ≤ K | planned (M3) |
| `RotationalAverage(n)` | wavenumbers m ∈ nℤ (n-gons) | planned (M3) |

Target grids are `LatitudeLongitudeGrid`, including polar caps, and `YinYangGrid`, on CPU and GPU.

## Milestones

- **M0:** scaffold, projections, CI.
- **M1:** linearised momentum advection.
- **M2:** lockstep ensemble model with eddy feedback and stochastic forcing.
- **M3:** cutoff and rotational projections; benchmark against spectral S3T.
- **M4:** Yin-Yang.
- **M5:** Saturn hexagon and decagon runs on GPUs.
