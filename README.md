# QuasilinearEnsembles.jl

[![CI](https://github.com/navidcy/QuasilinearEnsembles.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/navidcy/QuasilinearEnsembles.jl/actions/workflows/CI.yml)
[![Documentation](https://github.com/navidcy/QuasilinearEnsembles.jl/actions/workflows/Documentation.yml/badge.svg?branch=main)](https://github.com/navidcy/QuasilinearEnsembles.jl/actions/workflows/Documentation.yml)
[![docs: dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://navidcy.github.io/QuasilinearEnsembles.jl/dev/)
[![Julia 1.10+](https://img.shields.io/badge/julia-1.10%2B-9558B2.svg)](https://julialang.org)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

Ensemble quasilinear (QL) and generalised quasilinear (GQL) simulations, a form of statistical state dynamics (SSD), built on [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl).

The flow is split by a projection `P` into a coherent part and eddies. The eddies are an ensemble of `N` members, each linearised about the coherent flow. Their ensemble-averaged flux drives the coherent flow. Available projections:

| Projection | Coherent flow | Status |
|---|---|---|
| `EnsembleMean()` | ensemble mean, no spatial filter | M0 |
| `ZonalMean()` | zonal mean | M0 |
| `ZonalCutoff(K)` | zonal wavenumbers \|m\| ≤ K (GQL) | M3 |
| `RotationalAverage(n)` | wavenumbers m ∈ nℤ (n-gons) | M3 |

Target grids are `LatitudeLongitudeGrid`, including polar caps, and `YinYangGrid`, on CPU and GPU. On `YinYangGrid` the spatial projections work through a latitude–longitude remap, so they are exact only up to (second-order) interpolation error.

## Installation

The package is not registered yet:

```julia
using Pkg
Pkg.add(url="https://github.com/navidcy/QuasilinearEnsembles.jl")
```

## Quick example

```julia
using Oceananigans, QuasilinearEnsembles

grid = LatitudeLongitudeGrid(size=(64, 32, 1), longitude=(0, 360), latitude=(-80, 80),
                             z=(-1, 0), topology=(Periodic, Bounded, Bounded))

f, Pf = CenterField(grid), CenterField(grid)
set!(f, (λ, φ, z) -> cosd(5φ) + sind(6λ) * sind(2φ))

project!(Pf, ZonalMean(), f)       # coherent part: the zonal mean
complement!(f, ZonalMean(), Pf)    # eddies: f ← (I - P) f
```

The flow splits exactly into its coherent part and its eddies, `f = P f + (I − P) f`:

![f = Pf + (I − P)f on the sphere](docs/src/assets/projection.png)

The figure is made by [`docs/readme_figure.jl`](docs/readme_figure.jl) with [Makie](https://docs.makie.org).

## Documentation

The [documentation](https://navidcy.github.io/QuasilinearEnsembles.jl/dev/) covers the theory (projected QL/GQL on the sphere and the S3T closure), the projections and the API. To build it locally:

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

## Milestones

- **M0:** scaffold, projections, CI.
- **M1:** linearised momentum advection.
- **M2:** lockstep ensemble model with eddy feedback and stochastic forcing.
- **M3:** cutoff and rotational projections; benchmark against spectral S3T.
- **M4:** Yin-Yang.
- **M5:** Saturn hexagon and decagon runs on GPUs.
