# QuasilinearEnsembles.jl

Ensemble quasilinear (QL) and generalised quasilinear (GQL) simulations, a form of statistical state dynamics (SSD), built on [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl).

A projection ``P`` splits the flow into a *coherent* part ``P\boldsymbol{u}`` and *eddies* ``(I-P)\boldsymbol{u}``:

- The eddies are an ensemble of ``N`` members. Each member evolves under the dynamics linearised about the coherent flow, with its own stochastic forcing.
- The coherent flow evolves under its own self-interaction plus the ensemble-averaged eddy flux, projected with ``P``.

As ``N \to \infty`` this approaches the second-order cumulant closure (S3T/CE2). With ``N = 1`` it is the usual QL approximation.

## Status

| Milestone | Content | Status |
|---|---|---|
| M0 | scaffold, `ZonalMean` and `EnsembleMean` projections, CI | done |
| M1 | linearised momentum advection | done |
| M2 | stochastic forcing (done); lockstep ensemble model and eddy feedback | in progress |
| M3 | `ZonalCutoff(K)` and `RotationalAverage(n)`; spectral S3T benchmark | planned |
| M4 | Yin-Yang support for all projections | planned |
| M5 | Saturn's hexagon and decagon on GPUs | planned |
