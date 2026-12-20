# Theory

## Projected quasilinear dynamics

Let ``P`` be a linear, idempotent projection (``P^2 = P``). Write ``q = Q + q'``, with ``Q = Pq`` and ``q' = (I-P)q``. For two-dimensional flow on the sphere, with Jacobian ``J(A, B) = a^{-2}(\partial_\lambda A\,\partial_\mu B - \partial_\mu A\,\partial_\lambda B)`` and ``\mu = \sin\varphi``, the generalised quasilinear system is

```math
\partial_t Q = P\left[-J(\Psi, Q) - \langle J(\psi', q')\rangle\right] + \mathcal{D}Q ,
```

```math
\partial_t q' = (I-P)\left[-J(\Psi, q') - J(\psi', Q)\right] - r\,q' + \mathcal{D}q' + \sqrt{\varepsilon}\,(I-P)\,\xi .
```

The eddy–eddy interactions are kept only where they project onto the coherent flow. Here ``\langle\cdot\rangle`` is the average over ``N`` ensemble members, each with independent white-in-time forcing ``\xi``. The system conserves energy and enstrophy in the inviscid, unforced limit. The mean–eddy exchange terms cancel exactly, which the test suite will check.

In the package the same splitting is applied to the momentum equations of Oceananigans' `HydrostaticFreeSurfaceModel`, rather than to vorticity.

## Choices of projection

| ``P`` | Coherent flow | Limit |
|---|---|---|
| zonal mean | ``m = 0`` | S3T [FarrellIoannou2003](@cite) / CE2 [SrinivasanYoung2012](@cite) for zonal jets |
| zonal cutoff ``\lvert m\rvert \le K`` | low zonal wavenumbers | projected S3T [Constantinou2016](@cite); GQL [Marston2016](@cite) |
| rotational average over ``n`` copies | ``m \in n\mathbb{Z}`` | ``n``-gon coherent structures |
| identity, with an ensemble mean | any coherent structure | ensemble-mean SSD |

The rotational average ``(P_n f)(\lambda, \mu) = n^{-1}\sum_{k=0}^{n-1} f(\lambda + 2\pi k/n, \mu)`` keeps the wavenumbers ``m \in n\mathbb{Z}``. That set is closed under addition, so the coherent self-interaction needs no truncation. With this projection, the eddy covariance decouples into ``n - 1`` residue classes ``m \bmod n``.

## The second-order closure (benchmark)

For a zonal-mean ``P`` the ``N \to \infty`` limit is the S3T system:

```math
\partial_t \bar{Q} = -a^{-2}\,\partial_\mu \mathcal{F}(C), \qquad
\partial_t C_m = A_m(\bar{Q})\,C_m + C_m A_m^{\dagger}(\bar{Q}) + \varepsilon Q_m ,
```

where ``C_m`` is the eddy covariance at zonal wavenumber ``m``. A small spectral solver of this system will serve as the benchmark for the ensemble runs.
