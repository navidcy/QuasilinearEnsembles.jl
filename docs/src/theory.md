# Theory

## Projected quasilinear dynamics

The splitting works for any evolution equation with a quadratic nonlinearity,

```math
\partial_t u = \mathcal{L} u + N(u, u) + F ,
```

where ``u`` is the state (for example velocity and free-surface height), ``\mathcal{L}`` is linear (Coriolis, pressure gradient, dissipation), ``N`` is bilinear (advection) and ``F`` is forcing. Let ``P`` be a linear projection, ``P^2 = P``, that commutes with ``\mathcal{L}``. That holds when ``\mathcal{L}`` shares the symmetry that defines ``P``; on the sphere, for instance, the zonal mean commutes with every operator whose coefficients do not depend on longitude. Write ``u = U + u'``, with ``U = Pu`` and ``u' = (I-P)u``. Then

```math
N(u, u) = N(U, U) + \underbrace{N(U, u') + N(u', U)}_{\text{mean–eddy}} + \underbrace{N(u', u')}_{\text{eddy–eddy}} .
```

The generalised quasilinear system [SrinivasanYoung2012, Constantinou2014, Constantinou2016, Marston2016](@cite) keeps, in each equation, only the interactions that are linear in the eddies or that feed back on the coherent flow:

```math
\partial_t U = \mathcal{L} U + P\left[N(U, U) + \langle N(u', u')\rangle\right] + PF ,
```

```math
\partial_t u'_n = \mathcal{L} u'_n + (I-P)\left[N(U, u'_n) + N(u'_n, U)\right] + (I-P)F + \sqrt{\varepsilon}\,(I-P)\,\xi_n .
```

Here ``\langle\cdot\rangle`` averages over the ``N`` ensemble members ``u'_n``, each with independent white-in-time forcing ``\xi_n``. The eddy equation is linear in ``u'_n`` about the coherent flow ``U``. The eddy–eddy term ``(I-P)N(u', u')`` is dropped, and ``N(u', u')`` acts only through its projection, the eddy flux that drives ``U``. When ``P`` is the zonal mean, ``P[N(U, u')+N(u', U)]`` vanishes identically; for other projections it is dropped, as in projected S3T [Constantinou2016](@cite) and GQL [Marston2016](@cite).

If ``N`` conserves energy, so that ``\langle w, N(w, w)\rangle = 0`` for every state ``w``, and ``P`` is orthogonal (self-adjoint) in the energy inner product, the exchange terms cancel:

```math
\big\langle U,\, P\langle N(u', u')\rangle \big\rangle + \Big\langle \big\langle u',\, (I-P)\left[N(U, u') + N(u', U)\right] \big\rangle \Big\rangle = 0 .
```

The quasilinear system then conserves energy in the inviscid, unforced limit, like the full one. The tests check this identity to round-off (see [Ensemble QL model](ensemble_model.md)).

### Example: two-dimensional flow on the sphere

For barotropic flow, ``u`` is the vorticity ``q``, with streamfunction ``\psi``, and ``N(\psi, q) = -J(\psi, q)`` with ``J(A, B) = a^{-2}(\partial_\lambda A\,\partial_\mu B - \partial_\mu A\,\partial_\lambda B)`` and ``\mu = \sin\varphi``. The system becomes

```math
\partial_t Q = P\left[-J(\Psi, Q) - \langle J(\psi', q')\rangle\right] + \mathcal{D}Q ,
```

```math
\partial_t q' = (I-P)\left[-J(\Psi, q') - J(\psi', Q)\right] - r\,q' + \mathcal{D}q' + \sqrt{\varepsilon}\,(I-P)\,\xi ,
```

which conserves both energy and enstrophy in the inviscid, unforced limit.

### In the package

The package applies the splitting to the momentum and free-surface equations of Oceananigans' `HydrostaticFreeSurfaceModel`: ``u`` is ``(u, v, \eta)`` and ``N`` is its momentum advection. Each ensemble member is a copy of the model with linearized advection ``N(U, u') + N(u', U)``.

## Choices of projection

| ``P`` | Coherent flow | Limit |
|---|---|---|
| zonal mean | ``m = 0`` | S3T [FarrellIoannou2003, Constantinou2014](@cite) / CE2 [SrinivasanYoung2012](@cite) for zonal jets |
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
