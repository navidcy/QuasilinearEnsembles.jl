# Projections

A projection defines the coherent flow. Every projection implements [`project!`](@ref), and [`complement!`](@ref) removes the coherent part in place.

## Zonal mean on a polar cap

```@example projections
using Oceananigans
using QuasilinearEnsembles

grid = LatitudeLongitudeGrid(size = (72, 16, 1),
                             longitude = (0, 360),
                             latitude = (60, 85),
                             z = (-1, 0),
                             topology = (Periodic, Bounded, Bounded))

f  = CenterField(grid)
Pf = CenterField(grid)

set!(f, (λ, φ, z) -> cosd(φ) + sind(6λ) * sind(2φ))  # a zonal profile plus a wave-6

project!(Pf, ZonalMean(), f)

φ = φnodes(grid, Center())
maximum(abs, interior(Pf, 1, :, 1) .- cosd.(φ))  # the zonal mean recovers cos φ
```

The eddy part is what remains:

```@example projections
complement!(f, ZonalMean(), Pf)
project!(Pf, ZonalMean(), f)
maximum(abs, interior(Pf))  # no zonal mean left
```

## Non-zonal coherent flows

[`ZonalCutoff`](@ref)`(K)` keeps the zonal wavenumbers ``|m| \le K``. This is the projected split introduced by [Constantinou2016](@citet) and called generalised quasilinear (GQL) by [Marston2016](@citet): the coherent flow keeps its own nonlinear interactions, and the high-``m`` eddies interact only with it. `ZonalCutoff(0)` is `ZonalMean()`.

[`RotationalAverage`](@ref)`(n)` averages over rotations by ``2\pi/n`` about the polar axis,

```math
P f(\lambda, \varphi) = \frac{1}{n}\sum_{q=0}^{n-1} f\Big(\lambda + \frac{2\pi q}{n}, \varphi\Big),
```

which keeps the wavenumbers ``m \in n\mathbb{Z}``. With ``n = 6`` the coherent flow can carry a hexagon, while the eddies hold every other wavenumber (see [Theory](theory.md)).

Both act along each latitude row, need uniform longitude spacing, and are self-adjoint in the area-weighted inner product, so they are orthogonal projections. `RotationalAverage(n)` needs ``N_\lambda`` divisible by ``n``; `ZonalCutoff(K)` needs ``K < N_\lambda/2``.

```@example projections
set!(f, (λ, φ, z) -> cosd(φ) + sind(2λ) * sind(2φ) + sind(6λ) * cosd(φ) + 0.5 * cosd(7λ))

g = CenterField(grid)

project!(g, ZonalCutoff(2), f)
set!(Pf, (λ, φ, z) -> cosd(φ) + sind(2λ) * sind(2φ))
cutoff_error = maximum(abs, interior(g) .- interior(Pf))

project!(g, RotationalAverage(6), f)
set!(Pf, (λ, φ, z) -> cosd(φ) + sind(6λ) * cosd(φ))
rotational_error = maximum(abs, interior(g) .- interior(Pf))

(; cutoff_error, rotational_error)
```

## Yin-Yang grids

`EnsembleMean` works on any grid. On a `YinYangGrid` the spatial projections (`ZonalMean`, `ZonalCutoff`, `RotationalAverage`) go through a global latitude–longitude grid:

1. the field is remapped from the two panels onto the latitude–longitude grid with Oceananigans' Yin-Yang remapping (each node is interpolated from the panel that owns it);
2. the projection acts on the rows of that grid, exactly as above;
3. the result is interpolated bilinearly back onto the nodes of each panel.

Horizontal velocities are projected as vectors with [`project_vector!`](@ref): their eastward and northward components are projected, and the result is rotated back into each panel's basis. (The panel components of a vector are not scalars: in the Yang panel a zonal flow has both components.)

On Yin-Yang grids the projections are therefore exact only up to interpolation error, which is second order in the grid spacing. For smooth fields at ``N_\varphi = 16`` and ``32`` cells per panel in latitude the tests measure:

| Projection | error at 16 | error at 32 | ``\|P(Pf) - Pf\|`` at 16 | at 32 |
|---|---|---|---|---|
| `ZonalMean()` | 2.4e-3 | 6.0e-4 | 1.5e-3 | 3.8e-4 |
| `ZonalCutoff(3)` | 1.2e-2 | 3.4e-3 | 6.5e-3 | 1.9e-3 |
| `RotationalAverage(6)` | 4.2e-2 | 1.2e-2 | 3.1e-2 | 7.3e-3 |

for a field of order one. The test fields carry ``\cos^m\varphi`` with each zonal wavenumber ``m``, as smooth fields on the sphere do; fields that are not smooth at the poles converge more slowly there.
