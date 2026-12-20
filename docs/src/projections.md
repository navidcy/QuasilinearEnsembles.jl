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

`EnsembleMean` works on any grid, including `YinYangGrid`. The spatial projections (`ZonalMean`, `ZonalCutoff`, `RotationalAverage`) need a remap to a latitude–longitude grid on Yin-Yang grids, which is planned for M4. Until then they throw an `ArgumentError`.
