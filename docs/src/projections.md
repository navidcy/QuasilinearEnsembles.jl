# Projections

A projection defines the coherent flow. Every projection implements [`project!`](@ref), and [`complement!`](@ref) removes the coherent part in place.

## Zonal mean on a polar cap

```@example projections
using Oceananigans
using QuasilinearEnsembles

grid = LatitudeLongitudeGrid(size = (64, 16, 1),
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

## Yin-Yang grids

`EnsembleMean` works on any grid, including `YinYangGrid`. `ZonalMean` on a Yin-Yang grid needs a remap to a latitude–longitude grid, which is planned for M4. Until then it throws an `ArgumentError`.
