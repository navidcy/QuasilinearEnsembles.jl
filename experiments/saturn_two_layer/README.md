# Saturn's hexagon in a two-layer model

One layer gives polygons that do not stay at wavenumber 6. Morales-Juberías et al. (2015, ApJL 806,
L18, [doi:10.1088/2041-8205/806/1/L18](https://doi.org/10.1088/2041-8205/806/1/L18); MJ15) found a
steady, almost stationary wavenumber-6 meander with 20 layers, but only when the jet weakens with
depth. This experiment asks whether two layers are enough. It uses plain Oceananigans, with no
mean/eddy split.

## Model

- **Equations.** `HydrostaticFreeSurfaceModel` with two z-levels and a buoyancy tracer.
- **Winds.** The three jets of MJ15, all Gaussian and centred on 78.3°N planetographic. The
  lower layer is relaxed to its wind within a day, because the deep wind in MJ15's Fig. 3 is the
  same at day 0 and day 500.

  | `SATURN_SERIES` | U₀ (m s⁻¹) | b (10⁻¹¹ m⁻¹ s⁻¹) | lower layer | MJ15's result |
  |---|---|---|---|---|
  | 1 | 100 | 20 | same as the upper layer | vortex street, about 25 m s⁻¹ |
  | 2 | 100 | 20 | at rest | star-shaped m = 6 meander, 3.1 m s⁻¹ |
  | 3 | 125 | 10 | westward, −46 to −5 m s⁻¹ (read off their Fig. 3) | hexagon, −0.3 m s⁻¹ |

- **Grid.** By default MJ15's channel, 67.3°–87.3°N, at 0.31° in latitude.
  `SATURN_GRID=yinyang` covers the whole sphere, pole included.
- **Planet.** Latitudes are planetographic, on a sphere with the polar radius of curvature of
  the spheroid (66,813 km). That gives the right f and, to 0.5%, the right circumference at the jet.
- **Deformation radius.** 1,100 km for the upper layer, the value MJ15 quote.
- **Maintaining the jet.** `SATURN_RELAX_DAYS` relaxes the upper layer's zonal mean, which restores
  the jet without damping the waves. MJ15 use a "Rayleigh forcing term" for the jet's losses but
  give neither its form nor its time scale. It is off by default.

## Two z-levels are not two density layers

- **The layers cannot vanish.** In a layer model the interface tilts with the shear. With this
  L_d and these winds it would tilt by about as much as the upper layer is thick. Between fixed
  levels, only the static stability varies (0.6 to 1.75 of its value at the jet for series 3).
- **Buoyancy has to be split between the levels as h₂ : h₁.** That is the ratio in which vertical
  motion changes them. An equal split is also balanced, but with unequal levels it makes short
  waves grow far too fast.
- **Vertical advection is centred.** Upwinding between two levels would mix the stratification away.

## The thickness ratio matters

MJ15 have no such parameter. Here h₁/h₂ (`SATURN_THICKNESS_RATIO`) sets how strongly the deep layer
responds. Two-layer quasi-geostrophic growth rates for series 3, with the deep layer
relaxed over a day:

| h₁/h₂ | fastest m | growth (per day) | drift (m s⁻¹) |
|---|---|---|---|
| 1 | 11 | 1.9 | 24 |
| 0.1 | 7 (6 almost tied) | 0.29 | −3 |
| 0.07 (default) | 6 (7 almost tied) | 0.18 | −7 |
| 0.04 | 6 | 0.07 | −6 |
| 0.01 | 9 | 0.02 | 27 |

So m = 6 is the fastest-growing mode, and drifts slowly, only for a deep layer roughly 15 to 25
times thicker than the upper one. **The ratio was chosen with this table in view, so m = 6 here is
tuned, not predicted.**

## Running

```sh
julia --project=experiments/saturn_two_layer -e 'using Pkg; Pkg.instantiate()'
SATURN_SERIES=3 SATURN_RELAX_DAYS=30 julia -t 4 --project=experiments/saturn_two_layer experiments/saturn_two_layer/saturn_two_layer.jl
julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/analyze.jl saturn_two_layer.jld2
```

All the options are listed at the top of `saturn_two_layer.jl`. `saturn_two_layer.pbs` does the
same on one V100 on Gadi. The GPU path has not been run yet.
