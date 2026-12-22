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
| 0.07 | 6 (7 almost tied) | 0.18 | −7 |
| 0.04 | 6 | 0.07 | −6 |
| 0.01 (default) | 9 | 0.02 | 27 |

So m = 6 grows fastest, and drifts slowly, only for a deep layer roughly 10 to 25 times thicker than
the upper one. The default is a nearly passive deep layer, because MJ15's deep wind does not change.

## Results so far

CPU runs at 0.31° in latitude and 192 cells in longitude. None reached MJ15's 500 days.

With the default (short) time step:

| Jet | h₁/h₂ | jet relaxed over | length | outcome |
|---|---|---|---|---|
| 2 | 0.01 | 30 days | 54 days | a clean star-shaped meander, m = 8 then 7, at 5.6 m s⁻¹; the jet weakens to 38 m s⁻¹ |
| 3 | 0.01 | 30 days | 75 days | no meander yet; the jet stays near its initial speed. L_d = 1,300 km is the same at day 67 |
| 3 | 0.07 | 3 days | 61 days | m = 7 leads (0.19 per day, m = 6 at 0.18), then the jet breaks up |

- Jet 2 behaves much as in MJ15. Jet 3, their hexagon, has not been reproduced.
- At h₁/h₂ = 0.07 the growth rates match the table above, but baroclinic instability destroys the
  jet, and relaxing its zonal mean does not prevent that.
- In MJ15 the waves of jet 3 only appear after about 200 days, and the hexagon after about 320. With
  a nearly passive deep layer our linear growth is just as slow, so jet 3 needs the full 500 days.

With twice the time step, where grid-scale noise affects the outcome:

- Jet 1 (h₁/h₂ = 0.07) became a vortex street with m = 12 at about 31 m s⁻¹.
- Jet 3 (h₁/h₂ = 0.01) switched to a slow m = 6–7 meander around day 15–35. It looks like MJ15's
  hexagon, but the noise started it.

## Running

```sh
julia --project=experiments/saturn_two_layer -e 'using Pkg; Pkg.instantiate()'
SATURN_SERIES=3 SATURN_RELAX_DAYS=30 julia -t 4 --project=experiments/saturn_two_layer experiments/saturn_two_layer/saturn_two_layer.jl
julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/analyze.jl saturn_two_layer.jld2
julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/animate.jl saturn_two_layer.jld2
```

All the options are listed at the top of `saturn_two_layer.jl`. `analyze.jl` makes one
figure per run and `animate.jl` a movie of the upper layer's potential vorticity. `saturn_two_layer.pbs` does all
three on one V100 on Gadi. The GPU path has not been run yet.
