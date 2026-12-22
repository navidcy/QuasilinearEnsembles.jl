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

## Results: one jet in a channel

**The runs so far cannot be trusted, and have to be repeated.** They used an upper layer of h₁ = 200 km.
The value of h₁ should not matter, but the split-explicit free surface then amplifies short internal
waves. In a narrow (45°) copy of the channel, with the resolution and time step of the long runs, jet 3
develops grid-scale noise of 13 to 28 m s⁻¹ by about day 14, for each of the three L_d below. With h₁ = 2,000 km,
now the setting, it stays quiet (0.5 m s⁻¹ over 24 days at L_d = 1,300 km).

For the record, the five 500-day runs with h₁ = 200 km (0.31° in latitude, 256 cells in longitude,
h₁/h₂ = 0.01, the jet's zonal mean relaxed over 30 days) did this:

| Jet | L_d (km) | outcome, affected by noise |
|---|---|---|
| 1 | 1,100 | a steady vortex street, m = 13; the same with half the time step |
| 2 | 1,100 | m = 6 from day 80 to 200, ends at m = 3 |
| 3 | 1,100 | m = 6 from day 155 to 210, ends at m = 4 |
| 3 | 1,300 | the waves die out after day 330 and the jet does not recover |
| 3 | 1,500 | ends at m = 3 |

## The whole planet: hexagon and decagon together

`SATURN_WINDS=cassini` runs the same two layers on the whole sphere (Yin-Yang grid, 0.25°), with
Saturn's observed winds and both polar vortices above, and a deep wind that is
`SATURN_DEEP_FRACTION` times those winds below, poleward of 50°. Equatorward of 45° the deep wind
equals the wind above: gravity measurements suggest that Saturn's low-latitude jets are deep, and
with a deep layer at rest below them the model blows up within two days at the seam between the
panels. The planet, the winds and the relaxation of the full velocity are those of the one-layer experiment.

The Yin-Yang grid itself seeds m = 4: at 0.5° its errors give v of about 0.1 m s⁻¹, mostly m = 4, in the
first days. The random initial perturbation (`SATURN_NOISE`) has to be well above that, or the grid picks the wave.

**Why a deep wind helps.** With one layer, the shape of that layer has to balance the winds, so it must
be deep (L_d of about 2,600 km at the hexagon) or it vanishes at the poles. If the deep wind equals the
cloud-level wind, there is no shear to balance, and L_d is free.

Linear growth rates of the upper layer over a held deep wind (shallow-water equations on the
sphere, observed winds, waves on each jet, winds relaxed over 30 days):

| deep wind | L_d at 75.5°N (km) | hexagon jet: fastest m (per day) | decagon jet: fastest m (per day) |
|---|---|---|---|
| same as above | 1,300 | 6–7 (0.15) | almost stable (0.01) |
| same as above | 1,450 | 6–7 (0.20) | 8–9 (0.10) |
| **same as above** | **1,600** | **6–7 (0.25)** | **9–11 (0.17)** |
| same as above | 2,000 | 7 (0.35) | 11–12 (0.33) |
| none | 2,640 | 9–10 (0.37) | 15 or more (0.32) |

So at L_d = 1,600 km, the default here, waves close to the hexagon and the decagon grow fastest at the
same time. Linear theory does not say which waves survive at large amplitude. The runs have to show that.

With no deep wind poleward of 50° and the same L_d, the static stability is 0.32 of its value at the
hexagon near the poles and 1.5 of it at low latitudes. That is still stable, so the two cases can be
compared at the same L_d. At 1,300 km it would vanish at the poles.

Tested so far on CPU at 0.5°, with the upper wind relaxed over 30 days and a perturbation of 0.001:

- **Deep wind equal to the cloud-level wind:** 3 days; the jets keep their speed and the eddies decay.
- **No deep wind poleward of 50°:** 3.5 days; the jets stay balanced, but waves start to grow on both polar
  vortices from day 3 (rms v of 0.4 to 0.6 m s⁻¹, m = 4). They are long waves, not grid-scale noise.

## Running

```sh
julia --project=experiments/saturn_two_layer -e 'using Pkg; Pkg.instantiate()'
SATURN_SERIES=3 SATURN_RELAX_DAYS=30 julia -t 4 --project=experiments/saturn_two_layer experiments/saturn_two_layer/saturn_two_layer.jl
julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/analyze.jl saturn_two_layer.jld2
julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/animate.jl saturn_two_layer.jld2
```

For the whole planet:

```sh
SATURN_ARCH=GPU SATURN_WINDS=cassini SATURN_RELAX_DAYS=30 julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/saturn_two_layer.jl
julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/analyze_global.jl saturn_two_layer.jld2
```

All the options are listed at the top of `saturn_two_layer.jl`. `analyze.jl` makes one
figure per run and `animate.jl` a movie of the upper layer's potential vorticity. `saturn_two_layer.pbs` does all
three on one V100 on Gadi. `analyze_global.jl` replaces both scripts for the whole planet: a figure of
both poles, a movie, and the power in each wavenumber as a CSV file.
