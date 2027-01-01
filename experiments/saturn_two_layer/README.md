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
- **Maintaining the jet.** The upper wind and the layer thickness are relaxed to the balanced initial
  state, over `SATURN_RELAX_DAYS` (off by default) and `SATURN_RELAX_H_DAYS` (the same unless set).
  - With `SATURN_RELAX=mean` (the default on the channel) only the zonal means of the upper wind and of the
    buoyancy are relaxed, which restores the jet without damping the waves. The deep wind is held in full.
  - Between fixed levels the buoyancy plays the part of the thickness, so b is relaxed in both levels.
  - Relaxing the winds alone lets the thickness drift away from balance with them. It also damps
    short waves more than long ones. In a narrow channel with τ = 10 days, it lowers the growth rate by
    0.046 per day for m = 8 and 0.08 for m = 16. Relaxing both lowers each by 0.1 = 1/τ, so
    the fastest-growing wave stays the same.
  - MJ15 use a "Rayleigh forcing term" for the jet's losses but give neither its form nor its time scale.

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
panels. The planet and the winds are those of the one-layer experiment. The full fields are relaxed, not
only their zonal means, unless `SATURN_RELAX=mean`.

The Yin-Yang grid itself seeds m = 4: at 0.5° its errors give v of about 0.1 m s⁻¹, mostly m = 4, in the
first days. The random initial perturbation (`SATURN_NOISE`) has to be well above that, or the grid picks the wave.

**Why a deep wind helps.** With one layer, the shape of that layer has to balance the winds, so it must
be deep (L_d of about 2,600 km at the hexagon) or it vanishes at the poles. If the deep wind equals the
cloud-level wind, there is no shear to balance, and L_d is free.

Linear growth rates of the upper layer over a held deep wind, without relaxation (shallow-water
equations on the sphere, observed winds, waves on each jet):

| deep wind | L_d at 75.5°N (km) | hexagon jet: fastest m (per day) | decagon jet: fastest m (per day) |
|---|---|---|---|
| same as above | 1,300 | 6–7 (0.17) | almost stable (0.03) |
| same as above | 1,450 | 6–8 (0.22) | 8–10 (0.11) |
| **same as above** | **1,600** | **6–7 (0.27)** | **10–11 (0.19)** |
| same as above | 2,000 | 7 (0.37) | 11–12 (0.35) |
| none | 2,640 | 10 (0.40) | 15 or more (0.35) |

Relaxing winds and thickness over τ lowers every rate by 1/τ, so by 0.1 per day for τ = 10 days.

So at L_d = 1,600 km, the default here, waves close to the hexagon and the decagon grow fastest at the
same time. Linear theory does not say which waves survive at large amplitude. The runs have to show that.

With no deep wind poleward of 50° and the same L_d, the static stability is 0.32 of its value at the
hexagon near the poles and 1.5 of it at low latitudes. That is still stable, so the two cases can be
compared at the same L_d. At 1,300 km it would vanish at the poles.

### MJ15's jet on the whole planet

In MJ15 a jet that weakens with depth gives six sides, and the same kind of jet without that change gives a
vortex street. This variant puts their series 3 jet (125 m s⁻¹, 2,630 km wide at half its height) in
place of the hexagon jet, in both the initial and the target wind, and removes the deep wind under it:

```sh
SATURN_WINDS=cassini SATURN_PROFILE_FILE=experiments/saturn_two_layer/data/target_mj2015_hexagon.csv
SATURN_DEEP_JET_FRACTION=0 SATURN_LD_KM=1100
```

- **Deep wind: none under the jet** (71° to 79°N). MJ15's own is westward there, about −20 m s⁻¹. With that,
  linear theory gives growth of at most 0.13 per day at L_d = 1,100 km, hardly more than the damping for τ = 10 days.
- **Deep wind elsewhere: equal to the wind above**, under the polar vortex too. MJ15 have no vortex. Without a deep
  wind there, the stratification would vanish at the pole for L_d = 1,100 km.
- **L_d = 1,100 km at the jet, as MJ15 quote.** The static stability is then 0.76 to 1.24 of its value at the
  jet, so neither layer comes close to vanishing.
- **Fastest-growing waves:** m = 10 to 13, at 0.3 per day without relaxation. m = 6 grows at 0.09 per day, just
  below the damping for τ = 10 days. A hexagon would have to come from the nonlinear evolution of the shorter waves.
- **The decagon jet is nearly stable at this L_d** (0.01 per day), so this run is only about the north.

Tested for 4 days on CPU at 0.5° with τ = 10 days: the jets stay balanced, without grid-scale noise.

It also differs from MJ15 in having two levels instead of 20, relaxation of winds and thickness over τ, and a
sphere on which the jet's circle is 92,000 km around instead of 87,000 km. That favours an m about 6% higher.

### MJ15's jet over their westward deep wind, relaxing only the zonal mean

This variant is the closest to MJ15's series 3, the one whose hexagon barely drifts:

```sh
SATURN_WINDS=cassini SATURN_PROFILE_FILE=experiments/saturn_two_layer/data/target_mj2015_hexagon.csv
SATURN_DEEP_JET_WIND=mj15 SATURN_THICKNESS_RATIO=0.04 SATURN_LD_KM=1100
SATURN_RELAX=mean SATURN_RELAX_DAYS=10
```

- **Deep wind:** the bottom wind of their Fig. 3 between 71° and 79°N (planetocentric), from about −34 m s⁻¹
  to −19 m s⁻¹. It is blended into the cloud wind by 68° and 82°N. Their channel is wider, 63° to 87°N, but
  putting the westward wind from 65° to 79°N or from 67° to 82°N instead hardly changes the growth rates at the jet.
- **Polar vortex:** kept, with the deep wind equal to the cloud wind below it. MJ15 have no vortex.
- **Relaxation:** only the zonal means of the upper wind and of the buoyancy, so the waves of the upper layer
  are not damped. MJ15 say that a Rayleigh term restores the jet's zonal kinetic energy, without a time scale.
- **The deep wind is held in full** over 1 day. In MJ15 it does not change in 500 days. With only its zonal mean
  held, the deep jets are unstable by themselves, at up to 0.7 per day at 55°S.
- **h₁/h₂ = 0.04** instead of 0.01. This is our choice, not a value from MJ15, and it sets which wave wins:

  | h₁/h₂ | m = 6, per day | fastest up to m = 13 |
  |---|---|---|
  | 0.01 | 0.005 | m = 12 to 13, 0.06 |
  | 0.04 | 0.07 | m = 7, 0.08 |
  | 0.07 | 0.16 | m = 7, 0.18 |
  | 0.15 | 0.38 | m = 8, 0.47 |

  These are linear quasi-geostrophic rates without wave damping, for L_d = 1,100 km. At 0.04 the wave needs
  weeks to grow. In MJ15 it settles after 400 days. Waves on the other jets grow at most at 0.04 per day.
  Relaxing the full fields over 10 days would remove 0.1 per day, enough to kill it.

Tested for 4 days on CPU at 0.5°: the least static stability stays at 0.60, there is no grid-scale noise, and the
zonal-mean jet stays within 2 m s⁻¹ of its start. The relaxation restores a zonal departure at 1/τ to within 0.3%
and does not act on an m = 6 wave added to it.

### Variations on MJ15's jet

With no deep wind under the jet and L_d = 1,100 km, a 1,000-day run at 0.25° (τ = 10 days) settles into a heptagon.
**With the jet moved 1.2° poleward (`SATURN_JET_SHIFT=1.2`) it settles into a hexagon that lasts to day 1,000**, with the jet
at about 117 m s⁻¹. That holds for another random seed, for starts from m = 6 and m = 7, and with a deep wind of
0.25 times the jet. The options below change one thing at a time. They need `SATURN_PROFILE_FILE` with MJ15's jet, except where noted:

- **`SATURN_JET_SPEED`, `SATURN_JET_CURVATURE`:** another Gaussian jet, U₀ exp(-b y² / 2U₀). Its width goes as √(U₀/b), so
  keeping U₀/b = 12.5 keeps MJ15's width.
- **`SATURN_JET_SHIFT`:** moves the jet poleward. The jet's circle is 92,000 km around on this sphere, against 84,700 km
  on Saturn, which favours too many sides. A shift of 1.2° gives Saturn's length.
- **`SATURN_START_WAVE`, `SATURN_START_MEANDER`:** starts from a jet that already meanders with this wavenumber, to
  see whether it lasts. The wave is in balance, and the relaxation still pulls towards the zonal jet. The default
  meander of 0.5° gives v of up to 26 m s⁻¹ for m = 6. Any profile will do.
- **`SATURN_DEEP_JET_WIND=-5`:** a uniform deep wind under the jet, in m s⁻¹. Any profile will do.
- **`SATURN_POLAR_VORTEX=false`:** removes the northern polar vortex at both levels. Any profile will do.

### A decagon in the south

**Runs of 1,000 days hold a hexagon in the north and a decagon in the south, for a limited range of southern settings.** The
north keeps the settings of the lasting hexagon. In the south, a 150 m s⁻¹ Gaussian jet lies over a weaker deep wind. Starts are
from small noise unless given. The last column gives the wavenumber that leads over the last 100 days.

| σ (km) | deep wind over the wind above | start | southern m |
|---|---|---|---|
| **1,350**, **1,400**, **1,450** | **0.5** | noise | **10**, from day 146 to 161 on |
| **1,400** | **0.45** | noise | **10**, from day 84 on |
| 1,400 | 0.5 | m = 9; m = 11 | 9; 11, throughout |
| 1,400 | 0.6 | noise, two seeds | 8 or 9 |
| 1,400 | 0.6 | m = 10; m = 11 | 10, but mixed with m = 4 to 6 and 9; 11 |
| 1,300 | 0.6 | noise | 6 |
| 1,500 | 0.55 | noise | 9 |
| 1,250 | 0.5 | noise | 12, unsettled |
| 1,118 | 0.25 | noise | 12, unsettled |
| 1,400 | 1 | noise; m = 10 | 15; 16 |
| 1,250 | 1 | noise; m = 10 | 17; 16 |
| 1,118 | 1 | noise | 18 |
| **observed jet, L_d = 2,100 km there** | **0.75** | noise | **10**, from day 125 on |

m = 6 leads in the north in all of them. So all four runs from noise with a deep wind of 0.45 to 0.5 and σ within 50 km of 1,400 km
choose ten sides, but ten is not the only steady state: nine and eleven also last when the run starts there.

**With the observed southern jet** the decagon is weaker (rms v 3.3 m s⁻¹). Raising L_d over the whole southern hemisphere also makes
its neighbours wavy: on day 1,000 the jet at 70°S has 6 sides and the edge near 42°S has 9. With L_d as in the north they stay
nearly round.

In the runs with MJ15's jet alone the decagon jet stays free of waves. In linear theory (L_d = 1,100 km, no
relaxation) the observed jet, 139 m s⁻¹ and 5.3° wide at half its height, is practically stable (at most 0.01 per day) for any deep wind from none to
the wind above. As in the north, where MJ15's jet is stronger than the observed one, `SATURN_SOUTH_JET_SPEED` puts a
Gaussian jet in its place. The default latitude, 56.9°S, gives its circle the length it has on Saturn.

Growth rates (per day) for 150 m s⁻¹:

| σ (km) | deep wind over the wind above | fastest m | its rate | m = 10 |
|---|---|---|---|---|
| 1,600 | 1 | 6 | 0.08 | 0.04 |
| 1,400 | 1 | 11 | 0.27 | 0.27 |
| 1,250 | 1 | 13 | 0.44 | 0.41 |
| 1,118 | 1 | 15 or more | 0.65 | 0.54 |
| 1,400 | 0.5 | 13 | 0.28 | 0.26 |
| 1,118 | 0.5 | 19 | 0.59 | 0.40 |
| 1,118 | 0.25 | 19 or more | 0.44 | 0.23 |

All of these jets are narrower than the observed one: σ = 1,400 km is 3.2° wide at half its height.

**The deep jet must not be unstable by itself.** With a deep wind equal to the 150 m s⁻¹ jet, the runs settle at 15 to 18
sides, and an m = 10 start is lost within 50 days. Those waves come from the deep jet. It has no
deformation radius to steady it, so its waves grow at 1.13 and 1.28 per day in linear theory, and the hold over
1 day removes only 1 per day. The theory gives the runs' wavenumbers (16 and 17 to 18) and drift (58 m s⁻¹, against
54 for m = 15). At 0.6 times the jet they grow at 0.63 to 0.74 per day, so the hold wins.

Measurements over days 900 to 1,000 support this. With the full deep wind, rms v in the deep layer is 85% of that in the upper
layer (8.7 of 10.3 m s⁻¹ for m = 15, 12.5 of 14.7 for m = 17), and the deep jet ends faster than the upper one. In the decagon
run the deep layer has almost no waves (0.03 m s⁻¹), and the upper jet keeps its width to about 3% (3,400 km at half its
height, 3,300 at the start).

**What a one-jet model gives.** It solves the upper level's equations over a deep wind held fixed, in a band of latitude.
It is a guide only, and gives one side more than the full model: 7 and 8 for the hexagon jet with and without the shift, not 6
and 7, and 11 in the south where the full model gives 10.

| southern jet | deep wind over the wind above | L_d at the jet (km) | m after 150 to 200 days |
|---|---|---|---|
| 150 m s⁻¹, σ = 1,400 km | 0.5 | 1,440 | 11 |
| the same | 0.6 | 1,440 | 10 (three starts) |
| the same | 0.7 | 1,440 | 6 |
| observed | 0.75 | 1,940 | 10 |
| observed | 0.75 | 2,140 | 11 |
| observed | 0.5 | 2,140 | 13 |

**The observed jet, with a larger L_d in the south.** The observed jet makes waves once L_d there is about 1,900 km or more.
`SATURN_SOUTH_LD_KM` sets L_d at the decagon jet by raising the static stability of the southern hemisphere alone, which leaves
the winds in balance and the north as it is. Set `SATURN_SOUTH_JET_LATITUDE=55.5` with it, the observed latitude.
Tested for 4 days on CPU at 0.5°, with 2,100 km and 0.75: balanced, no grid-scale noise, least static stability 0.72.

**No sign of an error at the join of the grid's panels.** The Yin-Yang panels meet at the equator, where strong eddies can leak
mass and so spin the planet up. In the m = 10 run (σ = 1,400 km, 0.5) and the m = 15 run, the planet-wide (solid-body) part of
the change in the upper wind reaches 0.02 m s⁻¹ by day 100 and then stays there. The depth-mean flow has no jump at the
equator above 0.03 mm s⁻¹. The narrow peak of the equatorial jet itself drops by 5.6 m s⁻¹ and levels off by day 200, with
waves of 5 m s⁻¹ there.

### Tests with the observed winds

- **CPU, 0.5°, 3 days, winds and thickness relaxed over 10 days:** with and without the deep wind, the jets keep
  their speed and there is no grid-scale noise.
- **V100, 0.25°, 20 days, only the winds relaxed over 10 days:** both cases run cleanly. With the deep
  wind the hexagon jet has a small m = 5 meander by day 20. That is too short to say which wave lasts.

## Running

```sh
julia --project=experiments/saturn_two_layer -e 'using Pkg; Pkg.instantiate()'
SATURN_SERIES=3 SATURN_RELAX_DAYS=30 julia -t 4 --project=experiments/saturn_two_layer experiments/saturn_two_layer/saturn_two_layer.jl
julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/analyze.jl saturn_two_layer.jld2
julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/animate.jl saturn_two_layer.jld2
```

For the whole planet:

```sh
SATURN_ARCH=GPU SATURN_WINDS=cassini SATURN_RELAX_DAYS=10 julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/saturn_two_layer.jl
julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/analyze_global.jl saturn_two_layer.jld2
```

All the options are listed at the top of `saturn_two_layer.jl`. `analyze.jl` makes one
figure per run and `animate.jl` a movie of the upper layer's potential vorticity. `saturn_two_layer.pbs` does all
three on one V100 on Gadi. `analyze_global.jl` replaces both scripts for the whole planet: a figure of
both poles, a movie, and the power in each wavenumber as a CSV file.
