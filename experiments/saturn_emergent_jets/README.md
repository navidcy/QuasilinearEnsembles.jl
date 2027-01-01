# Do Saturn's jets form by themselves?

The runs in `experiments/saturn_two_layer` and `experiments/saturn_yin_yang` relax to Saturn's observed winds. They can
show which waves live on those jets, but not why the jets are there. Here nothing knows about the
observed winds: the planet starts from rest, small-scale turbulence is stirred at random, and the jets have to form
and equilibrate through their interaction with the eddies.

## Setup

The recipe is that of [Farrell and Ioannou (2017)](https://doi.org/10.1103/PhysRevFluids.2.073801) (FI17), on the whole
sphere, fully nonlinear.

| | FI17 | here |
|---|---|---|
| domain | channel at 74°N, 10,000 km wide | whole sphere, Yin-Yang grid at 0.25° |
| dynamics | two-layer quasi-geostrophic, second-order closure | two-level primitive equations, all interactions kept |
| layers | equal, L_d = 1/λ = 1,000 km | equal, L_d = 1,000 km at 74°, growing as 1/f |
| stirring | white in time, zonal waves 1–56 (wavelengths down to 1,400 km) | white in time, isotropic, ℓ = 99–101 (3,700 km), m = 0 left out |
| stirred layer | both, or the upper one | the upper one |
| power | 10⁻⁴ W kg⁻¹ | 10⁻⁴ W kg⁻¹ of the upper layer |
| eddy damping | 5 days, on the potential vorticity | 5 days, on u, v and b |
| damping of the zonal mean | none | none |
| β in the lower layer | planetary, or 9.8 times that (a sloping deep layer) | planetary |

- **What is imposed:** the planet's size and rotation, L_d, and the scale, power and damping of the eddies.
- **What is not:** any wind, any jet latitude, any preferred zonal wavenumber.
- **Stirring at 3,700 km** is 14 cells at 0.25°. FI17's shortest waves would need a finer grid.
- **Exact isotropy** needs the m = 0 part of the stirring too, 1 in 2ℓ + 1 harmonics. `SATURN_STIR_ZONAL=true` keeps it.
- **With the planetary β alone, FI17 get about 30 m s⁻¹** at 74°N, for one jet in a channel 10,000 km wide. They need 6.9 times that β for the observed
  98.7 m s⁻¹. So weaker polar jets than Saturn's are expected here. See "What would make the jets look like Saturn's?".
- **It takes long:** about 1,000 days in FI17.

## Details of the implementation

- **The stirring is added between time steps, so the free surface has to be told.** The split-explicit free surface keeps
  its own copy of the depth-integrated transport and restores it at each step, which undoes the depth-mean part of a kick.
- **The zonal mean is corrected for its own smoothing.** It comes from remapping to latitudes and longitudes and back.
- **The planet's angular momentum is held at zero.** Nothing exerts a torque on the planet, but the discretised momentum
  advection does. At 12 cells per stirring wavelength the whole planet spins up eastward by about 0.01 m s⁻¹ per day. With an
  undamped zonal mean that adds up to 10 m s⁻¹ in 1,000 days. It disappears with linear dynamics, not with another
  advection scheme, and it is smaller with more cells per wavelength. So a solid-body rotation, with the surface
  displacement in balance with it, is removed every few steps. The log says how much. This cannot
  correct errors that sum to zero over the planet, so a run at another resolution or stirring scale is needed to trust the jets.
- **The stratification is not maintained.** Only the eddies' buoyancy is damped. The least static stability is logged.

## First cases

| case | stirring | damping of eddies / zonal mean | question |
|---|---|---|---|
| base | ℓ = 100, 10⁻⁴ W kg⁻¹ | 5 days / none | FI17's recipe |
| coarser stirring | ℓ = 60, 10⁻⁴ W kg⁻¹ | 5 days / none | 24 cells per wavelength: do the jets depend on the stirring scale and its numerical errors? |
| weak uniform damping | ℓ = 100, 2 × 10⁻⁵ W kg⁻¹ | 1,000 days / 1,000 days | do planetary waves grow when nothing damps them quickly? |

What to expect, from the linear stability of the homogeneous turbulence (barotropic jets on a β-plane at 50°,
barotropic and baroclinic eddies, interactions among eddies left out as in FI17). Growth per day of jets that repeat n times around a great circle:

| case | n = 12 | n = 25 | n = 50 |
|---|---|---|---|
| base | 0.001 | 0.004 | 0.016 |
| coarser stirring | 0.001 | 0.005 | 0.016 |
| weak uniform damping | 0.12 | 0.26 | 0.50 |

Saturn's own jets repeat about 25 to 30 times. In all the cases narrow jets grow first, and wider ones have to come from
their merging. With 5-day damping that may take more than 2,000 days. With weak damping it should be much faster.

## How small and how strong should the stirring be?

Nobody has measured the scale at which Saturn's turbulence gets its energy. These are the indications, as wavelengths
(2πa/ℓ, or 2πL_d for a deformation radius L_d):

| indication | wavelength | ℓ |
|---|---|---|
| Jupiter's cloud-tracked winds: kinetic energy goes upscale above, and downscale below, this scale ([Young and Read 2017](https://doi.org/10.1038/nphys4227) (not read in full), reviewed in [Read et al. 2020](https://doi.org/10.1186/s40562-020-00159-3)) | 2,000–3,000 km | |
| a Saturn climate model at 0.5°, the same change of direction ([Cabanes et al. 2020](https://doi.org/10.1016/j.icarus.2020.113705)). Its deformation scale, at ℓ = 225, is barely resolved | 2,200 km | 170 |
| Saturn's small clouds and vortices, most often 400–600 km across and mostly below 1,500 km ([Choi et al. 2009](https://doi.org/10.1029/2008JE003254)), taking a wavelength as two diameters | 800–3,000 km | 120–460 |
| baroclinic eddies, if L_d ≈ 500 km (Choi et al. 2009, from those sizes) | 3,100 km | 120 |
| baroclinic eddies, with L_d = 1,000 km as here | 6,300 km | 58 |
| baroclinic eddies, if L_d ≈ 1,500 km / sin φ (from potential vorticity, as used by [Read et al. 2022](https://doi.org/10.1029/2021JE006973)) | 9,400 km or more | 39 or less |

So 2,000–3,000 km is the best guess if convection or small eddies feed the jets, and 6,000 km or more if baroclinic
instability of large scales does. The first cases, at 3,700 km, are a little above the first range. ℓ = 120 (3,050 km) is at its edge.
At 12 cells per wavelength it takes a 0.25° grid, and 0.5° can carry ℓ = 60.

For the power, what is measured is the rate at which eddies feed the jets at cloud level: 3.3 × 10⁻⁵ W kg⁻¹ in the southern hemisphere
([Del Genio et al. 2007](https://doi.org/10.1016/j.icarus.2007.02.013) (not read in full)), and 4 × 10⁻⁵ to 1.4 × 10⁻⁴ W kg⁻¹ poleward of 66° (Read et al. 2022).
The stirring power should be of that order in the upper layer. If the jets are deep, the average over depth is much smaller: the climate model of Cabanes et
al. (2020) passes only 2 × 10⁻⁶ W kg⁻¹ upscale.

## Runs to a steady state

The first cases stop at 2,000 days, and with an undamped zonal mean nothing guarantees that the jets settle. In these, the
stirring is exactly isotropic (`SATURN_STIR_ZONAL=true`), and all the damping is slow and acts on the jets too, so the total energy has to level off.

These run on the latitude-longitude grid between walls at ±80°, at 0.5°, because the Yin-Yang grid exerts too large a torque when the damping is weak (next section).
All are stirred at ℓ = 60 (6,100 km) with 10⁻⁴ W kg⁻¹ for 2,000 days, 12 cells per wavelength. The first two follow "What would make the jets look like Saturn's?".

| case | deep layer | damping | question |
|---|---|---|---|
| ll_saturnlike | thinned by 0.8 at the poles | deep drag of 500 days beyond 33°, nothing else | do strong, close jets and a wide equatorial jet form together? |
| ll_flat | uniform | the same | what does the thinning do? |
| ll_uniform | thinned by 0.8 | everything but the zonal-mean buoyancy, 1,000 days | what does the drag do? This is the damping that worked best in the quasi-geostrophic model |

Next, from "Closer jets need a deep layer that is thick where it slopes", with `SATURN_LAYER_KM=500`, 4 × 10⁻⁴ W kg⁻¹, 500-day damping of everything but the zonal-mean buoyancy, and a deep layer 10 times as thick as the
upper one at the equator and as thick at the poles:

| case | stirring at the equator | question |
|---|---|---|
| ll_thick | as elsewhere | are the jets as close as Saturn's? |
| ll_thick_equator | 5 times the power, half the excess at 10° | does a strong, wide equatorial jet form? |

If one of them comes close to Saturn, it has to be repeated at 0.25°, which takes about eight times as long, and with stirring at ℓ = 120.

If all the energy went upscale and none were lost to the grid or to buoyancy, the root-mean-square wind √(ε/μ), with ε the power averaged over both layers and μ the damping
rate, would be 66 m s⁻¹ in ll_uniform. The coarse run below keeps at least half of the input in kinetic energy.

A run counts as settled when the energies of the jets and of the eddies, which `analyze.jl` prints for ten successive parts of the
run, show no trend over the last three, and the jets keep their latitudes.

## The spurious torque

The solid-body rotation that a run removes shows how well the grid conserves angular momentum. In the first cases it adds up to less than 0.6 m s⁻¹ in
2,000 days with 5-day eddy damping, but to 188 m s⁻¹ with weak damping. That is 0.09 m s⁻¹ per day, against the 0.03 m s⁻¹ per day that
1,000-day damping takes from a jet of 30 m s⁻¹, so the weakly damped jets cannot be trusted.

Tests on CPU, continuing the state of the coarse run at day 240 (12 cells per stirring wavelength) for 2 to 3 days without stirring or damping:

| change | drift (m s⁻¹ per day) |
|---|---|
| none | -0.022 to -0.028 |
| 6 × 6 interpolation between the panels, instead of 4 × 4 | -0.024 |
| 6 × 6, and vorticity advected at 7th order | -0.025 |
| 6 × 6, and centred momentum advection | -0.015 |
| linear dynamics | levels off after a day |
| the same state on a grid twice as fine | none over 3 days: it swings between -0.02 and +0.02 m s⁻¹ |

- **Advection is not the main cause.** Summed over the planet, the discrete advection gives a torque of the other sign. The rest arises where the two panels of the grid meet:
  each panel steps its own copy of the overlap, their fluxes differ, and mass leaks through the seam at about 50 m of depth per day (of 4,000 km).
  Oceananigans' conservation fixer returns the mass, but uniformly, so not where it was lost.
- **Balanced steady jets do not cause it.** With no eddies the drift stops after a day.
- **Resolution is not enough.** A run at 0.25° with 24 cells per stirring wavelength, deep drag and a thinned deep layer (the first two options of `ll_saturnlike`, on the Yin-Yang grid)
  had 23 m s⁻¹ removed by day 370. That came in jumps of up to 10 m s⁻¹ within 20 days, 0.1 m s⁻¹ per day on average from day 200 to 300.
- **Where the mass goes:** in the zonal means of both weakly damped runs, the depth-integrated meridional flow has a source or a sink at the equator. There, at
  longitudes ±135°, the ends of one panel meet the other. The fixer spreads the opposite over the planet. The Coriolis force on the flow between the two
  gives a torque with the sign and the timing of the jumps, and the right size within a factor of two. In the runs with 5-day eddy damping it is hardly there.
- **The correction does not repair this,** because the torque does not have the shape of a solid-body rotation. What is left pushes the equator westward.

The remedy is `SATURN_GRID=latlon`, latitudes and longitudes between walls, with momentum advected in flux form. It has no joins and conserves mass to round-off. The state of day 240 again, at 1°:

| grid and momentum advection | drift (m s⁻¹ per day) |
|---|---|
| Yin-Yang, vector-invariant WENO | -0.022 to -0.028 |
| latitude-longitude, vector-invariant WENO | +0.015 |
| latitude-longitude, flux-form WENO | -0.0003 |
| the same, with the deep layer thinned by 0.8 | less than 0.0001 over one day; it swings by 0.0003 m s⁻¹ |

It has no poles, so it cannot carry polar vortices, and the hexagon's jet at 76° is close to a wall. The short cells near 80° make the time step four times shorter.

## Checked

- **Stirring:** on a coarse grid 98% of the energy of the first kicks is in the flow after they are added. Without telling the free surface,
  half of a kick is lost.
- **Damping:** jets 45° of latitude apart lose 3 × 10⁻⁵ of their energy in 9 days, while an m = 6 buoyancy wave decays at exactly the set rate.
- **Restart:** a coarse run continued from its restart file goes on with the same energy.
- **Deep drag:** after one application, winds in the lower layer beyond 33° decay at the set rate, those at the equator not at all, and the angular
  momentum changes by what the drag takes.
- **Thinned deep layer:** at 2° the planet stays at rest, with winds below 10⁻¹³ m s⁻¹ after 20 steps.
- **Latitude-longitude grid:** at 1°, 10 days from rest with stirring and deep drag remove at most 0.001 m s⁻¹ of rotation in all, with and without the thinning.
- **Isotropy:** with m = 0 kept, 400 draws at ℓ = 20 have the same variance eastward and northward in every 20° band of latitude,
  within 4%, and no correlation between the two.
- **GPU:** 2,000 days at 0.25° take 10.3 hours on one V100, or 370 SU on Gadi.

## Results so far

The three first cases, at 0.25° for 2,000 days. Speeds are of the zonal-mean wind in the upper layer, over the last 100 days:

| case | jets | distance between eastward jets | energy of jets / eddies, upper layer (m² s⁻²) | settled? |
|---|---|---|---|---|
| base (ℓ = 100, 3,700 km) | about 3 m s⁻¹, everywhere | 3.9° (4,000 km) | 3 / 19 | nearly |
| coarser stirring (ℓ = 60, 6,100 km) | 10 to 12 m s⁻¹, everywhere | 7.3° (7,400 km) | 26 / 16 | nearly |
| weak uniform damping (ℓ = 100) | 36 m s⁻¹ at the equator, 16 to 22 m s⁻¹ elsewhere, and an m = 3 wave from 50°S to 50°N | about 18° | 115 / 186 | yes, but not to be trusted (see above) |

With 5-day damping the jets are only slightly farther apart than one stirring wavelength, so the stirring scale sets them. Saturn's jets are
12 to 15° apart and about 100 m s⁻¹ or more.

One coarse run on CPU: 1°, stirring at ℓ = 30 with 10⁻⁴ W kg⁻¹, everything damped over 200 days. Jets form from rest
and are still strengthening at day 216. Over days 166 to 216:

- An eastward jet of 21 m s⁻¹ at the equator in the upper layer, with westward flow below it.
- Westward flow of up to about 20 m s⁻¹ around 70° in both hemispheres, the same in both layers. Saturn's jets there are eastward.
- Weak eastward jets of 2 to 7 m s⁻¹ in between. The eddies hold about seven times the jets' energy, and no single wave dominates.

## What would make the jets look like Saturn's?

The weakly damped run against the cloud-level winds of García-Melendo et al. (2011). The run's numbers have the caveat above.

| | Saturn | weakly damped run |
|---|---|---|
| equatorial jet, upper layer | 385 m s⁻¹, more than half of that within 16° of the equator | 36 m s⁻¹, within 3° |
| eastward jets beyond 25° of latitude | 84 to 144 m s⁻¹, about 14° apart | 7 to 22 m s⁻¹, about 26° apart |
| rms of the zonal-mean wind about its mean, beyond 25° | 43 m s⁻¹ | 15 m s⁻¹ (beyond 30°) |
| β - ∂²U/∂y² | negative over 39% of the latitudes between 5° and 75° | positive everywhere |

`two_layer_beta_plane.jl` is a fast quasi-geostrophic model of mid-latitudes, 79° of latitude wide, for trying settings. In it, 2,000 days with stirring at 6,100 km and 10⁻⁴ W kg⁻¹
unless stated give:

| case | distance between eastward jets | rms wind of the jets (m s⁻¹) | eastward jets (m s⁻¹) | β - ∂²U/∂y² < 0 |
|---|---|---|---|---|
| uniform damping, 400 days | 26° | 25 | 47 | nowhere |
| uniform damping, 1,000 days, L_d = 1,000 km | 39° | 41 | 80 | nowhere |
| uniform damping, 2,000 days | 26° | 53 | 94 | 1% |
| drag on the deep layer alone, 500 / 100 / 20 days | 26 / 20 / 13° | 41 / 16 / 4 | 70 / 25 / 2 | 2% / nowhere / nowhere |
| deep layer 10 times as thick, uniform damping, 2,000 days | 13° | 16 | 25 | 3% |
| uniform damping, 1,000 days, L_d = 1,000 km, and a deep layer with an extra β of 4 × 10⁻¹² m⁻¹ s⁻¹ | 20° | 41 | 75 | 14% |
| the same, 6.5 × 10⁻¹² m⁻¹ s⁻¹ | 26° | 42 | 81 | 7% |
| the same, 1.44 × 10⁻¹¹ m⁻¹ s⁻¹ (FI17's value) | 16° | 40 | 72 | 45% |
| eddies damped over 5 days, zonal mean undamped, L_d = 1,000 km, 4,000 days | 8° | 7 | 9 | 20% |
| the same, with the extra β of 1.44 × 10⁻¹¹ m⁻¹ s⁻¹ (FI17's recipe) | 11° | 32, still growing | 53 | 61% |

Several of these are still changing slowly, and a domain with only 2 to 6 jets makes the distances uncertain by a jet either way. The case with 16° has
been repeated with another seed for 4,000 days: it keeps 5 jets, 16° apart, with an rms wind of 42 m s⁻¹ in both of the last two quarters.

- **Power and damping alone do not do it.** They make the jets faster, but faster jets are also farther apart, as the Rhines scale √(U/β) says. The two layers
  move together, so drag on the deep layer brakes both.
- **A deep layer with a stronger gradient of potential vorticity does.** It lets the jets be as strong and nearly as close as Saturn's. Such a gradient
  arises if the deep layer thins towards the poles. FI17 need it for the jet at 74°N, and call it a topographic β. What it stands for on Saturn is not known, so it is a fit
  and not a prediction. [Thomson and McIntyre (2016)](https://doi.org/10.1175/JAS-D-14-0370.1) (not read in full) get steady, nearly straight jets on Jupiter by prescribing jets in the deep layer instead.
- **The strong, wide equatorial jet needs a deep drag that spares the equator.** In the general circulation model of [Liu and Schneider (2010)](https://doi.org/10.1175/2010JAS3492.1),
  Saturn gets an eastward equatorial jet of about 230 m s⁻¹ with a drag of 1/(100 days) poleward of 33° only, and their Jupiter
  gets none when the same drag acts everywhere. `SATURN_DEEP_DRAG_DAYS` and `SATURN_DRAG_FREE_LATITUDE` do this here.

`SATURN_DEEP_THINNING` thins the lower layer of the planet model as exp(-γ sin²φ), which gives it an extra β of 2γ sin²φ times the planetary one. With
0.8, a fifth of the layer is left at the poles, and the extra β at 45° is 1.6 times the planetary one, or 6 × 10⁻¹² m⁻¹ s⁻¹.

### The first run with both (ll_saturnlike)

It ran for 2,000 days at 0.5° between walls at ±80°. At most 0.06 m s⁻¹ of rotation had to be removed.

| | Saturn | ll_saturnlike, days 1,900 to 2,000 |
|---|---|---|
| rms of the zonal-mean wind beyond 30° of latitude (Saturn to 80°) | 59 m s⁻¹ | 66 m s⁻¹ |
| eastward jets beyond 15° | 84 to 144 m s⁻¹, about 14° apart | 82 to 158 m s⁻¹, 20 to 30° apart |
| equatorial jet, upper layer | 385 m s⁻¹, wide | 107 m s⁻¹, narrow, over a westward wind as strong in the lower layer |
| south of 60°S | two eastward jets | westward everywhere, to -145 m s⁻¹ |

The jets have kept their latitudes since day 800, after two mergers, and the eddies have kept their energy since day 1,000. The jets still strengthen, by 2% in the rms wind in the last 200 days.
So the speed is right away from the equator, the spacing and the equatorial jet are not.

### Closer jets need a deep layer that is thick where it slopes

The quasi-geostrophic runs above have layers of equal thickness, but a layer that has thinned to a fifth hardly acts on the one above. With the thickness that the
slope implies at 45° (L_d = 1,360 km there):

| lower / upper thickness | extra β (10⁻¹² m⁻¹ s⁻¹) | power (W kg⁻¹) | damping | distance | rms wind | eastward jets |
|---|---|---|---|---|---|---|
| 1 | 6.5 | 10⁻⁴ | deep drag, 500 days | 20° | 42 | 79 |
| 1 | 14.4 | 10⁻⁴ | deep drag, 500 days | 16° | 43 | 69 |
| 1 | 14.4 | 10⁻⁴ | 500 days | 16° | 30 | 55 |
| 1 | 25 | 2 × 10⁻⁴ | 500 days | 16° | 43 | 81 |
| 0.3 | 9.2 | 10⁻⁴ | 1,000 days | 26° | 58 | 111 |
| 0.17 | 14.4 | 10⁻⁴ | 1,000 days | 26° | 62 | 114 |
| 0.17 | 14.4 | 10⁻⁴ | 500 days | 26° | 43 | 82 |
| 2 | 12 | 2 × 10⁻⁴ | 1,000 days | 20° | 49 | 89 |
| 3.2 | 9.2 | 2 × 10⁻⁴ | 1,000 days | 16° | 40 | 68 |
| 3.2 | 9.2 | 4 × 10⁻⁴ | 500 days | 16° | 40, steady | 70 |
| 5 | 14.4 | 4 × 10⁻⁴ | 1,000 days | 16° | 48 | 80 |

So more thinning alone would not help. A lower layer 10 times as thick as the upper one at the equator and as thick at the poles
(`SATURN_DEEP_THICKNESS=10`, `SATURN_DEEP_THINNING=0.9`) has the values of the two cases with 3.2 at 45°. `SATURN_LAYER_KM=500` keeps its free surface as slow as now.
It can also hold the westward momentum that a strong equatorial jet in the upper layer leaves behind.

For the equatorial jet, `SATURN_EQUATOR_BOOST` makes the stirring stronger near the equator, where Liu and Schneider (2010) find that convection excites
most Rossby waves. These options have run for 10 to 20 days on a coarse grid on CPU.

## Running

```sh
julia --project=experiments/saturn_emergent_jets -e 'using Pkg; Pkg.instantiate()'
SATURN_ARCH=GPU julia -t 12 --project=experiments/saturn_emergent_jets experiments/saturn_emergent_jets/saturn_emergent_jets.jl
julia --project=experiments/saturn_emergent_jets experiments/saturn_emergent_jets/analyze.jl saturn_emergent_jets
```

A coarse test on CPU:

```sh
SATURN_NPHI=90 SATURN_STIR_DEGREE=30 SATURN_STOP_DAYS=20 julia -t 4 --project=experiments/saturn_emergent_jets experiments/saturn_emergent_jets/saturn_emergent_jets.jl
```

To analyse a run in several parts as one, name the earlier parts:

```sh
ANALYZE_EARLIER=run_part1 julia --project=experiments/saturn_emergent_jets experiments/saturn_emergent_jets/analyze.jl run_part2
```

All the options are listed at the top of `saturn_emergent_jets.jl`. Long runs write restart files. `saturn_emergent_jets.pbs`
does the run, the figure and the movie on one V100 on Gadi.
