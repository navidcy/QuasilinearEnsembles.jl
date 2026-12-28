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
  98.7 m s⁻¹. So weaker polar jets than Saturn's are expected here. A larger β in the lower layer is the next step.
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
instability of large scales does. The first cases, at 3,700 km, are a little above the first range. ℓ = 120 (3,050 km) is at its edge, and is
the smallest scale that 0.25° can carry with 12 cells per wavelength. The middle of the range, ℓ = 150, needs 1/6°.

For the power, what is measured is the rate at which eddies feed the jets at cloud level: 3.3 × 10⁻⁵ W kg⁻¹ in the southern hemisphere
([Del Genio et al. 2007](https://doi.org/10.1016/j.icarus.2007.02.013) (not read in full)), and 4 × 10⁻⁵ to 1.4 × 10⁻⁴ W kg⁻¹ poleward of 66° (Read et al. 2022).
The stirring power should be of that order in the upper layer. If the jets are deep, the average over depth is much smaller: the climate model of Cabanes et
al. (2020) passes only 2 × 10⁻⁶ W kg⁻¹ upscale.

## Runs to a steady state

The first cases stop at 2,000 days, and with an undamped zonal mean nothing guarantees that the jets settle. In these, the
stirring is exactly isotropic (`SATURN_STIR_ZONAL=true`), and all winds and the buoyancy of the eddies are damped at one slow rate, so
the total energy has to level off within a few damping times.

| case | stirring | damping | length | question |
|---|---|---|---|---|
| iso120 | ℓ = 120 (3,050 km), 10⁻⁴ W kg⁻¹ | 400 days | 3,000 days | which jets does small-scale stirring settle on? |
| iso60 | ℓ = 60 (6,100 km), 10⁻⁴ W kg⁻¹ | 400 days | 3,000 days | does it matter if the stirring is at the scale of baroclinic eddies? |
| iso120_weak | ℓ = 120, 3 × 10⁻⁵ W kg⁻¹ | 1,000 days | 5,000 days, in two parts | the measured power, and jets that are freer |
| iso150 | ℓ = 150 (2,400 km) at 1/6°, 10⁻⁴ W kg⁻¹ | 400 days | 3,000 days, in parts | only if iso120 settles and differs from iso60 |

If all the energy went upscale and none were lost to the grid or to buoyancy, the root-mean-square wind √(ε/μ), with ε the power averaged over both layers and μ the damping
rate, would be 42 m s⁻¹ with 400 days and 36 m s⁻¹ in iso120_weak. The coarse run below, also with 12 cells per
wavelength, keeps at least half of the input in kinetic energy.

A run counts as settled when the energies of the jets and of the eddies, which `analyze.jl` prints for ten successive parts of the
run, show no trend over the last three, and the jets keep their latitudes.

## Checked

- **Stirring:** on a coarse grid 98% of the energy of the first kicks is in the flow after they are added. Without telling the free surface,
  half of a kick is lost.
- **Damping:** jets 45° of latitude apart lose 3 × 10⁻⁵ of their energy in 9 days, while an m = 6 buoyancy wave decays at exactly the set rate.
- **Restart:** a coarse run continued from its restart file goes on with the same energy.
- **Isotropy:** with m = 0 kept, 400 draws at ℓ = 20 have the same variance eastward and northward in every 20° band of latitude,
  within 4%, and no correlation between the two.
- **GPU:** 10 days at 0.25° on one V100 took 32 s per simulated day.

Not checked: no run has reached equilibrium.

## Results so far

One coarse run on CPU: 1°, stirring at ℓ = 30 with 10⁻⁴ W kg⁻¹, everything damped over 200 days. Jets form from rest
and are still strengthening at day 216. Over days 166 to 216:

- An eastward jet of 21 m s⁻¹ at the equator in the upper layer, with westward flow below it.
- Westward flow of up to about 20 m s⁻¹ around 70° in both hemispheres, the same in both layers. Saturn's jets there are eastward.
- Weak eastward jets of 2 to 7 m s⁻¹ in between. The eddies hold about seven times the jets' energy, and no single wave dominates.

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
