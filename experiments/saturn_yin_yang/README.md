# Saturn's polar polygons on a Yin-Yang grid

A single, fully nonlinear simulation of Saturn's high-latitude jets on the whole sphere,
in plain Oceananigans: no mean/eddy split and nothing from `QuasilinearEnsembles`. It is a
starting point. The hope is that the north polar jet meanders into the hexagon
(wavenumber 6) and the jet at 60.5°S planetographic into the decagon (wavenumber 10),
without any wavenumber being imposed.

## Model

- **Equations.** Single-layer rotating shallow water. This is a one-layer
  `HydrostaticFreeSurfaceModel` with a `MutableVerticalDiscretization` (z⋆, so the depth is
  H + η), as in Oceananigans' Yin-Yang example, with a split-explicit free surface.
- **Grid.** `YinYangGrid` with Saturn's mean radius (58,232 km) and planetocentric
  latitudes. By default each panel has 1080 × 360 cells, a spacing of 0.25° (≈ 250 km).
- **Rotation and gravity.** The System III period is 10 h 39 min 22.4 s, and g = 10.44 m s⁻².
- **Depth.** The mean depth is H = 110 km for the Cassini profile. That gives
  √(gH) ≈ 1,070 m s⁻¹, with L_D ≈ 3,400 km at 75.5°N and ≈ 4,000 km at 55°S. See below for why
  it has to be this deep.
- **Dissipation.** There is no explicit viscosity. As in Rostami et al. (2017), the only
  dissipation is numerical, here from the upwinding of `WENOVectorInvariant(order = 5)`.
- **Initial state.** Zonal winds in gradient-wind balance with η (profiles below), plus a
  10 m RMS perturbation of η. The perturbation is a sum of zonal wavenumbers 1–32 with random
  phases.
- **Forcing.** u and v are relaxed back toward the initial (observed) jets on a 30-day time
  scale (`SATURN_RELAX_DAYS`; `Inf` turns it off). That keeps the jets from being eroded by
  their instabilities, which grow in days. The relaxation acts on the full velocity, so it
  also damps the waves at that weak rate. Wavenumbers are selected spontaneously, from the
  random initial perturbation. The free surface η (the layer thickness) is relaxed toward the
  η̄ in balance with those jets, by default on the same time scale (`SATURN_RELAX_H_DAYS`), so
  that the target is a balanced pair.

**Wind profile (`SATURN_PROFILE`).**

- **`cassini` (default).** The observed cloud-level profile from five years of Cassini ISS
  images (García-Melendo et al. 2011, Icarus 215, 62–74). It is archived in NASA's PDS as
  [doi:10.17189/1518962](https://doi.org/10.17189/1518962) and copied here as
  `data/contzonal.csv`.
  - The profile is smoothed over 0.5° of latitude.
  - North of 82.9°N, which the ISS profile does not cover, the southern polar profile is
    mirrored.
  - The wind is tapered to zero at the poles.
  - The equatorial superrotation (385 m s⁻¹) is included. `SATURN_EQUATOR_CUTOFF = 25`
    removes it and allows a time step about 3× longer.
- **`idealised`.** Five eastward jets and polar vortices at their observed peaks:

  | feature | latitude (planetocentric) | peak (m s⁻¹) | width | source |
  |---|---|---|---|---|
  | north polar vortex | 88.3°N | 140 | peak 1.7° from the pole | 136 ± 6.5 (Cassini VIMS) to ~150 (Sayanagi et al. 2018 review) |
  | hexagon jet | 75.5°N (78.1°N PG) | 104 | σ = 1,300 km | 104 ± 15 (review); width of the Rostami et al. 2017 fit |
  | decagon jet | 55.2°S (60.5°S PG) | 116 | FWHM 2,700 km | Sánchez-Lavega et al. 2026 |
  | southern polar jet | 70.4°S (73.4°S PG) | 87 | σ = 1,300 km (assumed) | 87 ± 12 (review) |
  | south polar vortex | 87.5°S | 150 | peak 2.5° from the pole | ~150 (review) |

## Target profiles from a file

The Cassini profile is the observed, equilibrated wind, eddies included; relaxing toward it gives
a mean jet weaker and wider than Cassini's. With `SATURN_PROFILE=file` and
`SATURN_PROFILE_FILE=data/target_….csv` (planetocentric latitude, u) the model relaxes toward
any other profile, with η̄ rebalanced to it. `make_targets.jl` writes:

- `data/target_eddy_corrected.csv`: Cassini + (Cassini − ū), ū the mean over days 950–1000 of
  the 1,000-day run with u, v and η relaxed over 10 days; the correction is smoothed over 0.75°
  and applied poleward of ~25°. Hexagon jet 89.6 m s⁻¹, FWHM 2,660 km (Cassini: 81.6, 2,850 km).
- `data/target_narrow_hexagon.csv`: the hexagon jet 30% narrower (FWHM 2,000 km), same peak.
- `data/target_mj2015_hexagon.csv`: the hexagon jet replaced by the Gaussian jet of
  Morales-Juberías et al. (2015), 125 m s⁻¹ with peak curvature 10⁻¹⁰ m⁻¹ s⁻¹ (FWHM 2,630 km).
- `data/target_observed_npv.csv`: the observed north polar vortex (zonal mean of the Antuñano et
  al. 2015 wind maps, peak 139 m s⁻¹ at 88.6°N) in place of the mirrored southern one north of
  82.5°N; `data/target_strong_npv.csv`: the same 30% stronger (181 m s⁻¹).

It also checks the layer depth (minimum 30–34 km for all at H = 110 km) and gives the
fastest-growing m of the linear problem (`LinearStability`): north m = 10 for all but the narrow
jet (13); south m = 17 for all. The polar vortex does not change the hexagon jet's linear m.

## Tilting the axis: is a pattern a grid imprint?

The Yin-Yang grid has its own axis, and near the poles its panels and their overlap have a
four-fold structure that can seed m = 4. With `SATURN_TILT_DEG` > 0 Saturn's axis is tilted away
from the grid's (`saturn_frame.jl`): the Coriolis parameter is 2Ω sin φₛ with φₛ Saturn's
latitude, and the jets, η̄, the perturbation and the relaxation targets all follow Saturn's
latitude and longitude. The output is still on the grid's latitude-longitude grid, with the tilt
saved in the file; `analyze.jl` and `animate.jl` resample it onto Saturn's frame. A pattern that
survives the tilt is not a grid imprint. A tilt of 40° toward 30°E puts Saturn's north pole at
the grid's (30°E, 50°N), on the Yin panel near its edge, and its south pole on the Yang panel,
away from both panels' points of symmetry.

Checks at 0.5°: with no tilt the run is identical, bit for bit, to the code without the option.
With a tilt of 40° and no perturbation or relaxation, the balanced jets stay as steady as without
tilt over 2 days (RMS change of the eastward wind 0.43 m s⁻¹, against 0.24 m s⁻¹ untilted).

## Choices that need your judgement

- **H (or L_D) is the main knob.** Saturn's jets are almost all eastward; its westward jets
  reach only about −20 m s⁻¹. In gradient-wind balance with one layer, the surface therefore
  falls steeply toward both poles:
  - for the Cassini profile, about 115 km from the equator to the North Pole, so the default
    is H = 110 km (L_D ≈ 3,400 km at 75.5°N, close to the R_d ≈ 3,200 km of Rostami et al.
    2017);
  - for the idealised profile, about 38 km, so the default is H = 50 km.

  A single layer cannot reach the H = 12.5 km (L_D ≈ 1,330 km) of Sánchez-Lavega et al.
  (2026) with Saturn's whole profile. That needs one jet alone, or more layers. Set
  `SATURN_DEPTH_KM` to explore. The script stops if the layer gets thinner than 0.2 H.
- **The north polar cap is not observed in the Cassini ISS profile.** North of 82.9°N it is
  the mirror of the south.
- **Jet maintenance.** The relaxation is a crude stand-in for whatever maintains the jets.
  Farrell and Ioannou (2017) instead maintain the jet with stochastic forcing, which is the
  SSD route.

## Running

```sh
# GPU at 0.25° (the default). The environment needs CUDA.
julia --project=experiments/saturn_yin_yang -e 'using Pkg; Pkg.instantiate()'
julia --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/saturn.jl

# A quick check on CPU at 0.5° (coarser grids imprint wavenumbers 4, 8, 12 on the polar jets)
SATURN_ARCH=CPU SATURN_NPHI=180 SATURN_STOP_DAYS=1 julia -t 13 --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/saturn.jl

# Figures: polar PV maps, zonal-mean wind, and the time–wavenumber power of η near each jet
julia --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/analyze.jl saturn_yin_yang.jld2

# Animation: vorticity on the sphere, camera from the (labelled) north pole to the south pole
julia -t 8 --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/animate.jl saturn_yin_yang.jld2
```

On Gadi, `saturn.pbs` runs the simulation on one V100, then the analysis and the animation.

The other environment variables are listed at the top of `saturn.jl`:

- `SATURN_PROFILE`: `cassini` or `idealised`
- `SATURN_EQUATOR_CUTOFF`: remove the wind equatorward of this latitude
- `SATURN_NPHI`: cells per panel in latitude
- `SATURN_DEPTH_KM`: the mean depth H
- `SATURN_STOP_DAYS`
- `SATURN_OUTPUT_DAYS`
- `SATURN_SEED`
- `SATURN_FREE_SURFACE`: `split` or `explicit`
- `SATURN_RELAX_DAYS`: relaxation time scale of u, v toward the initial jets (`Inf`: none)
- `SATURN_RELAX_H_DAYS`: relaxation time scale of η toward its balanced η̄ (default: `SATURN_RELAX_DAYS`; `Inf`: none)
- `SATURN_PERTURBATION_M`: RMS of the random initial perturbation of η in metres (default 10; 0: none)
- `SATURN_TILT_DEG`, `SATURN_TILT_LON`: tilt Saturn's rotation axis by this angle away from the grid's axis,
  toward this grid longitude (default 0: no tilt)
- `SATURN_OUTPUT`

The output is ζ, η, u and v, remapped every output interval onto a global latitude-longitude
grid at the panels' spacing.

The free surface is split-explicit by default (`SATURN_FREE_SURFACE=split`). Only the
free surface is substepped at the gravity-wave limit, and the time step is set by the
150 m s⁻¹ wind: about 350 s at 0.25°, with 5 substeps. On CPU at 1.25°, this is 5× faster
than the explicit free surface used in the Oceananigans Yin-Yang example
(`SATURN_FREE_SURFACE=explicit`, Δt ≈ 60 s at 0.25°): 3.7 s versus 18 s of wall time per
simulated day. After 10 days, the zonal-mean wind of the two differs by under 2 m s⁻¹.
