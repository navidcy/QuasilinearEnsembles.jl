# Saturn's polar polygons on a Yin-Yang grid

A single, fully nonlinear simulation of Saturn's high-latitude jets on the whole sphere,
in plain Oceananigans: no mean/eddy split and nothing from `QuasilinearEnsembles`. It is a
starting point. The hope is that the north polar jet meanders into the hexagon
(wavenumber 6) and the jet at 60.5°S planetographic into the decagon (wavenumber 10),
without any wavenumber being imposed.

## Model

- **Equations.** Single-layer rotating shallow water. This is a one-layer
  `HydrostaticFreeSurfaceModel` with a `MutableVerticalDiscretization` and an explicit
  free surface, as in Oceananigans' Yin-Yang example.
- **Grid.** `YinYangGrid` with Saturn's mean radius (58,232 km) and planetocentric
  latitudes. By default each panel has 1080 × 360 cells, a spacing of 0.25° (≈ 250 km).
- **Rotation and gravity.** The System III period is 10 h 39 min 22.4 s, and g = 10.44 m s⁻².
- **Depth.** The mean depth is H = 50 km. That gives √(gH) ≈ 720 m s⁻¹, with
  L_D ≈ 2,300 km at 75.5°N and ≈ 2,700 km at 55°S.
- **Dissipation.** There is no explicit viscosity. As in Rostami et al. (2017), the only
  dissipation is numerical, here from the upwinding of `WENOVectorInvariant(order = 5)`.
- **Initial state.** Zonal winds in gradient-wind balance with η (table below), plus a
  10 m RMS perturbation of η. The perturbation is a sum of zonal wavenumbers 1–32 with random
  phases, poleward of 45° in each hemisphere.
- **Forcing.** None. This is an initial-value problem: the jets are left to go unstable and
  equilibrate.

| feature | latitude (planetocentric) | peak (m s⁻¹) | width | source |
|---|---|---|---|---|
| north polar vortex | 88.3°N | 140 | peak 1.7° from the pole | 136 ± 6.5 (Cassini VIMS) to ~150 (Sayanagi et al. 2018 review) |
| hexagon jet | 75.5°N (78.1°N PG) | 104 | σ = 1,300 km | 104 ± 15 (review); width of the Rostami et al. 2017 fit |
| decagon jet | 55.2°S (60.5°S PG) | 116 | FWHM 2,700 km | Sánchez-Lavega et al. 2026 |
| southern polar jet | 70.4°S (73.4°S PG) | 87 | σ = 1,300 km (assumed) | 87 ± 12 (review) |
| south polar vortex | 87.5°S | 150 | peak 2.5° from the pole | ~150 (review) |

## Choices that need your judgement

- **H (or L_D) is the main knob.** All the jets are eastward and none of the westward jets
  between them is included, so η falls by about 38 km from the equator to the poles. A layer
  much thinner than about 45 km dries out. That rules out the H = 12.5 km (L_D ≈ 1,330 km) of
  Sánchez-Lavega et al. (2026). Rostami et al. (2017) got wave 6 with R_d ≈ 2,400 to 3,200 km
  (H ≈ 60 to 100 km here). Set `SATURN_DEPTH_KM` to explore. The script stops if the layer
  gets thinner than 0.2 H.
- **The wind profile is partial.** The jets equatorward of 60.5°S PG (48°S and 32°S PG), the
  northern mid-latitude jets, the westward jets and the equatorial superrotation are left
  out. The next step is to replace `zonal_wind` with an observed Cassini or HST profile.
- **No forcing or drag.** The jets will be eroded by their instabilities. Farrell and Ioannou
  (2017) instead maintain the jet with stochastic forcing. That can be added later as a
  `Forcing` on u and v.

## Running

```sh
# GPU at 0.25° (the default). The environment needs CUDA.
julia --project=experiments/saturn_yin_yang -e 'using Pkg; Pkg.instantiate()'
julia --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/saturn.jl

# A quick check on CPU at 1.9°
SATURN_ARCH=CPU SATURN_NPHI=48 SATURN_STOP_DAYS=1 julia --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/saturn.jl

# Figures: polar PV maps, zonal-mean wind, and the time–wavenumber power of η near each jet
julia --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/analyze.jl saturn_yin_yang.jld2

# Animation: vorticity on the sphere, camera from the (labelled) north pole to the south pole
julia -t 8 --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/animate.jl saturn_yin_yang.jld2
```

On Gadi, `saturn.pbs` runs the simulation on one V100, then the analysis and the animation.

The other environment variables are listed at the top of `saturn.jl`:

- `SATURN_NPHI`: cells per panel in latitude
- `SATURN_DEPTH_KM`: the mean depth H
- `SATURN_STOP_DAYS`
- `SATURN_OUTPUT_DAYS`
- `SATURN_SEED`
- `SATURN_FREE_SURFACE`: `split` or `explicit`
- `SATURN_OUTPUT`

The output is ζ, η, u and v, remapped every output interval onto a global latitude-longitude
grid at the panels' spacing.

The free surface is split-explicit by default (`SATURN_FREE_SURFACE=split`). Only the
free surface is substepped at the gravity-wave limit, and the time step is set by the
150 m s⁻¹ wind: about 350 s at 0.25°, with 5 substeps. On CPU at 1.25°, this is 5× faster
than the explicit free surface used in the Oceananigans Yin-Yang example
(`SATURN_FREE_SURFACE=explicit`, Δt ≈ 60 s at 0.25°): 3.7 s versus 18 s of wall time per
simulated day. After 10 days, the zonal-mean wind of the two differs by under 2 m s⁻¹.
