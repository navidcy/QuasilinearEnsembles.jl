# # Saturn's polar polygons on a Yin-Yang grid
#
# A single, fully nonlinear, single-layer shallow-water simulation of Saturn's high-latitude
# jets on the whole sphere, poles included. There is no splitting into mean and eddies and
# nothing from QuasilinearEnsembles: only Oceananigans. The aim is a starting point that,
# we hope, lets the north polar jet meander into the hexagon (wavenumber 6) and the 60.5°S
# jet into the decagon (wavenumber 10), with no wavenumber imposed.
#
# The setup follows the polar-plane shallow-water runs of Rostami, Zeitlin & Spiga (2017),
# who found a wave-6 on the observed hexagon jet with its polar vortex, and the spheroid
# shallow-water runs of Sánchez-Lavega et al. (2026, Sci. Adv. 12, eaee4251) for the decagon.
#
# Run with, for example,
#
# ```
# julia --project experiments/saturn_yin_yang/saturn.jl              # GPU, 0.25° panels
# SATURN_ARCH=CPU SATURN_NPHI=180 SATURN_STOP_DAYS=1 julia -t 13 --project ...  # quick CPU check at 0.5°
# ```
#
# Environment variables (all optional):
#
# | variable            | default | meaning                                                  |
# |---------------------|---------|----------------------------------------------------------|
# | `SATURN_ARCH`       | `GPU`   | `GPU` or `CPU`                                            |
# | `SATURN_NPHI`       | `360`   | cells in latitude per panel (panel is 3Nφ × Nφ; 360 → 0.25°) |
# | `SATURN_PROFILE`    | `cassini` | `cassini` (observed Cassini ISS profile), `idealised` (five jets) or `file` |
# | `SATURN_PROFILE_FILE` | | with `file`: CSV of planetocentric latitude (°) and u (m/s), e.g. `data/target_*.csv` |
# | `SATURN_EQUATOR_CUTOFF` | `0` | if > 0, remove the wind equatorward of ± this latitude (degrees) |
# | `SATURN_DEPTH_KM`   | `110` (`cassini`, `file`), `50` (`idealised`) | mean layer depth H in km |
# | `SATURN_STOP_DAYS`  | `300`   | run length in Earth days                                  |
# | `SATURN_OUTPUT_DAYS`| `1`     | output interval in Earth days                             |
# | `SATURN_SEED`       | `1234`  | seed of the random initial perturbation                   |
# | `SATURN_OUTPUT`     | `saturn_yin_yang` | output file prefix                             |
# | `SATURN_FREE_SURFACE` | `split` | `split` (split-explicit) or `explicit` free surface      |
# | `SATURN_RELAX_DAYS` | `30`    | time scale of relaxation of u, v toward the initial jets (`Inf`: none) |
# | `SATURN_RELAX_H_DAYS` | `SATURN_RELAX_DAYS` | time scale of relaxation of η toward its balanced initial state (`Inf`: none) |
# | `SATURN_PERTURBATION_M` | `10` | RMS of the random initial perturbation of η in metres (0: none) |
# | `SATURN_TILT_DEG`   | `0`     | angle between Saturn's rotation axis and the grid's axis (degrees) |
# | `SATURN_TILT_LON`   | `0`     | grid longitude toward which Saturn's north pole is tilted (degrees) |

using Oceananigans
using Oceananigans.Units
using Oceananigans.Operators: ζ₃ᶠᶠᶜ, ℑxyᶜᶜᵃ, rotation_angle
using Oceananigans.Grids: λnode, φnode
using Oceananigans.Coriolis: AbstractRotation
using Oceananigans.Architectures: on_architecture
using Oceananigans.MultiRegion: remapped_field, getregion
using Printf
using Random

getenv(name, default) = get(ENV, name, string(default))

use_gpu    = getenv("SATURN_ARCH", "GPU") != "CPU"
Nφ         = parse(Int,     getenv("SATURN_NPHI", 360))
profile    = getenv("SATURN_PROFILE", "cassini")
profile in ("cassini", "idealised", "file") || error("SATURN_PROFILE must be \"cassini\", \"idealised\" or \"file\"; got \"$profile\".")
profile_file = getenv("SATURN_PROFILE_FILE", "")
profile == "file" && !isfile(profile_file) && error("SATURN_PROFILE = file needs SATURN_PROFILE_FILE, a CSV of planetocentric latitude and u; got \"$profile_file\".")
equator_cutoff = parse(Float64, getenv("SATURN_EQUATOR_CUTOFF", 0))
H          = parse(Float64, getenv("SATURN_DEPTH_KM", profile == "idealised" ? 50 : 110)) * kilometers
stop_days  = parse(Float64, getenv("SATURN_STOP_DAYS", 300))
out_days   = parse(Float64, getenv("SATURN_OUTPUT_DAYS", 1))
seed       = parse(Int,     getenv("SATURN_SEED", 1234))
prefix     = getenv("SATURN_OUTPUT", "saturn_yin_yang")
free_surface_kind = getenv("SATURN_FREE_SURFACE", "split") # "split" or "explicit"
relax_days = parse(Float64, getenv("SATURN_RELAX_DAYS", 30))
relax_h_days = parse(Float64, getenv("SATURN_RELAX_H_DAYS", relax_days))
perturbation_rms = parse(Float64, getenv("SATURN_PERTURBATION_M", 10))
tilt       = parse(Float64, getenv("SATURN_TILT_DEG", 0))
tilt_lon   = parse(Float64, getenv("SATURN_TILT_LON", 0))

include("saturn_frame.jl")
const R = saturn_rotation(tilt, tilt_lon) # `nothing` without tilt

# GPU() needs CUDA loaded first.
use_gpu && @eval using CUDA
arch = use_gpu ? GPU() : CPU()

# ## Saturn
#
# We use a sphere with Saturn's mean radius. Latitudes on the sphere are planetocentric, so
# that circles of latitude have about the circumference they have on the oblate planet
# (the hexagon's circumference is ≈ 6 × 14,500 km; on this sphere 75.5°N is 91,600 km
# around). Observed latitudes, which are usually planetographic, are converted below.
#
# * mean radius 58,232 km
# * System III rotation period 10 h 39 min 22.4 s (Sánchez-Lavega et al. 2026)
# * gravity 10.44 m s⁻² (1 bar, equatorial; it is ≈ 12 m s⁻² at the poles)

const saturn_radius = 58232kilometers
const saturn_day    = 10hours + 39minutes + 22.4seconds
const Ω             = 2π / saturn_day
const g             = 10.44

# ## Zonal winds
#
# Two profiles, chosen with `SATURN_PROFILE`:
#
# * `cassini` (default): the observed cloud-level profile of García-Melendo et al. (2011,
#   Icarus 215, 62–74), from five years of Cassini ISS images in the continuum filters
#   (CB2, CB3), as archived by NASA's PDS (García-Melendo et al. 2011, Saturn Zonal Wind
#   bundle, https://doi.org/10.17189/1518962; file `data/contzonal.csv`: planetocentric
#   latitude, planetographic latitude, u, σ_u, number of points). It covers 89.9°S to 82.9°N.
#   We smooth it with a Gaussian of 0.5° in latitude. North of 82.9°N, where the ISS profile
#   has no data, we use the southern profile mirrored (the south polar vortex peaks near
#   150 m s⁻¹ at 88°S; the north polar vortex at 136 ± 6.5 m s⁻¹ at 88.3°N, from Cassini VIMS),
#   blended over 81.5°–82.9°N. Within 1° of each pole u is tapered to zero.
#   With `SATURN_EQUATOR_CUTOFF = φc` the wind is also smoothly removed equatorward of ±φc,
#   which removes the 385 m s⁻¹ equatorial superrotation and lets the time step be ~3× longer.
#
# * `idealised`: five eastward Gaussian jets and polar vortices at their observed peaks, with
#   nothing equatorward of ±50° and no westward jets:
#
#   | feature                 | latitude (PC)   | peak (m s⁻¹) | source |
#   |-------------------------|-----------------|--------------|--------|
#   | north polar vortex      | 88.3°N          | 140          | Cassini VIMS, 136 ± 6.5 at 88.3°N; ~150 (Sayanagi et al. 2018 review) |
#   | hexagon jet             | 75.5°N (78.1°N PG) | 104       | 104 ± 15 (review); 98.7 in Farrell & Ioannou (2017) |
#   | decagon jet             | 55.2°S (60.5°S PG) | 116       | Sánchez-Lavega et al. (2026); FWHM 2.8° ≈ 2700 km |
#   | southern polar jet      | 70.4°S (73.4°S PG) | 87        | 87 ± 12 (review) |
#   | south polar vortex      | 87.5°S          | 150          | ~150 (review) |
#
#   Jets are Gaussian in distance from their axis: σ ≈ 1300 km for the hexagon jet (the
#   Rostami et al. 2017 fit), FWHM 2700 km for the decagon jet, and σ = 1300 km (assumed)
#   for the southern polar jet. The polar vortices are u = U (r/r₀) exp[(1 - r²/r₀²)/2], with
#   r the distance from the pole.
#
# * `file`: any target profile, read from `SATURN_PROFILE_FILE`, a CSV with a header line and
#   columns planetocentric latitude (degrees, increasing, from -90 to 90) and u (m s⁻¹), and
#   interpolated linearly. `make_targets.jl` writes such files, for example Cassini corrected
#   for the eddies' effect on the mean jets, or with a narrower hexagon jet.

include("cassini_profile.jl") # `cassini_wind(φ)`, `smoothstep`, `planetocentric`

gaussian_jet(φ; U, φ₀, σ) = U * exp(-(deg2rad(φ - φ₀) * saturn_radius)^2 / 2σ^2)

function polar_vortex(φ; U, φ₀, pole)
    r  = deg2rad(abs(pole - φ)) * saturn_radius
    r₀ = deg2rad(abs(pole - φ₀)) * saturn_radius
    return U * (r / r₀) * exp((1 - (r / r₀)^2) / 2)
end

const jets = (north_polar_vortex = (; U = 140, φ₀ = 88.3, pole = 90),
              hexagon_jet        = (; U = 104, φ₀ = 75.5,  σ = 1300kilometers),
              decagon_jet        = (; U = 116, φ₀ = planetocentric(-60.5), σ = 2700kilometers / (2sqrt(2log(2)))),
              south_polar_jet    = (; U = 87,  φ₀ = -70.4, σ = 1300kilometers),
              south_polar_vortex = (; U = 150, φ₀ = -87.5, pole = -90))

function idealised_wind(φ)
    j = jets
    return polar_vortex(φ; j.north_polar_vortex...) * (φ > 60) +
           polar_vortex(φ; j.south_polar_vortex...) * (φ < -60) +
           gaussian_jet(φ; j.hexagon_jet...) +
           gaussian_jet(φ; j.decagon_jet...) +
           gaussian_jet(φ; j.south_polar_jet...)
end

equatorial_taper(φ) = equator_cutoff > 0 ? smoothstep((abs(φ) - equator_cutoff + 5) / 5) : 1.0

const file_profile = profile == "file" ?
    let rows = [parse.(Float64, split(line, ',')[1:2]) for line in Iterators.drop(eachline(profile_file), 1)]
        (φ = getindex.(rows, 1), u = getindex.(rows, 2))
    end : nothing

function file_wind(φ)
    φs, us = file_profile.φ, file_profile.u
    i = clamp(searchsortedlast(φs, φ), 1, length(φs) - 1)
    w = clamp((φ - φs[i]) / (φs[i+1] - φs[i]), 0, 1)
    return (1 - w) * us[i] + w * us[i+1]
end

observed_wind(φ) = profile == "cassini" ? cassini_wind(φ) * equatorial_taper(φ) :
                   profile == "file"    ? file_wind(φ) * equatorial_taper(φ) : idealised_wind(φ)

# The wind is tabulated every 0.02°, and the model (including the relaxation, on the GPU)
# interpolates linearly in that table.

const wind_table_φ = range(-90, 90, length = 9001)
const wind_table_u = observed_wind.(wind_table_φ)

@inline function interpolate_table(φ, table, φ₁, Δφ)
    x = (φ - φ₁) / Δφ + 1
    i = clamp(unsafe_trunc(Int, floor(x)), 1, length(table) - 1)
    w = x - i
    return @inbounds (1 - w) * table[i] + w * table[i+1]
end

zonal_wind(φ) = interpolate_table(φ, wind_table_u, first(wind_table_φ), step(wind_table_φ))

const u_max = maximum(abs, wind_table_u)

# ## Balanced free surface
#
# The free surface η is in gradient-wind balance with the zonal wind,
#
# ```math
# \frac{g}{a} \frac{\mathrm{d}η}{\mathrm{d}φ} = - u \left ( f + \frac{u \tan φ}{a} \right ) ,
# ```
#
# integrated from the South Pole with the midpoint rule on a fine table, then interpolated.
# The area-weighted mean of η is removed, so the mean depth is H.

function balanced_free_surface(; n = 36000)
    φᶠ = range(-90, 90, length = n + 1)
    φᶜ = (φᶠ[1:end-1] .+ φᶠ[2:end]) ./ 2
    Δφ = deg2rad(step(φᶠ))
    dηdφ(φ) = (u = zonal_wind(φ); - saturn_radius / g * u * (2Ω * sind(φ) + u * tand(φ) / saturn_radius))
    ηᶠ = [0; cumsum(dηdφ.(φᶜ) .* Δφ)]
    ηᶜ = (ηᶠ[1:end-1] .+ ηᶠ[2:end]) ./ 2
    η̄ = sum(ηᶜ .* cosd.(φᶜ)) / sum(cosd.(φᶜ))
    return φᶠ, ηᶠ .- η̄
end

const φ_table, η_table = balanced_free_surface()

function balanced_η(φ)
    x = (φ - first(φ_table)) / step(φ_table) + 1
    i = clamp(floor(Int, x), 1, length(φ_table) - 1)
    w = x - i
    return (1 - w) * η_table[i] + w * η_table[i+1]
end

# Saturn's jets are almost all eastward (the westward ones reach only about −20 m s⁻¹), so
# in gradient-wind balance the surface falls steeply toward both poles: by about 115 km from
# the equator to the North Pole for the Cassini profile, and by about 38 km from 45° to the
# poles for the idealised one. The layer must be deeper than that. The defaults are
# H = 110 km for the Cassini profile (√(gH) ≈ 1070 m s⁻¹, L_D ≈ 3400 km at 75.5°N, close to
# the R_d ≈ 3200 km of Rostami et al. 2017) and H = 50 km for the idealised profile
# (L_D ≈ 2300 km at 75.5°N). The thinner layers of Sánchez-Lavega et al. (2026), 5–50 km,
# are only possible for a single jet, not for Saturn's whole profile in one layer.

let h_min = H + minimum(η_table)
    h_min > 0.2H || error("The layer is too thin: minimum depth $(h_min / 1e3) km for H = $(H / 1e3) km.")
    c = sqrt(g * H)
    @info @sprintf("H = %.1f km, minimum depth %.1f km, √(gH) = %.0f m/s, L_D = %.0f km at 75.5°N and %.0f km at 55.2°S",
                   H / 1e3, h_min / 1e3, c, c / (2Ω * sind(75.5)) / 1e3, c / (2Ω * sind(55.2)) / 1e3)
end

# ## Perturbation
#
# No wavenumber is imposed. The free surface is perturbed by a sum of zonal wavenumbers
# m = 1 to 32 with random phases, equal amplitudes and an RMS of 10 m, with different phases in
# each hemisphere, tapered to zero at the poles (and, for the idealised profile, equatorward
# of 45°, where it has no jets). That is ~10⁻³ of the jumps in η across the jets.

const m_max = 32
const phases = 2π .* rand(Xoshiro(seed), m_max, 2)

function perturbation(λ, φ; amplitude = perturbation_rms)
    hemisphere = φ > 0 ? 1 : 2
    taper = profile == "idealised" ? sind(clamp(abs(φ) - 45, 0, 45) * 2)^2 : smoothstep((90 - abs(φ)) / 5)
    waves = sum(cos(m * deg2rad(λ) + phases[m, hemisphere]) for m in 1:m_max)
    return amplitude * sqrt(2 / m_max) * taper * waves
end

# ## The model
#
# A single layer of fluid, as in the Yin-Yang example of Oceananigans: a
# `HydrostaticFreeSurfaceModel` with one layer, no buoyancy and a `MutableVerticalDiscretization`
# (z⋆), so the depth is H + η and the equations are the nonlinear shallow-water equations. Like Rostami et al. (2017) we add no explicit viscosity:
# the upwinding of `WENOVectorInvariant` removes enstrophy at the grid scale.

# ## Time step and free surface
#
# The smallest cells are on the panels' edges at ±45° panel latitude. Gravity waves travel at
# √(gH), 720–1070 m s⁻¹, several times faster than the fastest wind U_max (150 m s⁻¹ at high
# latitudes; 385 m s⁻¹ with the equatorial jet). We allow 20 m s⁻¹ more for the eddies.
#
# * With an `ExplicitFreeSurface` (as in the Oceananigans Yin-Yang example) the whole model
#   steps at the gravity-wave limit: waves plus wind cross 0.3 of the smallest cell per step.
# * With a `SplitExplicitFreeSurface` (the default here; the Double Drake case of the same
#   example uses it on a Yin-Yang grid) only the free surface and the depth-integrated
#   velocity are substepped at the gravity-wave limit, and the expensive WENO advection
#   steps with the wind: the fastest wind crosses 0.3 of the smallest cell.
#   The barotropic substeps span 2Δt, with a CFL of 0.7.

Δφ = 90 / Nφ # approximate panel spacing in degrees
Δx_min = saturn_radius * deg2rad(Δφ) * cosd(47)
c = sqrt(g * H)

if free_surface_kind == "explicit"
    Δt = 0.3 * Δx_min / (c + u_max + 20)
    free_surface = ExplicitFreeSurface(gravitational_acceleration = g)
elseif free_surface_kind == "split"
    Δt = 0.3 * Δx_min / (u_max + 20)
    substeps = ceil(Int, 2Δt * c / (0.7 * Δx_min))
    free_surface = SplitExplicitFreeSurface(; substeps, gravitational_acceleration = g, extend_halos = false)
else
    error("SATURN_FREE_SURFACE must be \"split\" or \"explicit\"; got \"$free_surface_kind\".")
end

grid = YinYangGrid(arch; size = (3Nφ, Nφ, 1), halo = (5, 5, 3), radius = saturn_radius,
                   z = MutableVerticalDiscretization((-H, 0)))

# ## Relaxation toward the observed jets
#
# u and v are relaxed toward the initial, purely zonal wind on a time scale of
# `SATURN_RELAX_DAYS` (30 days by default). This maintains the observed jets against their
# own instabilities, standing in for whatever maintains them on Saturn. It also damps the
# waves at the same rate, so it is kept weak: the jets' instabilities grow in days. Each panel
# stores velocities in its own basis, rotated by θ from the geographic basis, so the eastward
# target wind U is rotated into it, as for the wind stress in Oceananigans' Double Drake example.
#
# The free surface η, and with it the layer depth h = H + η, is relaxed toward the η̄(φ) that is
# in gradient-wind balance with the target wind, on its own time scale `SATURN_RELAX_H_DAYS`
# (by default the same as for the wind). The target (ū, η̄) is then a balanced pair, so the
# relaxation does not pull the wind against the pressure gradient. Relaxing η is a mass source
# and sink, like a radiative relaxation of the thickness; η̄ has zero area mean, so the net
# source is small, and the conservation fixer removes any drift of the total volume.
# `HydrostaticFreeSurfaceModel` takes a forcing on η with both the explicit and the
# split-explicit free surface (it enters the barotropic substeps and the z⋆ grid velocity).

# With a tilted axis the target wind blows toward Saturn's east, at an angle α to the grid's
# east, so the angle from the panel's basis is θ + α (see `saturn_frame.jl`).

@inline function u_relaxation(i, j, k, grid, clock, fields, p)
    λ = λnode(i, j, k, grid, Face(), Center(), Center())
    φ = φnode(i, j, k, grid, Face(), Center(), Center())
    _, φs, α = saturn_coordinates(λ, φ, p.rotation)
    θ = rotation_angle(i, j, grid, Face(), Center())
    U = interpolate_table(φs, p.table, p.φ₁, p.Δφ)
    return @inbounds - p.rate * (fields.u[i, j, k] - U * cos(θ + α))
end

@inline function v_relaxation(i, j, k, grid, clock, fields, p)
    λ = λnode(i, j, k, grid, Center(), Face(), Center())
    φ = φnode(i, j, k, grid, Center(), Face(), Center())
    _, φs, α = saturn_coordinates(λ, φ, p.rotation)
    θ = rotation_angle(i, j, grid, Center(), Face())
    U = interpolate_table(φs, p.table, p.φ₁, p.Δφ)
    return @inbounds - p.rate * (fields.v[i, j, k] - U * sin(θ + α))
end

@inline function η_relaxation(i, j, k, grid, clock, fields, p)
    λ = λnode(i, j, k, grid, Center(), Center(), Center())
    φ = φnode(i, j, k, grid, Center(), Center(), Center())
    φs = saturn_coordinates(λ, φ, p.rotation)[2]
    η̄ = interpolate_table(φs, p.table, p.φ₁, p.Δφ)
    return @inbounds - p.rate * (fields.η[i, j, grid.Nz + 1] - η̄)
end

η_relaxation_parameters = (rate = 1 / (relax_h_days * days),
                           table = on_architecture(arch, η_table),
                           φ₁ = first(φ_table),
                           Δφ = step(φ_table),
                           rotation = R)

relaxation_parameters = (rate = 1 / (relax_days * days),
                         table = on_architecture(arch, wind_table_u),
                         φ₁ = first(wind_table_φ),
                         Δφ = step(wind_table_φ),
                         rotation = R)

wind_forcing = isfinite(relax_days) ?
    (u = Forcing(u_relaxation; discrete_form = true, parameters = relaxation_parameters),
     v = Forcing(v_relaxation; discrete_form = true, parameters = relaxation_parameters)) :
    NamedTuple()

thickness_forcing = isfinite(relax_h_days) ?
    (; η = Forcing(η_relaxation; discrete_form = true, parameters = η_relaxation_parameters)) :
    NamedTuple()

forcing = merge(wind_forcing, thickness_forcing)

# ## Tilted rotation axis
#
# With `SATURN_TILT_DEG` > 0 Saturn's axis is tilted away from the grid's. The Coriolis
# parameter is then f = 2Ω sin φₛ, with φₛ Saturn's latitude, on the same enstrophy-conserving
# stencil as `HydrostaticSphericalCoriolis`, which is used without tilt.

struct TiltedSphericalCoriolis{S, FT, P} <: AbstractRotation{S}
    rotation_rate :: FT
    scheme :: S
    rotation :: P
end

@inline function sin_saturn_latitude(i, j, k, grid, ℓx, ℓy, R)
    λ = λnode(i, j, k, grid, ℓx, ℓy, Center())
    φ = φnode(i, j, k, grid, ℓx, ℓy, Center())
    return R[7] * cosd(φ) * cosd(λ) + R[8] * cosd(φ) * sind(λ) + R[9] * sind(φ)
end

@inline Oceananigans.Coriolis.fᶠᶠᵃ(i, j, k, grid, c::TiltedSphericalCoriolis) =
    2 * c.rotation_rate * sin_saturn_latitude(i, j, k, grid, Face(), Face(), c.rotation)

@inline Oceananigans.Coriolis.fᶜᶜᵃ(i, j, k, grid, c::TiltedSphericalCoriolis) =
    2 * c.rotation_rate * sin_saturn_latitude(i, j, k, grid, Center(), Center(), c.rotation)

coriolis = isnothing(R) ? HydrostaticSphericalCoriolis(rotation_rate = Ω) :
                          TiltedSphericalCoriolis(Ω, Oceananigans.Advection.EnstrophyConserving(), R)

model = HydrostaticFreeSurfaceModel(grid; buoyancy = nothing, tracers = (),
                                    coriolis,
                                    free_surface,
                                    momentum_advection = WENOVectorInvariant(order = 5),
                                    forcing,
                                    timestepper = :SplitRungeKutta3)

# `set!` takes the velocity's components toward the grid's east and north and rotates them
# into each panel's basis. The jets blow toward Saturn's east, at an angle α to the grid's.

function initial_u(λ, φ, z)
    _, φs, α = saturn_coordinates(λ, φ, R)
    return zonal_wind(φs) * cos(α)
end

function initial_v(λ, φ, z)
    _, φs, α = saturn_coordinates(λ, φ, R)
    return zonal_wind(φs) * sin(α)
end

function initial_η(λ, φ, z)
    λs, φs, _ = saturn_coordinates(λ, φ, R)
    return balanced_η(φs) + perturbation(λs, φs)
end

if isnothing(R)
    set!(model, u = (λ, φ, z) -> zonal_wind(φ),
                η = (λ, φ, z) -> balanced_η(φ) + perturbation(λ, φ))
else
    set!(model, u = initial_u, v = initial_v, η = initial_η)
end

simulation = Simulation(model; Δt, stop_time = stop_days * days)
add_conservation_fixer!(simulation)

wall_clock = Ref(time_ns())

function progress(sim)
    u, v, w = sim.model.velocities
    elapsed = 1e-9 * (time_ns() - wall_clock[])
    wall_clock[] = time_ns()
    @info @sprintf("iter %d, t = %s (%.1f Saturn days), Δt = %.1f s, max|u| = %.1f m/s, max|v| = %.1f m/s, wall %s",
                   iteration(sim), prettytime(sim), time(sim) / saturn_day, sim.Δt,
                   maximum(abs, u), maximum(abs, v), prettytime(elapsed))
    return nothing
end

add_callback!(simulation, progress, IterationInterval(max(1, round(Int, 1day / Δt))))

# ## Output
#
# We save relative vorticity, η and the eastward and northward velocity, remapped onto a
# global latitude-longitude grid at the panels' spacing, which makes zonal Fourier
# analysis along circles of latitude straightforward (see `analyze.jl`). The latitude-longitude
# grid is the grid's frame; with a tilt, `analyze.jl` and `animate.jl` resample it onto
# Saturn's frame, using the tilt saved in the file.

@inline ζᶜᶜᶜ(i, j, k, grid, u, v) = ℑxyᶜᶜᵃ(i, j, k, grid, ζ₃ᶠᶠᶜ, u, v)

u, v, w = model.velocities
ζ = Field(KernelFunctionOperation{Center, Center, Center}(ζᶜᶜᶜ, grid, u, v))

# η lives on the top face. The remapping wants a field at cell centers, so we copy η into one
# after every time step (a cheap two-dimensional copy).
η = model.free_surface.displacement
ηᶜ = CenterField(grid)

function copy_free_surface!(sim)
    for r in 1:2
        interior(getregion(ηᶜ, r)) .= interior(getregion(η, r))
    end
    return nothing
end

copy_free_surface!(simulation)
add_callback!(simulation, copy_free_surface!, IterationInterval(1))

ζ_ll = remapped_field(ζ)
η_ll = remapped_field(ηᶜ)
u_ll, v_ll = remapped_field((u, v))

outputs = (; ζ = ζ_ll, η = η_ll, u = u_ll, v = v_ll)

simulation.output_writers[:fields] = JLD2Writer(model, outputs;
                                                filename = prefix * ".jld2",
                                                schedule = TimeInterval(out_days * days),
                                                overwrite_files = true,
                                                init = (file, model) -> (file["saturn_tilt"] = tilt;
                                                                         file["saturn_tilt_longitude"] = tilt_lon))

@info @sprintf("%s profile (max |u| %.0f m/s), Yin-Yang panels %d × %d (%.2f°), %s free surface, Δt = %.1f s, axis tilt %.0f° toward %.0f°E, perturbation %.0f m, relaxation %s, running for %s",
               profile, u_max, 3Nφ, Nφ, Δφ, free_surface_kind, Δt, tilt, tilt_lon, perturbation_rms,
               (isfinite(relax_days) ? @sprintf("u, v over %.0f days", relax_days) : "u, v off") * ", " *
               (isfinite(relax_h_days) ? @sprintf("η over %.0f days", relax_h_days) : "η off"),
               prettytime(stop_days * days))

run!(simulation)
