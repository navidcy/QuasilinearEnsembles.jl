# # Saturn's hexagon in a two-layer model
#
# A nonlinear simulation of an eastward jet at 78.3°N (planetographic) over a prescribed deep
# wind, with two z-levels in Oceananigans' `HydrostaticFreeSurfaceModel`. It asks whether two
# layers are enough for the steady, almost stationary wavenumber-6 meander that
# Morales-Juberías et al. (2015, ApJL 806, L18; "MJ15") found with 20 layers.
# See README.md for the reasoning, the parameters and the results.
#
# With `SATURN_WINDS=cassini` it instead covers the whole sphere, with Saturn's observed winds,
# both polar vortices included, over a deep wind that is a fraction of them at high latitudes. The question is then
# whether the hexagon (75.5°N planetocentric) and the decagon (55.2°S) persist together.
#
# ```
# julia -t 4 --project=experiments/saturn_two_layer experiments/saturn_two_layer/saturn_two_layer.jl
# ```
#
# | variable              | default   | meaning                                                     |
# |-----------------------|-----------|-------------------------------------------------------------|
# | `SATURN_ARCH`         | `CPU`     | `GPU` or `CPU`                                               |
# | `SATURN_WINDS`        | `mj15`    | `mj15` (one jet) or `cassini` (the observed winds, on `yinyang`) |
# | `SATURN_DEEP_FRACTION` | `1`      | for `cassini`: deep wind over cloud-level wind poleward of 50°; `0` is no deep wind there |
# | `SATURN_DEEP_JET_FRACTION` | `1`  | for `cassini`: the same under the hexagon jet only (71°–79°N), on top of the above |
# | `SATURN_PROFILE_FILE` |           | for `cassini`: another wind, from a CSV file of planetocentric latitude (-90 to 90) and u |
# | `SATURN_GRID`         | `channel` | `channel` (67.3°–87.3°N, as MJ15) or `yinyang` (whole sphere; always for `cassini`) |
# | `SATURN_NLAMBDA`, `SATURN_NPHI` | `256`, `64` | channel cells in longitude and latitude (0.31°)  |
# | `SATURN_NPHI`         | `360`     | for `yinyang`: cells per panel in latitude (0.25°)           |
# | `SATURN_SERIES`       | `3`       | MJ15's jet: `1` deep, `2` zero deep wind, `3` westward deep wind |
# | `SATURN_JET_SPEED`    | by series | U₀ (m s⁻¹)                                                   |
# | `SATURN_JET_CURVATURE`| by series | b (10⁻¹¹ m⁻¹ s⁻¹)                                            |
# | `SATURN_LD_KM`        | `1100`; `1600` for `cassini` | deformation radius of the upper layer at the (hexagon) jet (km) |
# | `SATURN_THICKNESS_RATIO` | `0.01` | h₁/h₂, upper over lower layer thickness                      |
# | `SATURN_DEEP_DAYS`    | `1`       | relaxation time of the lower layer to its wind (`Inf`: free) |
# | `SATURN_RELAX_DAYS`   | `Inf`     | relaxation time of the upper layer to its jet                |
# | `SATURN_RELAX_H_DAYS` | as `SATURN_RELAX_DAYS` | relaxation time of the layer thickness (`Inf`: winds only) |
# | `SATURN_RELAX`        | `mean`    | relax the zonal `mean` (channel only) or the `full` fields |
# | `SATURN_NOISE`        | `0.01`    | perturbation, as a fraction of the jet's pressure drop       |
# | `SATURN_SEED`         | `1234`    | seed of the perturbation's phases                            |
# | `SATURN_STOP_DAYS`    | `500`     | run length (days)                                            |
# | `SATURN_OUTPUT_DAYS`  | `2`       | output interval (days)                                       |
# | `SATURN_DT`           | automatic | time step (s)                                                |
# | `SATURN_OUTPUT`       | `saturn_two_layer` | output file prefix                                  |

using Oceananigans
using Oceananigans.Units
using Oceananigans.Operators: ζ₃ᶠᶠᶜ, ℑxyᶜᶜᵃ, rotation_angle
using Oceananigans.Grids: φnode
using Oceananigans.Architectures: on_architecture
using Oceananigans.MultiRegion: remapped_field
using Printf
using Random

getenv(name, default) = get(ENV, name, string(default))
getfloat(name, default) = parse(Float64, getenv(name, default))

use_gpu    = getenv("SATURN_ARCH", "CPU") == "GPU"
winds      = getenv("SATURN_WINDS", "mj15")
winds in ("mj15", "cassini") || error("SATURN_WINDS must be \"mj15\" or \"cassini\"; got \"$winds\".")
cassini    = winds == "cassini"
deep_fraction = getfloat("SATURN_DEEP_FRACTION", 1)
deep_jet_fraction = getfloat("SATURN_DEEP_JET_FRACTION", 1)
profile_file = getenv("SATURN_PROFILE_FILE", "")
grid_kind  = getenv("SATURN_GRID", cassini ? "yinyang" : "channel")
grid_kind in ("channel", "yinyang") || error("SATURN_GRID must be \"channel\" or \"yinyang\"; got \"$grid_kind\".")
channel    = grid_kind == "channel"
cassini && channel && error("SATURN_WINDS=cassini needs SATURN_GRID=yinyang.")
Nλ         = parse(Int, getenv("SATURN_NLAMBDA", 256))
Nφ         = parse(Int, getenv("SATURN_NPHI", channel ? 64 : 360))
series     = parse(Int, getenv("SATURN_SERIES", 3))
series in 1:3 || error("SATURN_SERIES must be 1, 2 or 3; got $series.")
δ          = getfloat("SATURN_THICKNESS_RATIO", 0.01)
deep_days  = getfloat("SATURN_DEEP_DAYS", 1)
relax_days = getfloat("SATURN_RELAX_DAYS", Inf)
relax_h_days = getfloat("SATURN_RELAX_H_DAYS", relax_days)
relax_kind = getenv("SATURN_RELAX", channel ? "mean" : "full")
relax_kind == "full" || (relax_kind == "mean" && channel) || error("SATURN_RELAX must be \"full\", or \"mean\" on the channel; got \"$relax_kind\".")
noise      = getfloat("SATURN_NOISE", 0.01)
seed       = parse(Int, getenv("SATURN_SEED", 1234))
stop_days  = getfloat("SATURN_STOP_DAYS", 500)
out_days   = getfloat("SATURN_OUTPUT_DAYS", 2)
prefix     = getenv("SATURN_OUTPUT", "saturn_two_layer")

use_gpu && @eval using CUDA
arch = use_gpu ? GPU() : CPU()

# ## Saturn near its pole
#
# Latitudes are planetographic, as in MJ15. An oblate planet is, near its pole, a sphere with
# the polar radius of curvature a²/b = 66,813 km on which planetographic latitude is the
# ordinary latitude. With that radius the circle at 78.3° is 85,100 km around, against
# 84,700 km on the spheroid, and f = 2Ω sin φ is exact.
#
# For the observed winds over the whole planet we use the sphere of the one-layer experiment
# instead, so that the two compare directly: the mean radius, 58,232 km, and planetocentric latitudes.

const equatorial_radius = 60268kilometers
const polar_radius      = 54364kilometers
const radius = cassini ? 58232kilometers : equatorial_radius^2 / polar_radius
const Ω = 2π / (10hours + 39minutes + 22.4seconds)
const g = 10.44
const φ_jet = cassini ? 75.5 : 78.3

# ## The winds
#
# Upper layer: MJ15's Gaussian jet, U₀ exp(-b y² / 2U₀). Lower layer: the wind at the bottom of
# their model, read off their Fig. 3. It is the same at day 0 and day 500 there, so we hold it.

U₀ = getfloat("SATURN_JET_SPEED",     (100, 100, 125)[series])
b₀ = getfloat("SATURN_JET_CURVATURE", (20, 20, 10)[series]) * 1e-11

smoothstep(x) = (x = clamp(x, 0, 1); x^2 * (3 - 2x))

upper_wind(φ) = U₀ * exp(-b₀ * (radius * deg2rad(φ - φ_jet))^2 / 2U₀)

function lower_wind(φ)
    series == 1 && return upper_wind(φ)
    series == 2 && return 0.0
    # Westward: -46 m/s at 67.3° to -5 m/s at 87.3°, with a shoulder under the jet. Beyond
    # MJ15's channel (Yin-Yang grid only) it goes to zero at the pole and at 45°.
    φs, us = (67.3, 76.5, 78.0, 80.0, 87.3, 90.0), (-46.0, -30.0, -23.0, -21.0, -5.0, 0.0)
    φ ≤ φs[1] && return us[1] * smoothstep((φ - 45) / (φs[1] - 45))
    n = min(searchsortedlast(collect(φs), φ), length(φs) - 1)
    return us[n] + (us[n+1] - us[n]) * (φ - φs[n]) / (φs[n+1] - φs[n])
end

# The observed winds are the cloud-level profile of García-Melendo et al. (2011, Icarus 215, 62–74)
# from Cassini images, archived by NASA's PDS (https://doi.org/10.17189/1518962; `data/contzonal.csv`:
# planetocentric latitude, planetographic latitude, u, σ_u, number of points), smoothed over 0.5°.
# North of 82.9°N, where it has no data, it is blended into the mirrored southern profile, whose polar
# vortex is about as strong as the northern one. The wind is tapered to zero within 1° of the poles.
#
# The deep wind is that wind times `SATURN_DEEP_FRACTION` poleward of 50°, and equal to it equatorward
# of 45°. In between lies the minimum of the wind between two jets. Gravity measurements suggest that Saturn's
# low-latitude jets are deep. With a deep layer at rest below them, 385 m/s of shear, the model also
# blows up within two days where they cross the seam between the two panels.

const observed = let rows = [parse.(Float64, split(line, ',')) for line in eachline(joinpath(@__DIR__, "data", "contzonal.csv"))]
    (φ = getindex.(rows, 1), u = getindex.(rows, 3))
end

function smoothed_wind(φ; width = 0.5)
    w = @. exp(-((observed.φ - φ) / width)^2 / 2)
    return sum(w .* observed.u) / sum(w)
end

function cassini_wind(φ)
    φ_last = maximum(observed.φ)
    w = smoothstep((φ - (φ_last - 1.4)) / 1.4)
    u = (1 - w) * smoothed_wind(min(φ, φ_last)) + w * smoothed_wind(-φ)
    return u * smoothstep(90 - abs(φ))
end

# `SATURN_PROFILE_FILE` replaces the whole profile. `data/target_mj2015_hexagon.csv` is the observed one
# with MJ15's jet of series 3 (125 m/s, 2,630 km wide at half its height) in place of the hexagon jet.
#
# `SATURN_DEEP_JET_FRACTION` weakens the deep wind under the hexagon jet alone: fully between 71° and
# 79°N, and not at all south of 68° or north of 82°N, under the polar vortex.

const profile = isempty(profile_file) ? nothing :
    let rows = [parse.(Float64, split(line, ',')) for line in Iterators.drop(eachline(profile_file), 1)]
        (φ = getindex.(rows, 1), u = getindex.(rows, 2))
    end

function profile_wind(φ)
    n = clamp(searchsortedlast(profile.φ, φ), 1, length(profile.φ) - 1)
    w = (φ - profile.φ[n]) / (profile.φ[n+1] - profile.φ[n])
    return (1 - w) * profile.u[n] + w * profile.u[n+1]
end

under_jet(φ) = smoothstep((φ - 68) / 3) * smoothstep((82 - φ) / 3)
deep_share(φ) = (1 + (deep_fraction - 1) * smoothstep((abs(φ) - 45) / 5)) * (1 + (deep_jet_fraction - 1) * under_jet(φ))

const φ₁, φ₂ = channel ? (67.3, 87.3) : (-90.0, 90.0)
const table_φ = range(φ₁, φ₂, length = 18001)
const upper_table = cassini ? (isnothing(profile) ? cassini_wind : profile_wind).(table_φ) : upper_wind.(table_φ)
const lower_table = cassini ? deep_share.(table_φ) .* upper_table : lower_wind.(table_φ)

@inline function interpolate_table(φ, table, φ₁, Δφ)
    x = (φ - φ₁) / Δφ + 1
    i = clamp(unsafe_trunc(Int, floor(x)), 1, length(table) - 1)
    w = x - i
    return @inbounds (1 - w) * table[i] + w * table[i+1]
end

tabulated(φ, table) = interpolate_table(φ, table, first(table_φ), step(table_φ))

# ## Two levels, stratification and balance
#
# Two levels, of thickness h₁ above and h₂ below, carry u, v and a buoyancy b. Their hydrostatic
# pressures are p₁ = gη - h₁ b₁/2 and p₂ = p₁ - d (b₁ + b₂)/2, with d = (h₁ + h₂)/2 the distance
# between their centres. Moving fluid through the interface then stretches the upper layer as in
# a two-layer model whose upper layer has the deformation radius
#
#     L_d² = Δb d² / (2 h₂ f²),    Δb = b₁ - b₂,
#
# which sets Δb. The lower layer feels the upper one h₁/h₂ times as strongly as the reverse. The
# value of h₁ itself matters only for the free surface, whose deformation radius √(gh₁)/f must be far
# beyond L_d. It has no other physical meaning, so we take a very deep h₁ = 2,000 km, which gives
# 14,000 km. This is also needed for a stable run: the split-explicit scheme amplifies short internal waves
# when (f L_d)² is more than a few percent of gh₁. With h₁ = 200 km, grid-scale noise grew within days.

const h₁ = 2000kilometers
const h₂ = h₁ / δ
const d  = (h₁ + h₂) / 2
H  = h₁ + h₂
L_d = getfloat("SATURN_LD_KM", cassini ? 1600 : 1100) * kilometers
f₀ = 2Ω * sind(φ_jet)
const Δb = 2h₂ * (f₀ * L_d / d)^2

# Each layer's pressure is in gradient-wind balance with its wind,
# (1/a) dp/dφ = - u (f + u tan φ / a), and the buoyancy carries the difference p₁ - p₂. It is
# split between the levels as h₂ : h₁, the ratio in which vertical motion changes b₁ and b₂.
# Only then is b₁ - b₂ consistent with the layers' displacement, and small waves obey the
# two-layer quasi-geostrophic equations. (An equal split is also balanced, but with h₁ ≠ h₂ it
# leaves a spurious advection by the shear, and short waves that grow far too fast.)

function balanced_pressure(table)
    u = (table[1:end-1] .+ table[2:end]) ./ 2
    φ = (table_φ[1:end-1] .+ table_φ[2:end]) ./ 2
    Δ = deg2rad(step(table_φ))
    dp = @. - radius * u * (2Ω * sind(φ) + u * tand(φ) / radius) * Δ
    p = [0; cumsum(dp)]
    w = cosd.(table_φ)
    return p .- sum(p .* w) / sum(w)
end

const p₁_table = balanced_pressure(upper_table)
const p₂_table = balanced_pressure(lower_table)

# The perturbation is a buoyancy anomaly in both levels: zonal wavenumbers 1–32 with equal
# amplitudes and random phases, centred on the jet with a FWHM of 5°. With the observed winds it
# covers both hemispheres, with different phases, and vanishes at the poles.

const m_max = 32
const phases = 2π .* rand(Xoshiro(seed), m_max, 2)
const p_drop = f₀ * U₀ * sqrt(2π * U₀ / b₀) # ∫ f u dy across the jet

function perturbation(λ, φ)
    hemisphere = φ > 0 ? 1 : 2
    waves = sum(cos(m * deg2rad(λ) + phases[m, hemisphere]) for m in 1:m_max)
    envelope = cassini ? smoothstep((90 - abs(φ)) / 5) * smoothstep(abs(φ) / 5) : exp(-4log(2) * ((φ - φ_jet) / 5)^2)
    return noise * p_drop / d * sqrt(2 / m_max) * waves * envelope
end

mean_b(φ) = (tabulated(φ, p₁_table) - tabulated(φ, p₂_table)) / d # (b₁ + b₂) / 2
mean_b_anomaly(φ) = mean_b(φ) - mean_b(φ_jet)
const upper_b_table = [h₂ / d * mean_b_anomaly(φ) for φ in table_φ]
const lower_b_table = [h₁ / d * mean_b_anomaly(φ) - Δb for φ in table_φ]
initial_b(λ, φ, z) = z > -h₁ ? tabulated(φ, upper_b_table) + h₂ / d * perturbation(λ, φ) :
                               tabulated(φ, lower_b_table) + h₁ / d * perturbation(λ, φ)
initial_η(λ, φ, z) = (tabulated(φ, p₁_table) + h₂ / d * h₁ * mean_b_anomaly(φ) / 2) / g
initial_u(λ, φ, z) = tabulated(φ, z < -h₁ ? lower_table : upper_table)

# The static stability varies with latitude, like the thickness of a layer, and must stay positive.

const stability_range = extrema(initial_b(0, φ, 0) - initial_b(0, φ, -H) for φ in table_φ) ./ Δb

let (least, greatest) = stability_range
    @info @sprintf("static stability between %.2f and %.2f of its value at the jet", least, greatest)
    least > 0.1 || error("the stratification vanishes; use a larger SATURN_LD_KM or a weaker shear")
end

# ## Grid and time step
#
# The time step resolves the wind plus the internal gravity waves, at most as fast
# as f₀ L_d (faster where the stratification is stronger); the external gravity waves are substepped.

if channel
    grid = LatitudeLongitudeGrid(arch; size = (Nλ, Nφ, 2), halo = (5, 5, 5), radius,
                                 longitude = (-180, 180), latitude = (φ₁, φ₂), z = [-H, -h₁, 0])
    Δx_min = radius * cosd(φ₂) * 2π / Nλ
    fastest_wind = 60 # near the narrow cells at the northern wall, far from the jet
else
    grid = YinYangGrid(arch; size = (3Nφ, Nφ, 2), halo = (5, 5, 5), radius, z = [-H, -h₁, 0])
    Δx_min = radius * deg2rad(90 / Nφ) * cosd(47)
    fastest_wind = maximum(abs, upper_table) + 20
end
wave_factor = cassini ? sqrt(stability_range[2]) : 1

Δt = getfloat("SATURN_DT", 0.5 * Δx_min / (f₀ * L_d * wave_factor + fastest_wind))
substeps = max(5, ceil(Int, 2Δt * sqrt(g * H) / (0.7 * Δx_min)))
free_surface = channel ? SplitExplicitFreeSurface(grid; substeps, gravitational_acceleration = g) :
                         SplitExplicitFreeSurface(; substeps, gravitational_acceleration = g, extend_halos = false)

# ## Maintaining the winds
#
# The lower layer is held close to its wind by a fast relaxation. The upper layer can be
# relaxed too: either its zonal mean only, which restores the jet without damping the waves, or
# its full velocity.
#
# The target wind is balanced by a mass field, so that is relaxed as well, at a rate of its own. In a
# layer model it would be the thickness h. Between fixed levels the buoyancy plays that part: h departs
# from its balanced value in proportion to the departure of b₁ + b₂, split between the levels as h₂ : h₁.
# So we relax b in both levels to its balanced profile. The free surface needs no relaxation of its own, because
# it adjusts to b and the winds within a time step. Relaxing the winds stands for a momentum source, relaxing
# h for radiative relaxation.

@inline target(φ, k, p) = interpolate_table(φ, ifelse(k == 1, p.lower, p.upper), p.φ₁, p.Δφ)

# The angle of a grid's own directions to east and north: zero on the channel, not on the Yin-Yang panels.
@inline panel_angle(i, j, grid, ℓx, ℓy) = rotation_angle(i, j, grid, ℓx, ℓy)
@inline panel_angle(i, j, grid::LatitudeLongitudeGrid, ℓx, ℓy) = zero(grid)

@inline function u_relaxation(i, j, k, grid, clock, fields, p)
    φ = φnode(i, j, k, grid, Face(), Center(), Center())
    U = target(φ, k, p) * cos(panel_angle(i, j, grid, Face(), Center()))
    return @inbounds - ifelse(k == 1, p.deep_rate, p.rate) * (fields.u[i, j, k] - U)
end

@inline function v_relaxation(i, j, k, grid, clock, fields, p)
    φ = φnode(i, j, k, grid, Center(), Face(), Center())
    V = target(φ, k, p) * sin(panel_angle(i, j, grid, Center(), Face()))
    return @inbounds - ifelse(k == 1, p.deep_rate, p.rate) * (fields.v[i, j, k] - V)
end

@inline function u_mean_relaxation(i, j, k, grid, clock, fields, p)
    U = target(φnode(j, grid, Center()), k, p)
    return @inbounds ifelse(k == 1, - p.deep_rate * (fields.u[i, j, k] - U), - p.rate * (p.ū[1, j, k] - U))
end

@inline v_deep_relaxation(i, j, k, grid, clock, fields, p) =
    @inbounds - ifelse(k == 1, p.deep_rate, zero(p.deep_rate)) * fields.v[i, j, k]

@inline function b_relaxation(i, j, k, grid, clock, fields, p)
    φ = φnode(i, j, k, grid, Center(), Center(), Center())
    B = interpolate_table(φ, ifelse(k == 1, p.lower_b, p.upper_b), p.φ₁, p.Δφ)
    return @inbounds - p.h_rate * (fields.b[i, j, k] - B)
end

@inline function b_mean_relaxation(i, j, k, grid, clock, fields, p)
    φ = φnode(j, grid, Center())
    B = interpolate_table(φ, ifelse(k == 1, p.lower_b, p.upper_b), p.φ₁, p.Δφ)
    return @inbounds - p.h_rate * (p.b̄[1, j, k] - B)
end

parameters = (deep_rate = 1 / (deep_days * days), rate = 1 / (relax_days * days), h_rate = 1 / (relax_h_days * days),
              lower = on_architecture(arch, lower_table), upper = on_architecture(arch, upper_table),
              lower_b = on_architecture(arch, lower_b_table), upper_b = on_architecture(arch, upper_b_table),
              φ₁ = first(table_φ), Δφ = step(table_φ))

if relax_kind == "mean"
    ū, b̄ = Field{Nothing, Center, Center}(grid), Field{Nothing, Center, Center}(grid)
    forcing = (u = Forcing(u_mean_relaxation; discrete_form = true, parameters = (; parameters..., ū)),
               v = Forcing(v_deep_relaxation; discrete_form = true, parameters),
               b = Forcing(b_mean_relaxation; discrete_form = true, parameters = (; parameters..., b̄)))
else
    forcing = (u = Forcing(u_relaxation; discrete_form = true, parameters),
               v = Forcing(v_relaxation; discrete_form = true, parameters),
               b = Forcing(b_relaxation; discrete_form = true, parameters))
end

# ## The model
#
# Vertical advection is centred: with two levels, an upwind scheme would mix b₁ and b₂ wherever
# w ≠ 0 and wear the stratification away. Horizontal advection is WENO, with no other dissipation.

momentum_advection = WENOVectorInvariant(order = 5)
momentum_advection = VectorInvariant(vorticity_scheme = momentum_advection.vorticity_scheme,
                                     vorticity_stencil = momentum_advection.vorticity_stencil,
                                     vertical_advection_scheme = Centered(),
                                     kinetic_energy_gradient_scheme = momentum_advection.kinetic_energy_gradient_scheme,
                                     divergence_scheme = momentum_advection.divergence_scheme,
                                     upwinding = momentum_advection.upwinding)

model = HydrostaticFreeSurfaceModel(grid; free_surface, forcing, momentum_advection,
                                    tracer_advection = FluxFormAdvection(WENO(order = 5), WENO(order = 5), Centered()),
                                    buoyancy = BuoyancyTracer(), tracers = :b,
                                    coriolis = HydrostaticSphericalCoriolis(rotation_rate = Ω),
                                    timestepper = :SplitRungeKutta3)

set!(model, u = initial_u, b = initial_b, η = initial_η)

simulation = Simulation(model; Δt, stop_time = stop_days * days)
cassini && add_conservation_fixer!(simulation)

if relax_kind == "mean"
    zonal_means = (ū => Field(Average(model.velocities.u, dims = 1)), b̄ => Field(Average(model.tracers.b, dims = 1)))
    function update_zonal_means!(sim)
        for (mean, average) in zonal_means
            compute!(average)
            interior(mean) .= interior(average)
        end
        return nothing
    end
    update_zonal_means!(simulation)
    add_callback!(simulation, update_zonal_means!, IterationInterval(1))
end

# The stratification b₁ - b₂ must stay positive. Where it does not, the layers overturn at the grid
# scale and the run can no longer be trusted, so its minimum is logged (relative to Δb).

@inline stratificationᶜᶜᶜ(i, j, k, grid, b) = @inbounds b[i, j, 2] - b[i, j, 1]

stratification = Field(KernelFunctionOperation{Center, Center, Center}(stratificationᶜᶜᶜ, grid, model.tracers.b))
least_stability() = (compute!(stratification); minimum(stratification) / Δb)

wall_clock = Ref(time_ns())

function progress(sim)
    u, v, w = sim.model.velocities
    elapsed = 1e-9 * (time_ns() - wall_clock[])
    wall_clock[] = time_ns()
    @info @sprintf("t = %.0f days, max|u| = %.1f m/s, max|v| = %.1f m/s, least static stability %.2f, wall %s",
                   time(sim) / days, maximum(abs, u), maximum(abs, v), least_stability(), prettytime(elapsed))
    isfinite(maximum(abs, u)) || error("the run blew up")
    return nothing
end

add_callback!(simulation, progress, TimeInterval(10days))

# ## Output
#
# Relative vorticity, buoyancy and velocities of both levels, on a latitude-longitude grid.

@inline ζᶜᶜᶜ(i, j, k, grid, u, v) = ℑxyᶜᶜᵃ(i, j, k, grid, ζ₃ᶠᶠᶜ, u, v)

u, v, w = model.velocities
ζ = Field(KernelFunctionOperation{Center, Center, Center}(ζᶜᶜᶜ, grid, u, v))
b = model.tracers.b

if channel
    outputs = (; ζ, b, u, v)
else
    u_ll, v_ll = remapped_field((u, v))
    outputs = (; ζ = remapped_field(ζ), b = remapped_field(b), u = u_ll, v = v_ll)
end

simulation.output_writers[:fields] = JLD2Writer(model, outputs; filename = prefix * ".jld2",
                                                schedule = TimeInterval(out_days * days),
                                                array_type = Array{Float32},
                                                overwrite_files = true)

time_scale(τ) = isfinite(τ) ? "over $τ days" : "off"
case = cassini ? @sprintf("%s winds over %.2g times those winds poleward of 50°, times %.2g under the hexagon jet",
                          isnothing(profile) ? "Cassini" : basename(profile_file), deep_fraction, deep_jet_fraction) :
                 @sprintf("MJ15 series %d (U₀ = %.0f m/s, σ = %.0f km)", series, U₀, sqrt(U₀ / b₀) / 1e3)

@info @sprintf("%s on %s: L_d = %.0f km, h₁/h₂ = %.2g, deep wind %s, relaxation of the upper %s wind %s and of the thickness %s, Δt = %.0f s, %d substeps",
               case, summary(grid), L_d / 1e3, δ,
               isfinite(deep_days) ? "held over $deep_days days" : "free", relax_kind,
               time_scale(relax_days), time_scale(relax_h_days), Δt, substeps)

run!(simulation)
