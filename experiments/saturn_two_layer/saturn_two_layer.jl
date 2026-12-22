# # Saturn's hexagon in a two-layer model
#
# A nonlinear simulation of an eastward jet at 78.3°N (planetographic) over a prescribed deep
# wind, with two z-levels in Oceananigans' `HydrostaticFreeSurfaceModel`. It asks whether two
# layers are enough for the steady, almost stationary wavenumber-6 meander that
# Morales-Juberías et al. (2015, ApJL 806, L18; "MJ15") found with 20 layers.
# See README.md for the reasoning, the parameters and the results.
#
# ```
# julia -t 4 --project=experiments/saturn_two_layer experiments/saturn_two_layer/saturn_two_layer.jl
# ```
#
# | variable              | default   | meaning                                                     |
# |-----------------------|-----------|-------------------------------------------------------------|
# | `SATURN_ARCH`         | `CPU`     | `GPU` or `CPU`                                               |
# | `SATURN_GRID`         | `channel` | `channel` (67.3°–87.3°N, as MJ15) or `yinyang` (whole sphere) |
# | `SATURN_NLAMBDA`, `SATURN_NPHI` | `256`, `64` | channel cells in longitude and latitude (0.31°)  |
# | `SATURN_NPHI`         | `360`     | for `yinyang`: cells per panel in latitude (0.25°)           |
# | `SATURN_SERIES`       | `3`       | MJ15's jet: `1` deep, `2` zero deep wind, `3` westward deep wind |
# | `SATURN_JET_SPEED`    | by series | U₀ (m s⁻¹)                                                   |
# | `SATURN_JET_CURVATURE`| by series | b (10⁻¹¹ m⁻¹ s⁻¹)                                            |
# | `SATURN_LD_KM`        | `1100`    | deformation radius of the upper layer at the jet (km)        |
# | `SATURN_THICKNESS_RATIO` | `0.01` | h₁/h₂, upper over lower layer thickness                      |
# | `SATURN_DEEP_DAYS`    | `1`       | relaxation time of the lower layer to its wind (`Inf`: free) |
# | `SATURN_RELAX_DAYS`   | `Inf`     | relaxation time of the upper layer to its jet                |
# | `SATURN_RELAX`        | `mean`    | relax the zonal `mean` (channel only) or the `full` velocity |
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
grid_kind  = getenv("SATURN_GRID", "channel")
grid_kind in ("channel", "yinyang") || error("SATURN_GRID must be \"channel\" or \"yinyang\"; got \"$grid_kind\".")
channel    = grid_kind == "channel"
Nλ         = parse(Int, getenv("SATURN_NLAMBDA", 256))
Nφ         = parse(Int, getenv("SATURN_NPHI", channel ? 64 : 360))
series     = parse(Int, getenv("SATURN_SERIES", 3))
series in 1:3 || error("SATURN_SERIES must be 1, 2 or 3; got $series.")
δ          = getfloat("SATURN_THICKNESS_RATIO", 0.01)
deep_days  = getfloat("SATURN_DEEP_DAYS", 1)
relax_days = getfloat("SATURN_RELAX_DAYS", Inf)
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

const equatorial_radius = 60268kilometers
const polar_radius      = 54364kilometers
const radius = equatorial_radius^2 / polar_radius
const Ω = 2π / (10hours + 39minutes + 22.4seconds)
const g = 10.44
const φ_jet = 78.3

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

const φ₁, φ₂ = channel ? (67.3, 87.3) : (-90.0, 90.0)
const table_φ = range(φ₁, φ₂, length = 18001)
const upper_table = upper_wind.(table_φ)
const lower_table = lower_wind.(table_φ)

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
# value of h₁ itself matters only for the free surface: h₁ = 200 km puts its deformation radius
# √(gh₁)/f ≈ 4,500 km well beyond L_d.

const h₁ = 200kilometers
const h₂ = h₁ / δ
const d  = (h₁ + h₂) / 2
H  = h₁ + h₂
L_d = getfloat("SATURN_LD_KM", 1100) * kilometers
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
# amplitudes and random phases, centred on the jet with a FWHM of 5°.

const m_max = 32
const phases = 2π .* rand(Xoshiro(seed), m_max)
const p_drop = f₀ * U₀ * sqrt(2π * U₀ / b₀) # ∫ f u dy across the jet

function perturbation(λ, φ)
    waves = sum(cos(m * deg2rad(λ) + phases[m]) for m in 1:m_max)
    return noise * p_drop / d * sqrt(2 / m_max) * waves * exp(-4log(2) * ((φ - φ_jet) / 5)^2)
end

mean_b(φ) = (tabulated(φ, p₁_table) - tabulated(φ, p₂_table)) / d # (b₁ + b₂) / 2
mean_b_anomaly(φ) = mean_b(φ) - mean_b(φ_jet)
initial_b(λ, φ, z) = z > -h₁ ? h₂ / d * (mean_b_anomaly(φ) + perturbation(λ, φ)) :
                               h₁ / d * (mean_b_anomaly(φ) + perturbation(λ, φ)) - Δb
initial_η(λ, φ, z) = (tabulated(φ, p₁_table) + h₂ / d * h₁ * mean_b_anomaly(φ) / 2) / g
initial_u(λ, φ, z) = tabulated(φ, z < -h₁ ? lower_table : upper_table)

# The static stability varies with latitude, like the thickness of a layer, and must stay positive.

let stability = [initial_b(0, φ, 0) - initial_b(0, φ, -H) for φ in table_φ] ./ Δb
    @info @sprintf("static stability between %.2f and %.2f of its value at the jet", extrema(stability)...)
    minimum(stability) > 0.1 || error("the stratification vanishes; use a larger SATURN_LD_KM or a weaker shear")
end

# ## Grid and time step
#
# The time step resolves the wind plus the internal gravity waves, at most as fast
# as f₀ L_d; the external gravity waves are substepped.
# Twice this step runs without blowing up, but grid-scale noise then grows within days, most of all
# with a thick lower layer, and sets off a meander that is not there with the shorter step.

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

Δt = getfloat("SATURN_DT", 0.35 * Δx_min / (f₀ * L_d + fastest_wind))
substeps = max(5, ceil(Int, 2Δt * sqrt(g * H) / (0.7 * Δx_min)))
free_surface = channel ? SplitExplicitFreeSurface(grid; substeps, gravitational_acceleration = g) :
                         SplitExplicitFreeSurface(; substeps, gravitational_acceleration = g, extend_halos = false)

# ## Maintaining the winds
#
# The lower layer is held close to its wind by a fast relaxation. The upper layer can be
# relaxed too: either its zonal mean only, which restores the jet without damping the waves, or
# its full velocity.

@inline target(φ, k, p) = interpolate_table(φ, ifelse(k == 1, p.lower, p.upper), p.φ₁, p.Δφ)

@inline function u_relaxation(i, j, k, grid, clock, fields, p)
    φ = φnode(i, j, k, grid, Face(), Center(), Center())
    U = target(φ, k, p) * cos(rotation_angle(i, j, grid, Face(), Center()))
    return @inbounds - ifelse(k == 1, p.deep_rate, p.rate) * (fields.u[i, j, k] - U)
end

@inline function v_relaxation(i, j, k, grid, clock, fields, p)
    φ = φnode(i, j, k, grid, Center(), Face(), Center())
    V = target(φ, k, p) * sin(rotation_angle(i, j, grid, Center(), Face()))
    return @inbounds - ifelse(k == 1, p.deep_rate, p.rate) * (fields.v[i, j, k] - V)
end

@inline function u_mean_relaxation(i, j, k, grid, clock, fields, p)
    U = target(φnode(j, grid, Center()), k, p)
    return @inbounds ifelse(k == 1, - p.deep_rate * (fields.u[i, j, k] - U), - p.rate * (p.ū[1, j, k] - U))
end

@inline v_deep_relaxation(i, j, k, grid, clock, fields, p) =
    @inbounds - ifelse(k == 1, p.deep_rate, zero(p.deep_rate)) * fields.v[i, j, k]

parameters = (deep_rate = 1 / (deep_days * days), rate = 1 / (relax_days * days),
              lower = on_architecture(arch, lower_table), upper = on_architecture(arch, upper_table),
              φ₁ = first(table_φ), Δφ = step(table_φ))

if relax_kind == "mean"
    ū = Field{Nothing, Center, Center}(grid)
    forcing = (u = Forcing(u_mean_relaxation; discrete_form = true, parameters = (; parameters..., ū)),
               v = Forcing(v_deep_relaxation; discrete_form = true, parameters))
else
    forcing = (u = Forcing(u_relaxation; discrete_form = true, parameters),
               v = Forcing(v_relaxation; discrete_form = true, parameters))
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

if relax_kind == "mean"
    zonal_mean = Field(Average(model.velocities.u, dims = 1))
    function update_zonal_mean!(sim)
        compute!(zonal_mean)
        interior(ū) .= interior(zonal_mean)
        return nothing
    end
    update_zonal_mean!(simulation)
    add_callback!(simulation, update_zonal_mean!, IterationInterval(1))
end

wall_clock = Ref(time_ns())

function progress(sim)
    u, v, w = sim.model.velocities
    elapsed = 1e-9 * (time_ns() - wall_clock[])
    wall_clock[] = time_ns()
    @info @sprintf("t = %.0f days, max|u| = %.1f m/s, max|v| = %.1f m/s, wall %s",
                   time(sim) / days, maximum(abs, u), maximum(abs, v), prettytime(elapsed))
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

@info @sprintf("MJ15 series %d on %s: U₀ = %.0f m/s, σ = %.0f km, L_d = %.0f km, h₁/h₂ = %.2g, deep wind %s, upper %s relaxation %s, Δt = %.0f s, %d substeps",
               series, summary(grid), U₀, sqrt(U₀ / b₀) / 1e3, L_d / 1e3, δ,
               isfinite(deep_days) ? "held over $deep_days days" : "free", relax_kind,
               isfinite(relax_days) ? "over $relax_days days" : "off", Δt, substeps)

run!(simulation)
