# # Do Saturn's jets form by themselves?
#
# A nonlinear two-layer simulation of the whole planet that starts from rest and is relaxed to no wind
# profile. Small-scale random stirring of the upper layer stands for convection, and the eddies are damped.
# The zonal-mean flow is neither forced nor damped, so any jets are made, and held, by the eddies.
# This is the recipe of Farrell & Ioannou (2017, Phys. Rev. Fluids 2, 073801; "FI17"), without their
# quasi-linear closure, their channel or their topographic β. See README.md.
#
# ```
# julia -t 4 --project=experiments/saturn_emergent_jets experiments/saturn_emergent_jets/saturn_emergent_jets.jl
# ```
#
# | variable                   | default | meaning                                                          |
# |----------------------------|---------|------------------------------------------------------------------|
# | `SATURN_ARCH`              | `CPU`   | `GPU` or `CPU`                                                   |
# | `SATURN_GRID`              | `yinyang` | `yinyang`, or `latlon`: latitudes and longitudes between two walls, which conserves angular momentum much better |
# | `SATURN_WALL_LATITUDE`     | `80`    | latitude of the walls of `latlon`                                |
# | `SATURN_NPHI`              | `360`   | cells per 90° of latitude (0.25°)                                |
# | `SATURN_LD_KM`             | `1000`  | deformation radius of each layer at 74°N, √(g'H)/f (km)          |
# | `SATURN_STIR_DEGREE`       | `100`   | spherical-harmonic degree ℓ of the stirring (wavelength 2πa/ℓ)   |
# | `SATURN_STIR_WIDTH`        | `1`     | it covers the degrees ℓ ± this                                   |
# | `SATURN_STIR_POWER`        | `1e-4`  | energy injected per unit mass of the upper layer (W kg⁻¹)        |
# | `SATURN_STIR_ZONAL`        | `false` | keep the zonally symmetric (m = 0) part of the stirring, which makes it exactly isotropic |
# | `SATURN_EQUATOR_BOOST`     | `1`     | how many times more power the stirring has at the equator than far from it |
# | `SATURN_EQUATOR_WIDTH`     | `10`    | latitude at which half of that excess is left (degrees)          |
# | `SATURN_EDDY_DAMPING_DAYS` | `5`     | damping time of the departures from the zonal mean (`Inf`: none) |
# | `SATURN_MEAN_DAMPING_DAYS` | `Inf`   | damping time of the zonal-mean wind (`Inf`: none)                |
# | `SATURN_DEEP_DRAG_DAYS`    | `Inf`   | damping time of all winds in the lower layer only (`Inf`: none)  |
# | `SATURN_DRAG_FREE_LATITUDE` | `0`    | no deep drag closer to the equator than this (degrees; `0`: drag everywhere) |
# | `SATURN_LAYER_KM`          | `2000`  | thickness of the upper layer (km); only the free surface feels it |
# | `SATURN_DEEP_THICKNESS`    | `1`     | thickness of the lower layer at the equator, in thicknesses of the upper layer |
# | `SATURN_DEEP_THINNING`     | `0`     | share of the lower layer's thickness that is gone at the poles, 0 to 0.98; it thins as exp(-γ sin²φ) |
# | `SATURN_SPLIT_STEPS`       | `4`     | stir and damp once every so many time steps                      |
# | `SATURN_SEED`              | `1234`  | seed of the stirring                                             |
# | `SATURN_STOP_DAYS`         | `1000`  | run length (days), counted from the start of the first run       |
# | `SATURN_MEANS_DAYS`        | `2`     | interval between zonal means (days)                              |
# | `SATURN_FIELDS_DAYS`       | `10`    | interval between maps (days)                                     |
# | `SATURN_CHECKPOINT_DAYS`   | `100`   | interval between restart files (days)                            |
# | `SATURN_RESTART`           |         | restart file to continue from                                    |
# | `SATURN_DT`                | automatic | time step (s)                                                  |
# | `SATURN_OUTPUT`            | `saturn_emergent_jets` | output file prefix                                |

using Oceananigans
using Oceananigans.Units
using Oceananigans.ImmersedBoundaries: PartialCellBottom
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Models.HydrostaticFreeSurfaceModels: reconcile_free_surface!
using Oceananigans.MultiRegion: remapped_field, number_of_regions, getregion
using Oceananigans.Operators: ζ₃ᶠᶠᶜ, ℑxyᶜᶜᵃ
using JLD2
using Printf
using QuasilinearEnsembles
using QuasilinearEnsembles: draw!, project_vector!, project!
using Random

getenv(name, default) = get(ENV, name, string(default))
getfloat(name, default) = parse(Float64, getenv(name, default))
getint(name, default) = parse(Int, getenv(name, default))

use_gpu     = getenv("SATURN_ARCH", "CPU") == "GPU"
grid_name   = getenv("SATURN_GRID", "yinyang")
wall        = getfloat("SATURN_WALL_LATITUDE", 80)
Nφ          = getint("SATURN_NPHI", 360)
L_d         = getfloat("SATURN_LD_KM", 1000) * kilometers
layer_thickness = getfloat("SATURN_LAYER_KM", 2000) * kilometers
stir_degree = getint("SATURN_STIR_DEGREE", 100)
stir_width  = getint("SATURN_STIR_WIDTH", 1)
stir_power  = getfloat("SATURN_STIR_POWER", 1e-4)
stir_zonal  = parse(Bool, getenv("SATURN_STIR_ZONAL", false))
equator_boost = getfloat("SATURN_EQUATOR_BOOST", 1)
equator_width = getfloat("SATURN_EQUATOR_WIDTH", 10)
eddy_days   = getfloat("SATURN_EDDY_DAMPING_DAYS", 5)
mean_days   = getfloat("SATURN_MEAN_DAMPING_DAYS", Inf)
deep_days   = getfloat("SATURN_DEEP_DRAG_DAYS", Inf)
drag_free   = getfloat("SATURN_DRAG_FREE_LATITUDE", 0)
deep_thickness = getfloat("SATURN_DEEP_THICKNESS", 1)
deep_thinning = getfloat("SATURN_DEEP_THINNING", 0)
split_steps = getint("SATURN_SPLIT_STEPS", 4)
seed        = getint("SATURN_SEED", 1234)
stop_days   = getfloat("SATURN_STOP_DAYS", 1000)
means_days  = getfloat("SATURN_MEANS_DAYS", 2)
fields_days = getfloat("SATURN_FIELDS_DAYS", 10)
checkpoint_days = getfloat("SATURN_CHECKPOINT_DAYS", 100)
restart     = getenv("SATURN_RESTART", "")
prefix      = getenv("SATURN_OUTPUT", "saturn_emergent_jets")

use_gpu && @eval using CUDA
arch = use_gpu ? GPU() : CPU()

grid_name in ("yinyang", "latlon") || error("SATURN_GRID must be yinyang or latlon; got $grid_name.")
const panels = grid_name == "yinyang"

# ## Saturn
#
# The mean radius and planetocentric latitudes, as in the experiments with the observed winds.

const radius = 58232kilometers
const Ω = 2π / (10hours + 39minutes + 22.4seconds)
const g = 10.44
const f₀ = 2Ω * sind(74) # the latitude of FI17's channel

# ## Two layers
#
# Two z-levels, by default of equal thickness h, carry u, v and a buoyancy b, uniform at the start in each level.
# Moving fluid through the interface stretches the layers as in a two-layer model in which each layer has the
# deformation radius L_d, with L_d² = Δb h / (2 f²) and Δb = b₁ - b₂. FI17 use λ = 1/L_d = 10⁻³ km⁻¹. Since Δb is
# uniform, L_d grows towards the equator as 1/f. Only the free surface feels the value of h. It has
# to be large for a stable split-explicit scheme, and 2,000 km puts the free surface's own
# deformation radius, √(2gh)/f, at 20,000 km.

const h = layer_thickness
const Δb = 2 * (f₀ * L_d)^2 / h
const h_deep = deep_thickness * h # the lower layer, at the equator

# Angular momentum is not conserved where the two panels of the Yin-Yang grid meet. With strong eddies that can exert a torque as large as
# the drag on the jets. The latitude-longitude grid has no such joins. It ends at walls, and it needs a shorter time step.

vertical = (halo = (5, 5, 5), radius, z = [-h - h_deep, -h, 0])
grid = panels ? YinYangGrid(arch; size = (3Nφ, Nφ, 2), vertical...) :
                LatitudeLongitudeGrid(arch; size = (4Nφ, round(Int, 2wall / 90 * Nφ), 2), longitude = (-180, 180), latitude = (-wall, wall), vertical...)

# If the lower layer is thinner towards the poles, fluid that moves poleward in it is squeezed, which acts as an extra β in that layer
# alone. FI17 need such a β for a polar jet as strong as Saturn's. With a thickness that falls as exp(-γ sin²φ) it is 2γ sin²φ times the
# planetary β. With γ = 1.6, which leaves a fifth of the thickness at the poles, that is 1.6 times the planetary one at 45° and 3 times at 74°,
# where FI17 use 8.8. The lower layer's own deformation radius shrinks as the square root of its thickness. Where that layer is much thinner than
# the upper one, it hardly acts on it, so a strong effect needs a lower layer that is thicker than the upper one at low latitudes.

const γ = -log(1 - deep_thinning)
if deep_thinning > 0
    grid = ImmersedBoundaryGrid(grid, PartialCellBottom((λ, φ) -> -h - h_deep * exp(-γ * sind(φ)^2), 0.01))
end

# The time step resolves internal gravity waves, at most as fast as f₀ L_d, on a wind of up to
# 200 m/s. The external gravity waves are substepped.

Δx_min = radius * deg2rad(90 / Nφ) * cosd(panels ? 47 : wall - 45 / Nφ)
Δt = getfloat("SATURN_DT", 0.5 * Δx_min / (f₀ * L_d + 200))
substeps = max(5, ceil(Int, 2Δt * sqrt(g * (h + h_deep)) / (0.7 * Δx_min)))
free_surface = SplitExplicitFreeSurface(; substeps, gravitational_acceleration = g, extend_halos = false)

# Vertical advection is centred, because upwinding between two levels would mix the stratification away.
# Horizontal advection is WENO, with no other small-scale dissipation. The vector-invariant form, which the Yin-Yang grid needs, exerts a
# small torque of its own. The flux form does so much less.

weno = WENOVectorInvariant(order = 5)
vector_invariant = VectorInvariant(vorticity_scheme = weno.vorticity_scheme,
                                     vorticity_stencil = weno.vorticity_stencil,
                                     vertical_advection_scheme = Centered(),
                                     kinetic_energy_gradient_scheme = weno.kinetic_energy_gradient_scheme,
                                     divergence_scheme = weno.divergence_scheme,
                                     upwinding = weno.upwinding)
flux_form = FluxFormAdvection(WENO(order = 5), WENO(order = 5), Centered())

model = HydrostaticFreeSurfaceModel(grid; free_surface, tracer_advection = flux_form,
                                    momentum_advection = panels ? vector_invariant : flux_form,
                                    buoyancy = BuoyancyTracer(), tracers = :b,
                                    coriolis = HydrostaticSphericalCoriolis(rotation_rate = Ω),
                                    timestepper = :SplitRungeKutta3)

u, v, w = model.velocities
b = model.tracers.b
η = model.free_surface.displacement

# The parts of a field on each panel

regions(field) = panels ? [getregion(field, r) for r in 1:number_of_regions(grid)] : [field]

# A solid-body rotation of 1 m/s at the equator, in the panels' own directions, is needed below.

set!(model, u = (λ, φ, z) -> cosd(φ), v = 0)
solid_body = (u = similar(u), v = similar(v))
for name in keys(solid_body), (S, V) in zip(regions(solid_body[name]), regions(model.velocities[name]))
    parent(S) .= parent(V)
end

# The lower layer's buoyancy is zero, so that a sloping bottom makes no pressure gradient at rest.

set!(model, u = 0, v = 0, b = (λ, φ, z) -> z > -h ? Δb : 0.0)

simulation = Simulation(model; Δt, stop_time = stop_days * days)
panels && add_conservation_fixer!(simulation)

# ## Stirring and damping
#
# Every few steps the upper layer gets a random, non-divergent kick: a sum of all spherical harmonics with degrees
# close to ℓ, with independent amplitudes of equal variance. That makes it statistically the same everywhere on the planet and in
# every direction, and it is white in time. By default the harmonics with m = 0, 1 in 2ℓ + 1 of them, are left out, so the
# stirring never pushes the zonal mean itself. `SATURN_STIR_ZONAL=true` keeps them, for exact isotropy.

# On the latitude-longitude grid the stirring fades out over the last 5° before the walls, so that it pushes nothing through them.

fade(φ) = panels ? 1.0 : sind(90 * clamp((wall - abs(φ)) / 5, 0, 1))^2

# It can be stronger near the equator. Liu & Schneider (2010) argue that there convection excites Rossby waves most, and that the waves that leave
# the equator make its jet. The power far from the equator stays `SATURN_STIR_POWER`, so the planet's mean power, which `RingForcing` takes, grows.

power_profile(φ) = 1 + (equator_boost - 1) * 2.0^(-(φ / equator_width)^2)
stirring_envelope(λ, φ) = fade(φ) * sqrt(power_profile(φ))

latitudes = -90:0.01:90
mean_power = stir_power * sum(φ -> power_profile(φ) * cosd(φ), latitudes) / sum(cosd, latitudes)

stirring = RingForcing(grid; forcing_wavenumber = stir_degree, width = stir_width, envelope = panels && equator_boost == 1 ? nothing : stirring_envelope,
                       energy_injection_rate = mean_power, rng = Xoshiro(hash((seed, restart))))

stir_zonal || let column = 1
    for ℓ in max(1, stir_degree - stir_width):(stir_degree + stir_width)
        foreach(B -> view(B, :, column) .= 0, stirring.bases)
        column += 2ℓ + 1
    end
end

function kick!(velocity, force, α)
    k = 5 + 2 # the upper level, below the halo
    for (U, F) in zip(regions(velocity), regions(force))
        view(parent(U), :, :, k) .+= α .* view(parent(F), :, :, k)
    end
    return nothing
end

# The eddies' winds and buoyancy decay at one rate, so their potential vorticity does too, as in FI17. The zonal mean
# comes from a remapping to latitudes and longitudes and back. That smooths a jet slightly. If the damping took
# this for an eddy, it would weaken the jets, so the mean is corrected by the error of remapping it once more.

const zonal_mean = ZonalMean()
means  = (u = similar(u), v = similar(v), b = similar(b))
means² = (u = similar(u), v = similar(v), b = similar(b))

function zonal_means!()
    project_vector!(means.u, means.v, zonal_mean, u, v)
    project_vector!(means².u, means².v, zonal_mean, means.u, means.v)
    project!(means.b, zonal_mean, b)
    project!(means².b, zonal_mean, means.b)
    for name in keys(means), (m, m²) in zip(regions(means[name]), regions(means²[name]))
        parent(m) .= 2 .* parent(m) .- parent(m²)
    end
    return nothing
end

function damp!(field, mean, eddy_factor, mean_factor)
    for (F, M) in zip(regions(field), regions(mean))
        parent(F) .= eddy_factor .* parent(F) .+ (mean_factor - eddy_factor) .* parent(M)
    end
    return nothing
end

# Drag in the lower layer alone stands for the magnetic drag deep in the planet. A column parallel to the rotation axis
# reaches that depth only outside some latitude, so the drag can be left out near the equator (Liu & Schneider 2010, J. Atmos. Sci. 67,
# 3652–3672, with 1/(100 days) poleward of 33°). It changes from none to full over about 5° of latitude.

const deep_drag = isfinite(deep_days)
const τ = split_steps * Δt
drag_rate(λ, φ, z) = z > -h ? 0.0 : (drag_free > 0 ? (1 + tanh((abs(φ) - drag_free) / 2.5)) / 2 : 1.0) / (deep_days * days)
drag_rates = (u = similar(u), v = similar(v))
deep_drag && foreach(rate -> (set!(rate, drag_rate); fill_halo_regions!(rate)), drag_rates)

function drag!(field, rate)
    for (F, R) in zip(regions(field), regions(rate))
        interior(F) .*= exp.(-τ .* interior(R))
    end
    return nothing
end

# Apart from that drag, no torque acts on the planet, but the discrete momentum advection exerts one, and with an undamped
# zonal mean it adds up: without a correction the whole planet slowly spins up eastward. So the angular momentum, of the
# wind and of the displaced mass, is held at zero, plus what the deep drag has added. That is done by removing a solid-body
# rotation, u = U cos φ, together with the surface displacement in balance with it, η = (Ωa/g) U (cos²φ - ⟨cos²φ⟩). What has
# been removed is logged.

area_mean(operation) = (a = Field(Average(operation)); compute!(a); first(Array(interior(getregion(a, 1)))))

cos²φ = CenterField(grid)
displacement = CenterField(grid) # η, which is at the surface, moved to the cell centres
set!(cos²φ, (λ, φ, z) -> cosd(φ)^2)

# Means over the volume weight each column by its depth. The surface displacement needs a mean over the surface, which the upper
# level gives, because its thickness is uniform.

upper = CenterField(grid)
set!(upper, (λ, φ, z) -> z > -h ? 1.0 : 0.0)
const upper_share = area_mean(upper)
const mean_depth = h / upper_share
surface_mean(operation) = area_mean(operation * upper) / upper_share

# Angular momentum of the wind and of the mass per unit of U. On the whole sphere ⟨cos²φ⟩ = 2/3, with a variance of 4/45.

const mean_cos²φ = surface_mean(cos²φ)
const spin_inertia = area_mean(solid_body.u^2) + area_mean(solid_body.v^2) +
                     (Ω * radius)^2 / (g * mean_depth) * (surface_mean(cos²φ * cos²φ) - mean_cos²φ^2)

spin_removed = Ref(0.0) # m/s at the equator
spin_due = Ref(0.0) # what the deep drag has added, also in m/s

# The total angular momentum, as the solid-body rotation that would carry it

function total_spin()
    for (D, E) in zip(regions(displacement), regions(η))
        interior(D) .= view(interior(E), :, :, 1:1)
    end
    relative = area_mean(u * solid_body.u) + area_mean(v * solid_body.v)
    planetary = Ω * radius * surface_mean(displacement * cos²φ) / mean_depth
    return (relative + planetary) / spin_inertia
end

function fix_angular_momentum!()
    spin = total_spin() - spin_due[]
    for name in keys(solid_body), (V, S) in zip(regions(model.velocities[name]), regions(solid_body[name]))
        parent(V) .-= spin .* parent(S)
    end
    for (E, C) in zip(regions(η), regions(cos²φ))
        interior(E) .-= spin * Ω * radius / g .* (view(interior(C), :, :, 1:1) .- mean_cos²φ)
    end
    spin_removed[] += spin
    return nothing
end

function stir_and_damp!(sim)
    eddy_factor, mean_factor = exp(-τ / (eddy_days * days)), exp(-τ / (mean_days * days))
    zonal_means!()
    damp!(u, means.u, eddy_factor, mean_factor)
    damp!(v, means.v, eddy_factor, mean_factor)
    damp!(b, means.b, eddy_factor, 1)

    if deep_drag
        before = total_spin()
        drag!(u, drag_rates.u)
        drag!(v, drag_rates.v)
        spin_due[] += total_spin() - before
    end

    draw!(stirring)
    kick!(u, stirring.fu, sqrt(τ))
    kick!(v, stirring.fv, sqrt(τ))
    fix_angular_momentum!()

    fill_halo_regions!((u, v))
    fill_halo_regions!(b)
    ## The free surface keeps its own copy of the depth-integrated transport, which would undo half of each kick
    reconcile_free_surface!(sim.model.free_surface, grid, sim.model.clock, sim.model.velocities)
    return nothing
end

add_callback!(simulation, stir_and_damp!, IterationInterval(split_steps))

# ## Restart files

prognostic = (; u, v, b, η)

function save_state(sim)
    filename = @sprintf("%s_restart_day%05d.jld2", prefix, round(Int, time(sim) / days))
    jldopen(filename, "w") do file
        file["time"] = time(sim)
        for name in keys(prognostic), (r, F) in enumerate(regions(prognostic[name]))
            file["$name/$r"] = Array(parent(F))
        end
    end
    return nothing
end

if !isempty(restart)
    jldopen(restart) do file
        model.clock.time = file["time"]
        for name in keys(prognostic), (r, F) in enumerate(regions(prognostic[name]))
            copyto!(parent(F), file["$name/$r"])
        end
    end
    reconcile_free_surface!(model.free_surface, grid, model.clock, model.velocities)
end

deep_drag && (spin_due[] = total_spin()) # not zero after a restart

isfinite(checkpoint_days) && add_callback!(simulation, save_state, TimeInterval(checkpoint_days * days))

# ## Output
#
# On a latitude-longitude grid: often, zonal means of both layers, with the eddies' momentum flux and energy;
# more rarely, maps of the relative vorticity, buoyancy and winds.

@inline ζᶜᶜᶜ(i, j, k, grid, u, v) = ℑxyᶜᶜᵃ(i, j, k, grid, ζ₃ᶠᶠᶜ, u, v)
ζ = Field(KernelFunctionOperation{Center, Center, Center}(ζᶜᶜᶜ, grid, u, v))

centred(field) = Field(@at (Center, Center, Center) 1 * field)
uₑ, vₙ = panels ? remapped_field((u, v)) : (centred(u), centred(v))
bₑ, ζₑ = panels ? (remapped_field(b), remapped_field(ζ)) : (centred(b), ζ)
average(operand) = Field(Average(operand, dims = 1))

simulation.output_writers[:means] =
    JLD2Writer(model, (u = average(uₑ), v = average(vₙ), b = average(bₑ), uv = average(uₑ * vₙ), uu = average(uₑ * uₑ), vv = average(vₙ * vₙ));
               filename = prefix * "_means.jld2", schedule = TimeInterval(means_days * days), overwrite_files = true)

simulation.output_writers[:fields] =
    JLD2Writer(model, (ζ = ζₑ, b = bₑ, u = uₑ, v = vₙ); filename = prefix * "_fields.jld2",
               schedule = TimeInterval(fields_days * days), array_type = Array{Float32}, overwrite_files = true)

@inline stratificationᶜᶜᶜ(i, j, k, grid, b) = @inbounds b[i, j, 2] - b[i, j, 1]
stratification = Field(KernelFunctionOperation{Center, Center, Center}(stratificationᶜᶜᶜ, grid, b))

wall_clock = Ref(time_ns())

function progress(sim)
    elapsed = 1e-9 * (time_ns() - wall_clock[])
    wall_clock[] = time_ns()
    foreach(compute!, (stratification, uₑ))
    ū = Array(interior(compute!(average(uₑ)), 1, :, :))
    @info @sprintf("t = %.0f days, zonal-mean wind %.1f to %.1f m/s above and %.1f to %.1f below, max|u| = %.1f m/s, least static stability %.2f, spurious rotation removed so far %.3f m/s, wall %s",
                   time(sim) / days, extrema(ū[:, 2])..., extrema(ū[:, 1])..., maximum(abs, u), minimum(stratification) / Δb, spin_removed[], prettytime(elapsed))
    flush(stderr) # so that the log of a running job is up to date
    isfinite(maximum(abs, u)) || error("the run blew up")
    return nothing
end

add_callback!(simulation, progress, TimeInterval(10days))

@info @sprintf("%s: L_d = %.0f km, %sstirring at ℓ = %d ± %d (%.0f km) with %.1e W/kg (%g times that at the equator, down to half the excess at %g°), eddies damped over %g days, zonal-mean wind over %g days, deep winds over %g days beyond %g° latitude, deep layer %g times as thick as the upper one and thinned by %g at the poles, Δt = %.0f s, %d substeps, stir every %d steps",
               summary(grid), L_d / 1e3, stir_zonal ? "isotropic " : "", stir_degree, stir_width, 2π * radius / stir_degree / 1e3, stir_power, equator_boost, equator_width, eddy_days, mean_days, deep_days, drag_free, deep_thickness, deep_thinning, Δt, substeps, split_steps)

run!(simulation)
