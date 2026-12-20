using Oceananigans
using Oceananigans.TimeSteppers: update_state!  # also computes the momentum tendencies
using Oceananigans.MultiRegion: getregion, number_of_regions, MultiRegionGrids
using QuasilinearEnsembles
using Test

shallow_water_model(grid, advection) =
    HydrostaticFreeSurfaceModel(grid;
                                momentum_advection = advection,
                                coriolis = HydrostaticSphericalCoriolis(),
                                free_surface = ExplicitFreeSurface(gravitational_acceleration = 10),
                                buoyancy = nothing,
                                tracers = ())

# Background (coherent) flow: a jet plus a wave, so that both U and V are nonzero.
U(λ, φ, z) = 20 * cosd(φ)^2 + 3 * sind(2λ) * sind(φ)
V(λ, φ, z) = 4 * sind(3λ) * cosd(φ)
H(λ, φ, z) = 0.2 * cosd(2λ) * sind(φ)

# Eddy perturbation.
u′(λ, φ, z) = sind(5λ) * cosd(3φ) + 0.3 * cosd(7λ)
v′(λ, φ, z) = cosd(4λ) * sind(2φ)
η′(λ, φ, z) = 0.01 * sind(6λ) * cosd(φ)

function set_state!(model, δ)
    set!(model, u = (λ, φ, z) -> U(λ, φ, z) + δ * u′(λ, φ, z),
                v = (λ, φ, z) -> V(λ, φ, z) + δ * v′(λ, φ, z),
                η = (λ, φ, z) -> H(λ, φ, z) + δ * η′(λ, φ, z))
    update_state!(model)
    return model
end

regional_interiors(f) = f.grid isa MultiRegionGrids ?
    [interior(getregion(f, r)) for r in 1:number_of_regions(f.grid)] : [interior(f)]

function max_rel_diff(a, b)
    num = maximum(maximum(abs, x .- y) for (x, y) in zip(regional_interiors(a), regional_interiors(b)))
    den = maximum(maximum(abs, y) for y in regional_interiors(b))
    return num / den
end

"""
Compare the tendency of a member model with `Linearized` advection against the centred
finite difference of the full nonlinear tendency about the background state. Because the
advection is bilinear and every other term is linear, the two agree to round-off.
"""
function linearization_error(grid; scheme = VectorInvariant(), δ = 1)
    background = shallow_water_model(grid, scheme)
    set!(background, u = U, v = V, η = H)
    update_state!(background)

    member = shallow_water_model(grid, Linearized(scheme, background.velocities))
    set!(member, u = u′, v = v′, η = η′)
    update_state!(member)

    plus  = set_state!(shallow_water_model(grid, scheme), +δ)
    minus = set_state!(shallow_water_model(grid, scheme), -δ)

    errors = map((:u, :v)) do name
        G_member = member.timestepper.Gⁿ[name]
        G_plus   = plus.timestepper.Gⁿ[name]
        G_minus  = minus.timestepper.Gⁿ[name]

        G_fd = similar(G_member)
        set_finite_difference!(G_fd, G_plus, G_minus, δ)
        max_rel_diff(G_member, G_fd)
    end

    # Guard against a vacuous pass: the advective part of the member tendency must be
    # a large fraction of the whole, so that dropping or mis-wiring the background flow
    # would show up as an O(1) error above.
    no_advection = shallow_water_model(grid, nothing)
    set!(no_advection, u = u′, v = v′, η = η′)
    update_state!(no_advection)
    advective_fraction = max_rel_diff(member.timestepper.Gⁿ.u, no_advection.timestepper.Gⁿ.u)

    return (; u = errors[1], v = errors[2], advective_fraction), member
end

function set_finite_difference!(out, plus, minus, δ)
    if out.grid isa MultiRegionGrids
        for r in 1:number_of_regions(out.grid)
            interior(getregion(out, r)) .= (interior(getregion(plus, r)) .- interior(getregion(minus, r))) ./ 2δ
        end
    else
        interior(out) .= (interior(plus) .- interior(minus)) ./ 2δ
    end
    return out
end

@testset "Linearized momentum advection" begin
    cap = LatitudeLongitudeGrid(size = (48, 24, 1),
                                longitude = (0, 360),
                                latitude = (55, 85),
                                z = (-1000, 0),
                                halo = (4, 4, 4),
                                topology = (Periodic, Bounded, Bounded))

    for scheme in (VectorInvariant(), Centered())
        @testset "Polar cap, $(summary(scheme))" begin
            err, member = linearization_error(cap; scheme)
            @info "Linearization error on polar cap with $(summary(scheme))" err
            @test err.u < 1e-12
            @test err.v < 1e-12
            @test err.advective_fraction > 0.01

            # The member model also time-steps.
            time_step!(member, 1)
            @test member.clock.iteration == 1
        end
    end

    @testset "Yin-Yang, VectorInvariant" begin
        yy = YinYangGrid(size = (48, 16, 1), z = (-1000, 0))
        err, member = linearization_error(yy; scheme = VectorInvariant())
        @info "Linearization error on Yin-Yang" err
        @test err.u < 1e-12
        @test err.v < 1e-12
        @test err.advective_fraction > 0.01
        time_step!(member, 1)
        @test member.clock.iteration == 1
    end
end
