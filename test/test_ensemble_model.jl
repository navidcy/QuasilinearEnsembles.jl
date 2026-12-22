using Oceananigans
using Oceananigans.Advection: EnergyConserving
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.MultiRegion: getregion, number_of_regions, MultiRegionGrids
using Oceananigans.MultiRegion: latitude_longitude_grid, remap!, yin_yang_remapping
using Oceananigans.Operators: δxᶜᶠᶜ, δyᶠᶜᶜ, Δxᶜᶠᶜ, Δyᶠᶜᶜ
using Oceananigans.TimeSteppers: update_state!
using QuasilinearEnsembles
using QuasilinearEnsembles: LockstepUpdate
using Test
using Random

model_kwargs = (free_surface = ExplicitFreeSurface(gravitational_acceleration = 10),
                coriolis = HydrostaticSphericalCoriolis(),
                buoyancy = nothing,
                tracers = ())

# Energy-conserving vector-invariant advection: with non-divergent velocities it
# conserves kinetic energy exactly, so the quasilinear energy transfer cancels exactly.
energy_conserving = VectorInvariant(vorticity_scheme = EnergyConserving())

latlon_grid() = LatitudeLongitudeGrid(arch; size = (48, 24, 1), longitude = (0, 360),
                                      latitude = (-80, 80), z = (-1, 0))

# Non-divergent velocities from a streamfunction at cell corners.
@inline u_from_ψ(i, j, k, grid, ψ) = - δyᶠᶜᶜ(i, j, k, grid, ψ) / Δyᶠᶜᶜ(i, j, k, grid)
@inline v_from_ψ(i, j, k, grid, ψ) = + δxᶜᶠᶜ(i, j, k, grid, ψ) / Δxᶜᶠᶜ(i, j, k, grid)

function set_streamfunction!(model, ψ_function)
    grid = model.grid
    ψ = Field{Face, Face, Center}(grid)
    set!(ψ, ψ_function)
    fill_halo_regions!(ψ)
    if grid isa MultiRegionGrids  # panel by panel: the difference is coordinate free
        u, v = model.velocities
        for r in 1:number_of_regions(grid)
            panel, ψr = getregion(grid, r), getregion(ψ, r)  # CPU only: indexes arrays directly
            Nx, Ny, _ = size(panel)
            interior(getregion(u, r), :, :, 1) .= [u_from_ψ(i, j, 1, panel, ψr) for i in 1:Nx, j in 1:Ny]
            interior(getregion(v, r), :, :, 1) .= [v_from_ψ(i, j, 1, panel, ψr) for i in 1:Nx, j in 1:Ny]
        end
        fill_halo_regions!((u, v))
    else
        u = compute!(Field(KernelFunctionOperation{Face, Center, Center}(u_from_ψ, grid, ψ)))
        v = compute!(Field(KernelFunctionOperation{Center, Face, Center}(v_from_ψ, grid, ψ)))
        set!(model, u = u, v = v)
    end
    return model
end

# Vanishes at ±80°, so the meridional velocity is zero on the boundaries.
bump(φ) = sind(180 * (φ + 80) / 160)^2

# Eddies with tilted phase lines, so that they carry momentum flux.
eddy_streamfunction(n) = (λ, φ, z) -> 1e6 * bump(φ) * (sind((3 + n) * λ + 4φ + 40n) * cosd(2φ) +
                                                       0.5 * cosd(2λ) * sind(n * φ))
jet(λ, φ, z) = 20 * cosd(φ)^2 + 5 * sind(3φ)

# A non-divergent wave-3 pattern for non-zonal coherent flows.
coherent_wave(λ, φ, z) = 2e7 * bump(φ) * sind(3λ + 2φ)

function ensemble_with_eddies(; projection, advection = energy_conserving, ensemble_size = 3, wavy_coherent = false)
    model = EnsembleQLModel(latlon_grid(); ensemble_size, projection,
                            momentum_advection = advection, model_kwargs...)
    if wavy_coherent  # the jet plus a non-divergent wave 3
        set_streamfunction!(model.coherent, coherent_wave)
        U_jet = XFaceField(model.grid)
        set!(U_jet, jet)
        interior(model.coherent.velocities.u) .+= interior(U_jet)
    else
        set!(model.coherent, u = jet)
    end
    for (n, member) in enumerate(model.members)
        set_streamfunction!(member, eddy_streamfunction(n))
        set!(member, η = (λ, φ, z) -> 1e-3 * sind((3 + n) * λ) * cosd(φ))
    end
    initialize_ensemble!(model)
    return model
end

region_arrays(f) = f.grid isa MultiRegionGrids ?
    [Array(interior(getregion(f, r))) for r in 1:number_of_regions(f.grid)] : [Array(interior(f))]

max_abs(f) = maximum(maximum(abs, x) for x in region_arrays(f))

zonal_mean_size(f) = (x = Array(interior(f)); maximum(abs, sum(x, dims = 1) ./ size(x, 1)))
zonal_anomaly_size(f) = (x = Array(interior(f)); maximum(abs, x .- sum(x, dims = 1) ./ size(x, 1)))

@testset "EnsembleQLModel" begin

    @testset "Construction" begin
        grid = latlon_grid()
        model = EnsembleQLModel(grid; ensemble_size = 4, model_kwargs...)
        @test length(model.members) == 4
        @test model.clock === model.coherent.clock
        @test model.members[1].advection.momentum isa Linearized
        @test model.members[1].advection.momentum.background === model.coherent.velocities

        @test_throws ArgumentError EnsembleQLModel(grid; ensemble_size = 0, model_kwargs...)
        @test_throws ArgumentError EnsembleQLModel(grid; ensemble_size = 1, projection = EnsembleMean(), model_kwargs...)
        @test_throws ArgumentError EnsembleQLModel(grid; ensemble_size = 2, forcing = (; u = (args...) -> 0), model_kwargs...)
    end

    @testset "The eddy flux forces the coherent flow" begin
        model = ensemble_with_eddies(projection = ZonalMean())
        @test max_abs(model.eddy_flux.u) > 0

        # A standalone model in the same state, without the eddy flux.
        standalone = HydrostaticFreeSurfaceModel(model.grid; momentum_advection = energy_conserving, model_kwargs...)
        set!(standalone, u = model.coherent.velocities.u, v = model.coherent.velocities.v,
                         η = model.coherent.free_surface.displacement)
        update_state!(standalone)

        for name in (:u, :v)
            difference = Array(interior(model.coherent.timestepper.Gⁿ[name])) .-
                         Array(interior(standalone.timestepper.Gⁿ[name]))
            F = Array(interior(model.eddy_flux[name]))
            G = Array(interior(standalone.timestepper.Gⁿ[name]))
            @test maximum(abs, F) > 1e-6 * maximum(abs, G)  # the check below is not trivial
            @test maximum(abs, difference .- F) ≤ 1e-12 * maximum(abs, G)
        end
    end

    @testset "Advection only moves energy between the coherent flow and the eddies ($P)" for P in (ZonalMean(), EnsembleMean())
        model = ensemble_with_eddies(projection = P)
        transfer = advective_energy_transfer(model)
        @info "Energy transfer with $P" transfer
        @test abs(transfer.coherent) > 0
        @test abs(transfer.coherent + transfer.eddies) ≤ 1e-12 * abs(transfer.coherent)
    end

    @testset "Energy transfer with a non-zonal coherent flow ($P)" for P in (ZonalCutoff(3), RotationalAverage(3))
        model = ensemble_with_eddies(projection = P, wavy_coherent = true)
        U = model.coherent.velocities.u
        @test zonal_anomaly_size(U) > 0.1 * max_abs(U)  # the wave survived the projection
        transfer = advective_energy_transfer(model)
        @info "Energy transfer with $P" transfer
        @test abs(transfer.coherent) > 0
        @test abs(transfer.coherent + transfer.eddies) ≤ 1e-12 * abs(transfer.coherent)
    end

    @testset "GQL projection holds after time steps" begin
        P = ZonalCutoff(3)
        model = ensemble_with_eddies(projection = P, advection = VectorInvariant(), wavy_coherent = true)
        for _ in 1:3
            time_step!(model, 600)
        end
        for q in (model.coherent.velocities.u, model.coherent.velocities.v)
            scratch = similar(q)
            project!(scratch, P, q)
            @test maximum(abs, interior(scratch) .- interior(q)) ≤ 1e-12 * max_abs(q)
        end
        for member in model.members, q in (member.velocities.u, member.velocities.v)
            s = similar(q)
            project!(s, P, q)
            @test max_abs(s) ≤ 1e-12 * max_abs(q)
        end
    end

    @testset "The projection holds after time steps" begin
        model = ensemble_with_eddies(projection = ZonalMean(), advection = VectorInvariant())
        for _ in 1:3
            time_step!(model, 600)
        end
        @test model.clock.iteration == 3
        U = model.coherent.velocities
        @test zonal_anomaly_size(U.u) ≤ 1e-12 * max_abs(U.u)
        @test zonal_anomaly_size(U.v) ≤ 1e-12 * max(max_abs(U.v), max_abs(U.u))
        for member in model.members, q in (member.velocities.u, member.velocities.v, member.free_surface.displacement)
            @test zonal_mean_size(q) ≤ 1e-12 * max_abs(q)
        end

        model = ensemble_with_eddies(projection = EnsembleMean(), advection = VectorInvariant())
        for _ in 1:3
            time_step!(model, 600)
        end
        for name in (:u, :v)
            total = sum(Array(interior(member.velocities[name])) for member in model.members)
            @test maximum(abs, total) ≤ 1e-12 * max_abs(model.members[1].velocities[name])
        end
    end

    @testset "LockstepUpdate skips the tendency computation" begin
        model = ensemble_with_eddies(projection = ZonalMean())
        member = model.members[1]
        time_step!(model, 600)
        G = member.timestepper.Gⁿ.u
        G_before, u_before = Array(interior(G)), Array(interior(member.velocities.u))

        time_step!(member, 600; callbacks = LockstepUpdate())
        @test Array(interior(member.velocities.u)) != u_before
        @test Array(interior(G)) == G_before

        update_state!(member)
        @test Array(interior(G)) != G_before
    end

    # The lockstep step with a full `update_state!` at the end of each model's own step.
    function time_step_with_full_updates!(model, Δt)
        model.clock.iteration == 0 && initialize_ensemble!(model)
        for m in (model.members..., model.coherent)
            time_step!(m, Δt)
        end
        if !isnothing(model.stochastic_forcing)
            foreach(m -> apply_stochastic_forcing!(m, model.stochastic_forcing, Δt), model.members)
        end
        enforce_projection!(model)
        compute_eddy_flux!(model)
        foreach(update_state!, (model.coherent, model.members...))
    end

    @testset "LockstepUpdate does not change the results ($(nameof(typeof(grid))), $P, $(nameof(typeof(free_surface))))" for
        (grid, P, free_surface) in
            ((LatitudeLongitudeGrid(arch; size = (24, 12, 3), longitude = (0, 360), latitude = (-80, 80), z = (-1000, 0)),
              ZonalMean(), SplitExplicitFreeSurface(substeps = 20)),
             (YinYangGrid(arch; size = (48, 16, 3), z = (-1000, 0)), ZonalMean(), ExplicitFreeSurface(gravitational_acceleration = 1)))

        # Several layers and a buoyancy tracer, so that the vertical velocity and tracers matter.
        models = map((time_step!, time_step_with_full_updates!)) do step!
            forcing = RingForcing(grid; forcing_wavenumber = 3, energy_injection_rate = 1e-5, rng = Random.Xoshiro(4))
            model = EnsembleQLModel(grid; ensemble_size = 2, projection = P, stochastic_forcing = forcing,
                                    free_surface, coriolis = HydrostaticSphericalCoriolis(),
                                    buoyancy = BuoyancyTracer(), tracers = :b)
            set!(model.coherent, u = (λ, φ, z) -> 10 * cosd(φ) * (1 + z / 1000), v = (λ, φ, z) -> 0,
                                 b = (λ, φ, z) -> 1e-5 * z)
            for (n, member) in enumerate(model.members)
                set!(member, u = (λ, φ, z) -> cosd(φ)^3 * sind((1 + n) * λ) * cos(π * z / 1000), v = (λ, φ, z) -> 0,
                             b = (λ, φ, z) -> 1e-4 * cosd(φ)^3 * cosd((1 + n) * λ))
            end
            for _ in 1:4
                step!(model, 300)
            end
            model
        end

        @test max_abs(models[1].members[1].velocities.w) > 0
        for (a, b) in zip((models[1].coherent, models[1].members...), (models[2].coherent, models[2].members...))
            for (qa, qb) in ((a.velocities.u, b.velocities.u), (a.velocities.v, b.velocities.v),
                             (a.velocities.w, b.velocities.w), (a.tracers.b, b.tracers.b),
                             (a.free_surface.displacement, b.free_surface.displacement),
                             (a.timestepper.Gⁿ.u, b.timestepper.Gⁿ.u))
                @test all(isfinite, Iterators.flatten(region_arrays(qa)))
                @test region_arrays(qa) == region_arrays(qb)
            end
        end
        @test region_arrays(models[1].eddy_flux.u) == region_arrays(models[2].eddy_flux.u)
    end

    @testset "Without eddies the coherent flow evolves on its own" begin
        model = EnsembleQLModel(latlon_grid(); ensemble_size = 2, model_kwargs...)
        set!(model.coherent, u = jet)
        standalone = HydrostaticFreeSurfaceModel(model.grid; momentum_advection = VectorInvariant(), model_kwargs...)
        set!(standalone, u = jet)
        for _ in 1:3
            time_step!(model, 600)
            time_step!(standalone, 600)
        end
        @test max_abs(model.eddy_flux.u) == 0
        # Equal up to the round-off of the zonal-mean projection.
        @test Array(interior(model.coherent.velocities.u)) ≈ Array(interior(standalone.velocities.u)) rtol = 1e-13
    end

    @testset "Stochastic forcing excites the eddies only" begin
        grid = latlon_grid()
        forcing = RingForcing(grid; forcing_wavenumber = 8, energy_injection_rate = 1e-6, rng = Random.Xoshiro(1))
        model = EnsembleQLModel(grid; ensemble_size = 3, stochastic_forcing = forcing, model_kwargs...)
        set!(model.coherent, u = jet)
        time_step!(model, 600)
        for member in model.members
            @test max_abs(member.velocities.u) > 0
            @test zonal_mean_size(member.velocities.u) ≤ 1e-12 * max_abs(member.velocities.u)
        end
        @test zonal_anomaly_size(model.coherent.velocities.u) ≤ 1e-12 * max_abs(model.coherent.velocities.u)
    end

    @testset "YinYangGrid with ZonalMean" begin
        grid = YinYangGrid(arch; size = (48, 16, 1), z = (-1, 0))
        forcing = RingForcing(grid; forcing_wavenumber = 6, energy_injection_rate = 1e-6, rng = Random.Xoshiro(3))
        model = EnsembleQLModel(grid; ensemble_size = 2, projection = ZonalMean(),
                                stochastic_forcing = forcing, model_kwargs...)
        set!(model.coherent, u = (λ, φ, z) -> 10 * cosd(φ), v = (λ, φ, z) -> 0)
        for _ in 1:3
            time_step!(model, 600)
        end
        @test max_abs(model.eddy_flux.u) > 0
        @test all(isfinite, Iterators.flatten(region_arrays(model.coherent.velocities.u)))

        # The members hold no zonal mean, up to the interpolation error of the projection.
        u′, v′ = model.members[1].velocities
        su, sv = similar(u′), similar(v′)
        project_vector!(su, sv, ZonalMean(), u′, v′)
        @test max_abs(su) < 0.1 * max_abs(u′)
    end

    @testset "YinYangGrid with EnsembleMean" begin
        grid = YinYangGrid(arch; size = (48, 16, 1), z = (-1, 0))

        forcing = RingForcing(grid; forcing_wavenumber = 6, energy_injection_rate = 1e-6, rng = Random.Xoshiro(2))
        model = EnsembleQLModel(grid; ensemble_size = 3, projection = EnsembleMean(),
                                stochastic_forcing = forcing, model_kwargs...)
        set!(model.coherent, u = (λ, φ, z) -> 10 * cosd(φ))
        for _ in 1:3
            time_step!(model, 600)
        end

        @test max_abs(model.eddy_flux.u) > 0
        @test all(isfinite, Iterators.flatten(region_arrays(model.coherent.velocities.u)))
        for name in (:u, :v)
            total = [sum(Array(interior(getregion(member.velocities[name], r))) for member in model.members)
                     for r in 1:number_of_regions(grid)]
            @test maximum(maximum(abs, t) for t in total) ≤ 1e-12 * max_abs(model.members[1].velocities[name])
        end
    end

    @testset "A Yin-Yang run matches a lat-lon run in mid-latitudes" begin
        # The eddy-driven change of the zonal-mean zonal flow, from the same initial jet and
        # eddies, on a lat-lon grid (walls at ±80°) and on a Yin-Yang grid. Fields vanish
        # poleward of 75°, so the walls play no role.
        taper(φ) = abs(φ) < 75 ? cosd(90φ / 75)^2 : 0.0
        ψ_jet(λ, φ, z) = -2e7 * taper(φ) * sind(2φ)
        ψ_eddy(n) = (λ, φ, z) -> 2e6 * taper(φ) * sind((4 + n) * λ + 3φ + 40n) * cosd(φ)
        latitudes = vcat(-60:2.5:-20, 20:2.5:60)

        interpolate(x, y, t) = (j = searchsortedlast(x, t); w = (t - x[j]) / (x[j+1] - x[j]); (1 - w) * y[j] + w * y[j+1])

        function eastward_zonal_mean(model)
            grid, U = model.grid, model.coherent.velocities
            if grid isa MultiRegionGrids
                latlon = latitude_longitude_grid(grid; size = (4, 2) .* size(getregion(grid, 1), 2))
                uₑ, vₑ = CenterField(latlon), CenterField(latlon)
                remap!((uₑ, vₑ), (U.u, U.v), yin_yang_remapping(uₑ, (U.u, U.v)))
                u, φ = Array(interior(uₑ))[:, :, 1], φnodes(latlon, Center(), Center(), Center())
            else
                u, φ = Array(interior(U.u))[:, :, 1], φnodes(grid, Center(), Center(), Center())
            end
            ū = vec(sum(u, dims = 1)) ./ size(u, 1)
            return [interpolate(Array(φ), ū, t) for t in latitudes]
        end

        function eddy_driven_change(grid)
            final = map((true, false)) do eddies
                model = EnsembleQLModel(grid; ensemble_size = 2, projection = ZonalMean(),
                                        momentum_advection = VectorInvariant(), model_kwargs...)
                set_streamfunction!(model.coherent, ψ_jet)
                eddies && for (n, member) in enumerate(model.members)
                    set_streamfunction!(member, ψ_eddy(n))
                end
                initialize_ensemble!(model)
                for _ in 1:40
                    time_step!(model, 600)
                end
                eastward_zonal_mean(model)
            end
            return final[1] .- final[2]
        end

        rms(x) = sqrt(sum(abs2, x) / length(x))
        errors = map(((96, 16), (192, 32))) do (Nλ, Nφ)
            latlon = LatitudeLongitudeGrid(arch; size = (Nλ, Nλ ÷ 2, 1), longitude = (0, 360),
                                           latitude = (-80, 80), z = (-1, 0))
            yinyang = YinYangGrid(arch; size = (3Nφ, Nφ, 1), z = (-1, 0))
            a, b = eddy_driven_change(latlon), eddy_driven_change(yinyang)
            @test rms(a) > 0
            rms(a .- b) / rms(a)
        end
        @info "Yin-Yang versus lat-lon: relative rms difference of the eddy-driven mean-flow change" errors
        @test errors[2] < 0.15
        @test errors[2] < errors[1] / 2
    end
end
