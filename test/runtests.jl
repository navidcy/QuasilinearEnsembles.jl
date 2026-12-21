using QuasilinearEnsembles
using Oceananigans
using Test

# Set QLE_ARCH=GPU (with CUDA loaded) to run the suite on a GPU, as gadi/gpu_tests.jl does.
const arch = get(ENV, "QLE_ARCH", "CPU") == "GPU" ? GPU() : CPU()

polar_cap(arch; Nλ=32, Nφ=16) = LatitudeLongitudeGrid(arch;
                                                    size = (Nλ, Nφ, 1),
                                                    longitude = (0, 360),
                                                    latitude = (60, 85),
                                                    z = (-1, 0),
                                                    topology = (Periodic, Bounded, Bounded))

@testset "QuasilinearEnsembles" begin
    @testset "Projections" begin
        grid = polar_cap(arch)
        f   = CenterField(grid)
        Pf  = CenterField(grid)
        PPf = CenterField(grid)
        set!(f, (λ, φ, z) -> cosd(φ) + sind(3λ) * sind(2φ))

        @testset "ZonalMean is idempotent and removes wavy parts" begin
            project!(Pf, ZonalMean(), f)
            project!(PPf, ZonalMean(), Pf)
            @test maximum(abs, interior(PPf) .- interior(Pf)) < 1e-12
            # Zonal mean of cos φ + sin 3λ sin 2φ is cos φ at each latitude.
            φ = φnodes(grid, Center())
            @test maximum(abs, interior(Pf, 1, :, 1) .- cosd.(φ)) < 1e-12
        end

        @testset "complement! leaves no coherent part" begin
            g = CenterField(grid)
            set!(g, f)
            complement!(g, ZonalMean(), Pf)
            project!(PPf, ZonalMean(), g)
            @test maximum(abs, interior(PPf)) < 1e-12
        end

        @testset "EnsembleMean is the identity on a single field" begin
            project!(Pf, EnsembleMean(), f)
            @test interior(Pf) == interior(f)
        end
    end

    @testset "ZonalCutoff and RotationalAverage" begin
        grid = polar_cap(arch; Nλ = 36)
        a(φ) = cosd(φ)
        b(φ) = sind(2φ)
        modes = Dict(0 => (λ, φ) -> a(φ), 1 => (λ, φ) -> b(φ) * cosd(λ + 10),
                     2 => (λ, φ) -> a(φ) * sind(2λ), 3 => (λ, φ) -> b(φ) * cosd(3λ - φ),
                     6 => (λ, φ) -> 0.5 * sind(6λ + 2φ), 9 => (λ, φ) -> 0.3 * a(φ) * cosd(9λ))
        total(ms) = (λ, φ, z) -> sum(modes[m](λ, φ) for m in ms; init = 0.0)

        for loc in ((Center, Center, Center), (Face, Center, Center), (Center, Face, Center))
            f, Pf, PPf, expected = (Field{loc...}(grid) for _ in 1:4)
            set!(f, total(keys(modes)))

            for (P, kept) in ((ZonalCutoff(0), (0,)), (ZonalCutoff(2), (0, 1, 2)), (ZonalCutoff(6), (0, 1, 2, 3, 6)),
                              (RotationalAverage(3), (0, 3, 6, 9)), (RotationalAverage(6), (0, 6)),
                              (RotationalAverage(1), keys(modes)))
                project!(Pf, P, f)
                set!(expected, total(kept))
                @test maximum(abs, interior(Pf) .- interior(expected)) < 1e-12
                project!(PPf, P, Pf)
                @test maximum(abs, interior(PPf) .- interior(Pf)) < 1e-12
            end

            project!(Pf, ZonalCutoff(0), f)
            project!(PPf, ZonalMean(), f)
            @test maximum(abs, interior(Pf) .- interior(PPf)) < 1e-12
        end

        @testset "Self-adjoint in the area-weighted inner product" begin
            f, g, Pf, Pg = (CenterField(grid) for _ in 1:4)
            set!(f, total(keys(modes)))
            set!(g, (λ, φ, z) -> sind(3λ + φ) + cosd(6λ) * sind(φ) + cosd(7λ))
            A = Array(interior(compute!(Field(KernelFunctionOperation{Center, Center, Center}(Oceananigans.Operators.Azᶜᶜᶜ, grid)))))
            for P in (ZonalCutoff(3), RotationalAverage(3))
                project!(Pf, P, f)
                project!(Pg, P, g)
                f_, g_, Pf_, Pg_ = (Array(interior(q)) for q in (f, g, Pf, Pg))
                @test sum(A .* Pf_ .* g_) ≈ sum(A .* f_ .* Pg_) rtol = 1e-12
            end
        end

        @test_throws ArgumentError ZonalCutoff(-1)
        @test_throws ArgumentError RotationalAverage(0)
        f = CenterField(grid)
        @test_throws ArgumentError project!(similar(f), ZonalCutoff(18), f)
        @test_throws ArgumentError project!(similar(f), RotationalAverage(5), f)
        @test summary(ZonalCutoff(2)) == "ZonalCutoff(2)"
        @test summary(RotationalAverage(6)) == "RotationalAverage(6)"
    end

    @testset "Projections on YinYangGrid" begin
        using Oceananigans.MultiRegion: getregion, number_of_regions
        grid = YinYangGrid(arch; size=(48, 16, 1), z=(-1, 0))
        f  = CenterField(grid)
        Pf = CenterField(grid)
        set!(f, (λ, φ, z) -> cosd(φ) + sind(3λ) * sind(2φ))

        project!(Pf, EnsembleMean(), f)
        @test all(interior(getregion(Pf, r)) == interior(getregion(f, r)) for r in 1:number_of_regions(grid))

        complement!(f, EnsembleMean(), Pf)
        @test all(maximum(abs, interior(getregion(f, r))) == 0 for r in 1:number_of_regions(grid))

    end

    @testset "Zonal and rotational projections on YinYangGrid" begin
        using Oceananigans.MultiRegion: getregion, number_of_regions
        arrays(f) = [Array(interior(getregion(f, r))) for r in 1:number_of_regions(f.grid)]
        max_difference(a, b) = maximum(maximum(abs, x .- y) for (x, y) in zip(arrays(a), arrays(b)))

        # Smooth on the sphere: zonal wavenumber m comes with cos^m φ.
        Z(λ, φ, z)  = sind(φ)^2
        W3(λ, φ, z) = cosd(φ)^3 * sind(3λ)
        W6(λ, φ, z) = cosd(φ)^6 * cosd(6λ + 20)
        cases = ((ZonalMean(), (λ, φ, z) -> Z(λ, φ, z)),
                 (ZonalCutoff(3), (λ, φ, z) -> Z(λ, φ, z) + W3(λ, φ, z)),
                 (RotationalAverage(6), (λ, φ, z) -> Z(λ, φ, z) + W6(λ, φ, z)))

        # Interpolation errors at two resolutions: they must be small and fall at second order.
        errors = map((16, 32)) do Nφ
            grid = YinYangGrid(arch; size = (3Nφ, Nφ, 1), z = (-1, 0))
            f, Pf, PPf, expected = (CenterField(grid) for _ in 1:4)
            set!(f, (λ, φ, z) -> Z(λ, φ, z) + W3(λ, φ, z) + W6(λ, φ, z))
            map(cases) do (P, kept)
                project!(Pf, P, f)
                set!(expected, kept)
                project!(PPf, P, Pf)
                (error = max_difference(Pf, expected), idempotency = max_difference(PPf, Pf))
            end
        end
        @info "Yin-Yang projection errors (Nφ = 16, 32)" errors
        for (coarse, fine) in zip(errors...)
            @test coarse.error < 0.05
            @test fine.error < coarse.error / 3
            @test fine.idempotency < coarse.idempotency / 3
        end

        @testset "Velocities are projected as vectors" begin
            grid = YinYangGrid(arch; size = (96, 32, 1), z = (-1, 0))
            model = HydrostaticFreeSurfaceModel(grid; momentum_advection = VectorInvariant(),
                                                free_surface = ExplicitFreeSurface(), buoyancy = nothing, tracers = ())
            u, v = model.velocities
            U, V, Pu, Pv = similar(u), similar(v), similar(u), similar(v)

            # A solid-body rotation is zonal; in the Yang panel it has both panel components.
            set!(model, u = (λ, φ, z) -> 10cosd(φ), v = (λ, φ, z) -> 0)
            QuasilinearEnsembles.copy_data!(U, u)
            QuasilinearEnsembles.copy_data!(V, v)

            set!(model, u = (λ, φ, z) -> 10cosd(φ) + cosd(φ)^2 * sind(φ) * sind(4λ),
                        v = (λ, φ, z) -> cosd(φ)^2 * cosd(4λ))
            project_vector!(Pu, Pv, ZonalMean(), u, v)
            @test max_difference(Pu, U) < 3e-3 * 10
            @test max_difference(Pv, V) < 3e-3 * 10

            # Removing the zonal part leaves only the wave, whose panel components stay below 1.
            complement_vector!(u, v, ZonalMean(), Pu, Pv)
            @test maximum(maximum(abs, x) for x in arrays(u)) < 1.05
        end
    end

    include("test_linearized_advection.jl")
    include("test_stochastic_forcing.jl")
    include("test_ensemble_model.jl")
end
