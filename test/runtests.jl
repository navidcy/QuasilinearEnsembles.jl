using QuasilinearEnsembles
using Oceananigans
using Test

const arch = CPU()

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
                @test sum(A .* interior(Pf) .* interior(g)) ≈ sum(A .* interior(f) .* interior(Pg)) rtol = 1e-12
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

        @test_throws ArgumentError project!(Pf, ZonalMean(), f)
        @test_throws ArgumentError project!(Pf, ZonalCutoff(2), f)
        @test_throws ArgumentError project!(Pf, RotationalAverage(6), f)
    end

    include("test_linearized_advection.jl")
    include("test_stochastic_forcing.jl")
    include("test_ensemble_model.jl")
end
