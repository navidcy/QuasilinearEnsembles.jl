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
end
