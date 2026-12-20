using Oceananigans
using Oceananigans.Operators: Δyᶠᶜᶜ, Δxᶜᶠᶜ, Azᶜᶜᶜ
using QuasilinearEnsembles
using QuasilinearEnsembles: draw!, regions, normalized_legendre
using Random
using Statistics
using Test
using LinearAlgebra: eigen, I

# Largest discrete divergence of (fu, fv), relative to a typical |∂u/∂y|. Only interior
# cells are checked: on Yin-Yang the halos are interpolated from the other panel.
function relative_divergence(fu, fv)
    max_div = 0.0
    scale = 0.0
    for (u, v) in zip(regions(fu), regions(fv))
        g = u.grid
        Nx, Ny, _ = size(g)
        for j in 2:Ny-1, i in 2:Nx-1
            div = (Δyᶠᶜᶜ(i+1, j, 1, g) * u[i+1, j, 1] - Δyᶠᶜᶜ(i, j, 1, g) * u[i, j, 1] +
                   Δxᶜᶠᶜ(i, j+1, 1, g) * v[i, j+1, 1] - Δxᶜᶠᶜ(i, j, 1, g) * v[i, j, 1]) / Azᶜᶜᶜ(i, j, 1, g)
            max_div = max(max_div, abs(div))
            scale = max(scale, abs(u[i, j, 1]) / Δyᶠᶜᶜ(i, j, 1, g))
        end
    end
    return max_div / scale
end

rest_model(grid) = HydrostaticFreeSurfaceModel(grid; momentum_advection = nothing, coriolis = nothing,
                                               buoyancy = nothing, tracers = (),
                                               free_surface = ExplicitFreeSurface())

@testset "Stochastic forcing" begin
    @testset "Normalised associated Legendre functions" begin
        # Orthonormality on the sphere: ∫ P̄ₗᵐ P̄ₗ′ᵐ dμ = δₗₗ′ / 2π, by Gauss–Legendre quadrature.
        μ, w = let n = 40
            # Golub–Welsch nodes and weights
            β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
            J = zeros(n, n); for k in 1:n-1; J[k, k+1] = J[k+1, k] = β[k]; end
            λs, V = eigen(J)
            λs, 2 .* V[1, :] .^ 2
        end
        ℓmax = 12
        G = zeros(ℓmax + 1, ℓmax + 1)
        m = 3
        for (μq, wq) in zip(μ, w)
            P = normalized_legendre(ℓmax, μq)
            G .+= wq .* (P[:, m+1] * P[:, m+1]')
        end
        @test maximum(abs, G[m+1:end, m+1:end] .- Matrix(I, ℓmax - m + 1, ℓmax - m + 1) ./ 2π) < 1e-12
    end

    cap = LatitudeLongitudeGrid(size = (96, 24, 1), longitude = (0, 360), latitude = (60, 88),
                                z = (-1, 0), topology = (Periodic, Bounded, Bounded))
    yy = YinYangGrid(size = (96, 32, 1), z = (-1, 0))
    cap_envelope(λ, φ) = sind(180 * (φ - 60) / 28)^2

    ε = 1e-4
    for (name, grid, envelope) in (("polar cap", cap, cap_envelope), ("Yin-Yang", yy, nothing))
        @testset "$name" begin
            forcing = RingForcing(grid; forcing_wavenumber = 12, energy_injection_rate = ε,
                                  envelope, rng = Xoshiro(1))
            @test forcing.number_of_modes == 25 + 23 + 27  # ℓ = 11, 12, 13

            draw!(forcing)
            @test kinetic_energy(forcing.fu, forcing.fv) ≈ ε rtol = 1e-12
            @test relative_divergence(forcing.fu, forcing.fv) < 1e-12

            # Expected injection over many independent runs: E(nΔt) = ε n Δt.
            Δt, n, M = 10.0, 10, 40
            ratios = map(1:M) do _
                model = rest_model(grid)
                for _ in 1:n
                    apply_stochastic_forcing!(model, forcing, Δt)
                end
                kinetic_energy(model.velocities.u, model.velocities.v) / (ε * n * Δt)
            end
            @info "Injected / expected energy on $name" mean(ratios) std(ratios) / sqrt(M)
            @test abs(mean(ratios) - 1) < 4 * std(ratios) / sqrt(M)
        end
    end
end
