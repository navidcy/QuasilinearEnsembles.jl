using LinearAlgebra
using Oceananigans.Units
using QuasilinearEnsembles.LinearStability
using QuasilinearEnsembles.LinearStability: stability_matrix
using Test

const saturn = (radius = 58232e3, rotation_rate = 2π / 38362.4, gravitational_acceleration = 10.44)
const deep = 1e9 # m; the flow is then nondivergent to a good approximation

fastest(flow, m; kw...) = first(normal_modes(flow, m; kw...))

"Fastest growth rate from the barotropic vorticity equation, an independent formulation in ψ."
function barotropic_growth_rate(u, m; south, Δφ, radius, rotation_rate)
    N = round(Int, (90 - south) / Δφ)
    φᶠ = range(south, 90, length = N + 1)
    φ = (φᶠ[1:end-1] .+ φᶠ[2:end]) ./ 2
    δ, c, cᶠ = deg2rad(Δφ), cosd.(φ), cosd.(φᶠ)
    metric(j) = 1 / (c[j] * (radius * δ)^2)
    lower = [cᶠ[j] * metric(j) for j in 2:N]
    upper = [cᶠ[j+1] * metric(j) for j in 1:N-1]
    main = [-(m / (radius * c[j]))^2 - (cᶠ[j] * (j == 1 ? 2 : 1) + cᶠ[j+1]) * metric(j) for j in 1:N] # ψ = 0 at the wall
    ∇² = Matrix(Tridiagonal(lower, main, upper))
    vorticity(φ) = 2rotation_rate * sind(φ) - (u(φ + Δφ/2) * cosd(φ + Δφ/2) - u(φ - Δφ/2) * cosd(φ - Δφ/2)) / (radius * δ * cosd(φ))
    β = [(vorticity(φ[j] + Δφ/2) - vorticity(φ[j] - Δφ/2)) / (radius * δ) for j in 1:N-1]
    push!(β, β[end])
    k = @. m / (radius * c)
    return maximum(imag, eigvals(∇² \ (Diagonal(k .* u.(φ)) * ∇² + Diagonal(k .* β))))
end

@testset "Linear stability" begin
    @testset "Rossby–Haurwitz waves on solid-body rotation" begin
        # In a deep layer σ = m U/a - 2m (Ω + U/a) / (n (n+1)).
        for U in (0, 100), m in (1, 3)
            flow = BalancedZonalFlow(φ -> U * cosd(φ); depth = deep, saturn...)
            σ = real.(eigvals(stability_matrix(flow, m; Δφ = 1)))
            for n in m:m+3
                ω = U / saturn.radius
                expected = m * ω - 2m * (saturn.rotation_rate + ω) / (n * (n + 1))
                @test minimum(abs, σ .- expected) < 5e-3 * abs(expected)
            end
        end
    end

    jet(φ) = 104exp(-(deg2rad(φ - 75.5) * saturn.radius / 1300e3)^2 / 2)

    @testset "A deep layer matches the barotropic vorticity equation" begin
        flow = BalancedZonalFlow(jet; depth = deep, saturn...)
        for m in (4, 8)
            expected = barotropic_growth_rate(jet, m; south = 55, Δφ = 0.25, saturn.radius, saturn.rotation_rate)
            @test growth_rate(fastest(flow, m; latitude = (55, 90))) ≈ expected rtol = 0.03
        end

        # Relaxing only u and v damps a nondivergent mode at the relaxation rate.
        r = 1 / 10days
        free, damped = (fastest(flow, 6; latitude = (55, 90), relaxation_rate, depth_relaxation_rate = 0) for relaxation_rate in (0, r))
        @test growth_rate(damped) ≈ growth_rate(free) - r rtol = 1e-3
    end

    @testset "Relaxation of the winds and the depth" begin
        flow = BalancedZonalFlow(jet; depth = 100e3, saturn...)
        r = 1 / 10days
        grid = (latitude = (55, 90), Δφ = 0.5)

        # With equal rates every frequency shifts by -i r, whatever the depth, and no mode changes.
        free = stability_matrix(flow, 6; grid...)
        @test stability_matrix(flow, 6; grid..., relaxation_rate = r) ≈ free - im * r * I

        undamped, damped, winds_only = (fastest(flow, 6; grid..., kw...)
                                        for kw in ((;), (; relaxation_rate = r), (; relaxation_rate = r, depth_relaxation_rate = 0)))
        @test growth_rate(damped) ≈ growth_rate(undamped) - r rtol = 1e-6
        @test angular_velocity(damped) ≈ angular_velocity(undamped) rtol = 1e-6
        @test growth_rate(damped) < growth_rate(winds_only) < growth_rate(undamped)
    end

    @testset "Mirror symmetry and mode diagnostics" begin
        north = fastest(BalancedZonalFlow(jet; depth = 100e3, saturn...), 6; latitude = (55, 90))
        south = fastest(BalancedZonalFlow(φ -> jet(-φ); depth = 100e3, saturn...), 6; latitude = (-90, -55))
        @test growth_rate(north) ≈ growth_rate(south) rtol = 1e-6
        @test angular_velocity(north) ≈ angular_velocity(south) rtol = 1e-6
        @test energy_latitude(north) ≈ -energy_latitude(south) rtol = 1e-6
        @test 73 < energy_latitude(north) < 78
    end

    @testset "Hexagon jet of Rostami et al. (2017)" begin
        # Their fit: jet and polar vortex, r in units of R_d = 3200 km, u in units of 2Ω R_d.
        R = 3200e3
        c = 2saturn.rotation_rate * R
        function u(φ)
            r = deg2rad(90 - φ) * saturn.radius / R
            return c * (0.08exp(-3(r - 3.37)^2) + 0.15r^0.42 * exp(-r^1.3))
        end
        flow = BalancedZonalFlow(u; depth = c^2 / saturn.gravitational_acceleration, saturn...)
        jet_growth(m) = maximum(growth_rate(x) for x in normal_modes(flow, m; latitude = (55, 90)) if 74 < energy_latitude(x) < 84)
        @test argmax(jet_growth, 3:9) == 6
    end

    @testset "Basic state" begin
        flow = BalancedZonalFlow(jet; depth = 100e3, saturn...)
        @test zonal_velocity(flow, 75.5) == 104
        @test layer_depth(flow, 85) < layer_depth(flow, 65)
        @test deformation_radius(flow, 65) ≈ sqrt(10.44 * layer_depth(flow, 65)) / (2saturn.rotation_rate * sind(65))
        @test_throws ArgumentError BalancedZonalFlow(jet; depth = 5e3, saturn...)
        @test_throws ArgumentError normal_modes(flow, 0)
        @test_throws ArgumentError normal_modes(flow, 3; latitude = (90, 55))
    end
end
