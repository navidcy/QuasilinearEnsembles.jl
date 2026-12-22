# # Which zonal wavenumbers grow fastest on Saturn's jets?
#
# Growth rates of the normal modes of Saturn's hexagon jet (75.5°N, planetocentric) and decagon
# jet (55.2°S) in one-layer shallow water, for the observed Cassini zonal-mean wind and for
# simplified jets. Prints a table and writes `growth_rates.csv`.
#
# ```
# julia --project=experiments/saturn_jet_stability -e 'using Pkg; Pkg.instantiate()'
# julia --project=experiments/saturn_jet_stability experiments/saturn_jet_stability/saturn_jet_stability.jl
# ```

using Printf
using Oceananigans.Units: day # an Earth day; all rates below are per Earth day
using QuasilinearEnsembles.LinearStability

const saturn = (radius = 58232e3,                                 # m, mean radius
                rotation_rate = 2π / (10 * 3600 + 39 * 60 + 22.4), # s⁻¹, System III
                gravitational_acceleration = 10.44)               # m s⁻²

# ## Winds
#
# `cassini_wind` is the cloud-level profile of García-Melendo et al. (2011, Icarus 215, 62–74),
# from NASA's PDS (https://doi.org/10.17189/1518962), smoothed over 0.5° of latitude. The columns
# of the file are planetocentric latitude, planetographic latitude, u, its uncertainty and the
# number of points. There are no data north of 82.9°N; there we use the southern profile mirrored.

const observations = [parse.(Float64, split(line, ',')) for line in eachline(joinpath(@__DIR__, "data", "contzonal.csv"))]
const φ_observed = getindex.(observations, 1)
const u_observed = getindex.(observations, 3)

smoothstep(x) = (x = clamp(x, 0, 1); x^2 * (3 - 2x))

function smoothed_observations(φ; width = 0.5)
    w = @. exp(-((φ_observed - φ) / width)^2 / 2)
    return sum(w .* u_observed) / sum(w)
end

function cassini_wind(φ)
    φ_last = maximum(φ_observed)
    w = smoothstep((φ - (φ_last - 1.4)) / 1.4) # 0 south of 81.5°N, 1 at 82.9°N
    u = (1 - w) * smoothed_observations(min(φ, φ_last)) + w * smoothed_observations(-φ)
    return u * smoothstep(90 - abs(φ)) # zero at the poles
end

function north_polar_vortex(φ)
    r = (90 - φ) / (90 - 88.3)
    return φ > 60 ? 140r * exp((1 - r^2) / 2) : 0.0
end

"Gaussian jet of 104 m s⁻¹ at latitude `φ₀` with standard deviation `width` (m), plus the polar vortex."
gaussian_hexagon_jet(width; φ₀ = 75.5) =
    φ -> 104exp(-(deg2rad(φ - φ₀) * saturn.radius / width)^2 / 2) + north_polar_vortex(φ)

# The jet and polar vortex fitted by Rostami et al. (2017, Icarus 297, 59–70), with distances from
# the pole in units of R = 3200 km and speeds in units of 2ΩR. Their jet is r₀ = 3.37 R = 10,800 km
# from the pole. On the oblate planet the observed jet is about 13,800 km from it.

const R = 3200e3
const rostami_depth = (2saturn.rotation_rate * R)^2 / saturn.gravitational_acceleration

function rostami_wind(r₀)
    return function (φ)
        r = deg2rad(90 - φ) * saturn.radius / R
        return 2saturn.rotation_rate * R * (0.08exp(-3(r - r₀)^2) + 0.15r^0.42 * exp(-r^1.3))
    end
end

# ## Growth rates
#
# Modes of several jets coexist, so we keep the fastest one whose energy is centred on the jet.

const north = (latitude = (55, 90), jet = (70, 80.5), m = 1:14)
const south = (latitude = (-90, -40), jet = (-63, -50), m = 1:23)

cases = [("Cassini, H = 110 km",               cassini_wind, 110e3, Inf, north),
         ("Cassini, H = 110 km, τ = 10 Earth days",  cassini_wind, 110e3, 10,  north),
         ("Cassini, H = 96 km",                cassini_wind, 96e3,  Inf, north),
         ("Cassini, H = 250 km",               cassini_wind, 250e3, Inf, north),
         ("Gaussian jet, σ = 1300 km",         gaussian_hexagon_jet(1300e3), 110e3, Inf, north),
         ("Gaussian jet, σ = 1900 km",         gaussian_hexagon_jet(1900e3), 110e3, Inf, north),
         ("Rostami et al., r₀ = 3.37",         rostami_wind(3.37), rostami_depth, Inf, merge(north, (; jet = (74, 84)))),
         ("Rostami et al., jet at 13,800 km",  rostami_wind(13800e3 / R), rostami_depth, Inf, north),
         ("Cassini, H = 110 km, decagon jet",  cassini_wind, 110e3, Inf, south)]

function jet_growth_rate(flow, m, region, τ)
    modes = normal_modes(flow, m; region.latitude, Δφ = 0.125, relaxation_rate = 1 / (τ * day))
    k = findfirst(mode -> region.jet[1] < energy_latitude(mode) < region.jet[2], modes)
    return isnothing(k) ? NaN : growth_rate(modes[k]) * day
end

open(joinpath(@__DIR__, "growth_rates.csv"), "w") do io
    println(io, "case,m,growth_rate_per_earth_day")
    for (name, wind, depth, τ, region) in cases
        flow = BalancedZonalFlow(wind; depth, saturn...)
        σ = [jet_growth_rate(flow, m, region, τ) for m in region.m]
        for (m, σₘ) in zip(region.m, σ)
            @printf(io, "\"%s\",%d,%.4f\n", name, m, σₘ)
        end
        best = argmax(replace(σ, NaN => -Inf))
        @printf("%-38s fastest m = %2d (%.2f per Earth day); m = 6: %.2f per Earth day\n", name, region.m[best], σ[best], σ[6])
    end
end
