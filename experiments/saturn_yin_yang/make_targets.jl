# # Target wind profiles for the relaxation
#
# The Cassini profile is the observed, *equilibrated* wind: eddies included. Relaxing toward it
# gives a mean jet that is weaker and wider than Cassini's, because the eddies spread the jets.
# This script writes two other targets for `saturn.jl` (`SATURN_PROFILE=file`):
#
# 1. `data/target_eddy_corrected.csv`: Cassini plus what the mean jets lost in a run that was
#    relaxed toward Cassini, u = u_C + (u_C - ū), so that the equilibrated mean is closer to
#    Cassini. The correction is smoothed with a Gaussian of 0.75° in latitude and applied only
#    poleward of about 25° (blended over 20°–30°): the equatorial superrotation is left as observed.
#    ū is the zonal and time mean over days 950–1000 of the 1,000-day run at 0.25° with H = 110 km
#    and u, v and η relaxed over 10 days (commit b0c3228), saved in
#    `data/mean_zonal_u_eddy_corrected.csv`. To repeat the correction, pass the
#    `…_zonal_u.csv` (day, planetocentric latitude, u) of a new run, and a name for the target:
#    `make_targets.jl run_zonal_u.csv eddy_corrected_2 [base_target.csv]`.
# 2. `data/target_narrow_hexagon.csv`: Cassini with the hexagon jet 30% narrower (full width at
#    half maximum), with the same peak and everything else unchanged. Latitude is stretched about
#    the jet's peak φ_c, φ ↦ φ + k (φ - φ_c) exp(-(φ - φ_c)² / 2L²) with L = 3°, which stays
#    monotonic, and k is chosen to give 70% of Cassini's width.
#
# 3. `data/target_mj2015_hexagon.csv`: Cassini with the hexagon jet replaced by the Gaussian jet
#    that gave a stationary m = 6 in the EPIC simulations of Morales-Juberías et al. (2015, ApJL
#    806, L18; their third series): peak U₀ = 125 m s⁻¹ and peak curvature b = U₀/σ² = 10⁻¹⁰ m⁻¹ s⁻¹,
#    so σ = 1,118 km and a full width at half maximum of 2,630 km, centred at 78°N planetographic
#    (75.5°N planetocentric; we put it at Cassini's peak). It replaces Cassini within 3° of the peak,
#    blended back to Cassini over the next 1.5°.
# 4. `data/target_observed_npv.csv`: Cassini with the observed north polar vortex in place of the
#    mirrored southern one north of 82.9°N. The vortex is the zonal mean of the Cassini ISS wind
#    maps of Antuñano et al. (2015, JGR Planets 120, 155–176; data: Oxford University Research
#    Archive,
#    https://ora.ox.ac.uk/objects/uuid:76da2bd5-ac16-4df9-b6d4-4052b99ed720, CC BY 4.0), in
#    `data/antunano2015_north_zonal_mean.csv`,
#    interpolated linearly and blended in over 80.5°–82.5°N. It peaks at about 138 m s⁻¹ at 88.6°N,
#    where the mirrored vortex had 144 m s⁻¹ at 87.9°N, and it is weaker between 82° and 88°N.
#    Its latitudes are planetocentric: its hexagon jet peaks at 75.5°N, as in the ISS profile.
# 5. `data/target_strong_npv.csv`: the same with the vortex 30% stronger (peak about 180 m s⁻¹).
#
# For each target it checks that the layer stays thick enough (H = 110 km) and prints the
# fastest-growing zonal wavenumber of the one-layer linear problem (`LinearStability`) for the
# hexagon and decagon jets. Relaxing u, v and η at the same rate lowers every growth rate by that
# rate, so it does not change which m grows fastest.
#
# Run it in an environment with QuasilinearEnsembles and CairoMakie, for example
#
# ```
# julia --project=experiments/saturn_jet_stability experiments/saturn_yin_yang/make_targets.jl
# ```

using Printf
using Statistics
using CairoMakie
using QuasilinearEnsembles.LinearStability

include("cassini_profile.jl") # cassini_wind, smoothstep, planetocentric

const saturn = (radius = 58232e3, rotation_rate = 2π / (10 * 3600 + 39 * 60 + 22.4), gravitational_acceleration = 10.44)
const H = 110e3
const τ = 10 # days, relaxation of u, v and η
const day = 86400
const data = joinpath(@__DIR__, "data")

read_csv(file) = [parse.(Float64, split(line, ',')) for line in Iterators.drop(eachline(file), 1)]

function write_profile(file, wind; φ = -90:0.05:90)
    open(file, "w") do io
        println(io, "latitude_planetocentric,u")
        for φᵢ in φ
            @printf(io, "%.2f,%.4f\n", φᵢ, wind(φᵢ))
        end
    end
    @info "Wrote $file"
end

function interpolate(φs, us, φ)
    i = clamp(searchsortedlast(φs, φ), 1, length(φs) - 1)
    w = clamp((φ - φs[i]) / (φs[i+1] - φs[i]), 0, 1)
    return (1 - w) * us[i] + w * us[i+1]
end

# ## The equilibrated mean wind

mean_file = joinpath(data, "mean_zonal_u_eddy_corrected.csv")
target_name = length(ARGS) > 1 ? ARGS[2] : "eddy_corrected"
base = length(ARGS) > 2 ? (rows = read_csv(ARGS[3]); φ -> interpolate(getindex.(rows, 1), getindex.(rows, 2), φ)) : cassini_wind

if length(ARGS) > 0
    rows = read_csv(ARGS[1])
    days, lat, u = getindex.(rows, 1), getindex.(rows, 2), getindex.(rows, 3)
    last_days = days .≥ maximum(days) - 50
    latitudes = sort(unique(lat))
    ū = [mean(u[last_days .& (lat .== φ)]) for φ in latitudes]
    mean_file = joinpath(data, "mean_zonal_u_" * target_name * ".csv")
    write_profile(mean_file, φ -> interpolate(latitudes, ū, φ); φ = latitudes)
end

mean_rows = read_csv(mean_file)
φ̄, ū = getindex.(mean_rows, 1), getindex.(mean_rows, 2)

# ## 1. Eddy-corrected target
#
# The target is the profile we relaxed toward (Cassini, or `base`) plus what the mean wind lacks
# with respect to Cassini.

Δ = cassini_wind.(φ̄) .- ū

function smoothed_correction(φ; width = 0.75)
    w = @. exp(-((φ̄ - φ) / width)^2 / 2)
    return sum(w .* Δ) / sum(w)
end

correction(φ) = smoothed_correction(φ) * smoothstep((abs(φ) - 20) / 10) * smoothstep(90 - abs(φ))
eddy_corrected(φ) = base(φ) + correction(φ)

# ## 2. Narrower hexagon jet

const φc = let φ = 70:0.01:80.5
    φ[argmax(cassini_wind.(φ))]
end

const L = 3.0
stretched(k) = φ -> cassini_wind(φ + k * (φ - φc) * exp(-(φ - φc)^2 / 2L^2))

# Full width at half maximum (km) of the jet whose peak is nearest φ₀
function full_width(wind; φ₀ = φc, Δφ = 0.005)
    φ = (φ₀ - 8):Δφ:min(φ₀ + 8, 89.9)
    u = wind.(φ)
    j = argmin(abs.(φ .- φ₀))
    j = argmax(u[max(1, j - 200):min(end, j + 200)]) + max(1, j - 200) - 1
    half = u[j] / 2
    south = findlast(u[1:j] .< half)
    north = findfirst(u[j:end] .< half) + j - 1
    return deg2rad(φ[north] - φ[south]) * saturn.radius / 1e3, u[j], φ[j]
end

const cassini_width, cassini_peak, _ = full_width(cassini_wind)

k = let lo = 0.0, hi = 2.0
    for _ in 1:60
        mid = (lo + hi) / 2
        full_width(stretched(mid))[1] > 0.7cassini_width ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end

narrow_hexagon = stretched(k)

# ## 3. The jet of Morales-Juberías et al. (2015)

const mj_U₀ = 125.0
const mj_σ = sqrt(mj_U₀ / 1e-10) # m
mj_jet(φ) = mj_U₀ * exp(-(deg2rad(φ - φc) * saturn.radius)^2 / 2mj_σ^2)
mj_window(φ) = 1 - smoothstep((abs(φ - φc) - 3) / 1.5)
mj_hexagon(φ) = (1 - mj_window(φ)) * cassini_wind(φ) + mj_window(φ) * mj_jet(φ)

# ## 4–5. The observed north polar vortex
#
# The file `griddata_north.data` of Antuñano et al. lists latitude, west longitude, u and v on a
# 122 × 122 latitude-longitude grid, but its u and v columns run with latitude fastest while its
# coordinate columns run with longitude fastest: read in that order, the zonal mean of u has no
# jets and a zonal standard deviation of 43 m s⁻¹; transposed, it has the hexagon jet and the polar
# vortex and a standard deviation of 9 m s⁻¹. Set `ANTUNANO_NORTH` to that file to rebuild the
# zonal mean.

npv_file = joinpath(data, "antunano2015_north_zonal_mean.csv")

if haskey(ENV, "ANTUNANO_NORTH")
    rows = [parse.(Float64, split(line)) for line in Iterators.drop(eachline(ENV["ANTUNANO_NORTH"]), 1)]
    N = isqrt(length(rows))
    latitudes = reshape(getindex.(rows, 1), N, N)[1, :]
    u_maps = permutedims(reshape(getindex.(rows, 3), N, N)) # (longitude, latitude)
    write_profile(npv_file, φ -> interpolate(latitudes, vec(mean(u_maps, dims = 1)), φ); φ = latitudes)
end

npv_rows = read_csv(npv_file)
const φ_npv, u_npv = getindex.(npv_rows, 1), getindex.(npv_rows, 2)

observed_vortex(φ) = φ < first(φ_npv) ? 0.0 : interpolate(φ_npv, u_npv, φ)

npv_weight(φ) = smoothstep((φ - 80.5) / 2) # 0 south of 80.5°N, 1 north of 82.5°N

polar_vortex_target(strength) =
    φ -> (1 - npv_weight(φ)) * cassini_wind(φ) + strength * npv_weight(φ) * observed_vortex(φ) * smoothstep(90 - abs(φ))

observed_npv = polar_vortex_target(1.0)
strong_npv = polar_vortex_target(1.3)

# ## Write, check and compare

targets = [("Cassini", cassini_wind, nothing),
           ("eddy-corrected", eddy_corrected, joinpath(data, "target_" * target_name * ".csv")),
           ("narrow hexagon jet", narrow_hexagon, joinpath(data, "target_narrow_hexagon.csv")),
           ("Morales-Juberías 2015 jet", mj_hexagon, joinpath(data, "target_mj2015_hexagon.csv")),
           ("observed polar vortex", observed_npv, joinpath(data, "target_observed_npv.csv")),
           ("polar vortex ×1.3", strong_npv, joinpath(data, "target_strong_npv.csv"))]

const north = (latitude = (55, 90), jet = (70, 80.5), m = 1:20)
const south = (latitude = (-90, -40), jet = (-63, -50), m = 1:23)

function jet_growth_rates(flow, region)
    map(region.m) do m
        modes = normal_modes(flow, m; region.latitude, Δφ = 0.125)
        k = findfirst(mode -> region.jet[1] < energy_latitude(mode) < region.jet[2], modes)
        isnothing(k) ? NaN : growth_rate(modes[k]) * day - 1 / τ
    end
end

growth = Dict()

for (name, wind, file) in targets
    isnothing(file) || write_profile(file, wind)
    flow = BalancedZonalFlow(wind; depth = H, saturn...)
    w, U, φU = full_width(wind)
    wd, Ud, φd = full_width(wind; φ₀ = planetocentric(-60.5))
    @printf("%-20s min depth %.1f km; hexagon jet %.1f m/s at %.2f°N, FWHM %.0f km; decagon jet %.1f m/s at %.2f°S, FWHM %.0f km\n",
            name, minimum(flow.depth) / 1e3, U, φU, w, Ud, -φd, wd)
    for (side, region) in (("north", north), ("south", south))
        σ = jet_growth_rates(flow, region)
        growth[(name, side)] = σ
        best = argmax(replace(σ, NaN => -Inf))
        @printf("    %s: fastest m = %d (%.2f per Earth day with τ = %d days)\n", side, region.m[best], σ[best], τ)
    end
end

@printf("narrowing: φc = %.2f°, k = %.3f, L = %.0f°; FWHM %.0f → %.0f km\n", φc, k, L, cassini_width, full_width(narrow_hexagon)[1])

# ## The hexagon jet alone, at the deformation radius of Morales-Juberías et al. (2015)
#
# Their EPIC runs had L_D ≈ 1,100 km at the jet, a third of the one-layer model's 3,400 km. That
# is out of reach for one layer on the whole sphere (the layer would vanish under Saturn's other
# jets), but the linear problem can take the hexagon jet alone in a polar cap.

let f = 2saturn.rotation_rate * sind(75.5), depth = (1100e3 * f)^2 / saturn.gravitational_acceleration
    for (name, jet) in (("Cassini hexagon jet", φ -> mj_window(φ) * cassini_wind(φ)), ("Morales-Juberías jet", mj_jet))
        flow = BalancedZonalFlow(jet; depth, latitude = (55, 90), saturn...)
        σ = jet_growth_rates(flow, north)
        best = argmax(replace(σ, NaN => -Inf))
        @printf("%-22s alone, L_D = 1100 km (H = %.1f km, min depth %.1f km): fastest m = %d (%.2f per Earth day with τ = %d days)\n",
                name, depth / 1e3, minimum(flow.depth) / 1e3, north.m[best], σ[best], τ)
    end
end

# ## Plot

fig = Figure(size = (1200, 800))
φ = -90:0.02:90
colors = (:black, :orangered, :dodgerblue, :seagreen, :purple, :goldenrod)
ax1 = Axis(fig[1, 1]; xlabel = "u (m s⁻¹)", ylabel = "latitude (planetocentric)", title = "target winds", yticks = -90:30:90)
ax2 = Axis(fig[1, 2]; xlabel = "u (m s⁻¹)", ylabel = "latitude", title = "north: hexagon jet and polar vortex", limits = (nothing, (60, 90)))
ax3 = Axis(fig[1, 3]; xlabel = "u (m s⁻¹)", ylabel = "latitude", title = "south: decagon jet", limits = (nothing, (-75, -40)))
for ((name, wind, _), c) in zip(targets, colors), ax in (ax1, ax2, ax3)
    lines!(ax, wind.(φ), φ; color = c, label = name, linewidth = name == "Cassini" ? 2.5 : 1.5)
end
lines!(ax2, ū, φ̄; color = :gray, linestyle = :dash, label = "mean, days 950–1000")
lines!(ax2, u_npv, φ_npv; color = :purple, linestyle = :dot, label = "Antuñano et al. 2015")
lines!(ax3, ū, φ̄; color = :gray, linestyle = :dash)
axislegend(ax2; position = :rb, framevisible = false)

for (column, (side, region)) in enumerate((("north", north), ("south", south)))
    ax = Axis(fig[2, column]; xlabel = "zonal wavenumber m", ylabel = "growth rate (per Earth day)",
              title = "linear growth, $side jet, τ = $τ days", xticks = 2:2:last(region.m))
    for ((name, _, _), c) in zip(targets, colors)
        scatterlines!(ax, collect(region.m), growth[(name, side)]; color = c, label = name)
    end
end

save("saturn_targets.png", fig)
@info "Saved saturn_targets.png"
