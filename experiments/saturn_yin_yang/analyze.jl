# # Polygons in the Saturn Yin-Yang run
#
# Reads the output of `saturn.jl` (fields remapped to a latitude-longitude grid) and makes
#
# 1. polar maps of potential vorticity (ζ + f) / h, the shallow-water PV, at the last output,
#    looking down on each pole;
# 2. the zonal-mean zonal wind at the first and last output;
# 3. time-wavenumber diagrams of the power of η in zonal wavenumbers m = 1 to 20, averaged
#    over a band around the hexagon jet (75.5°N) and around the decagon latitude, and
#    prints which wavenumber dominates.
#
# ```
# julia --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/analyze.jl saturn_yin_yang.jld2
# ```
#
# If the run tilted Saturn's axis away from the grid's (`SATURN_TILT_DEG`), the output is first
# resampled onto Saturn's latitude and longitude, so everything below is in Saturn's frame.

using Oceananigans
using JLD2
using FFTW
using CairoMakie
using Printf
using Statistics

filename = length(ARGS) > 0 ? ARGS[1] : "saturn_yin_yang.jld2"
prefix   = replace(filename, ".jld2" => "")

# The constants used in saturn.jl; H is read from the run's environment variable if set.
saturn_radius = 58232e3
saturn_day = 10 * 3600 + 39 * 60 + 22.4
Ω = 2π / saturn_day
H = parse(Float64, get(ENV, "SATURN_DEPTH_KM", "50")) * 1e3

ζt = FieldTimeSeries(filename, "ζ"; backend = OnDisk())
ηt = FieldTimeSeries(filename, "η"; backend = OnDisk())
ut = FieldTimeSeries(filename, "u"; backend = OnDisk())
vt = FieldTimeSeries(filename, "v"; backend = OnDisk())

times = ζt.times
Nt = length(times)
grid = ζt.grid
λ = Array(λnodes(grid, Center()))
φ = Array(φnodes(grid, Center()))
Nλ, Nφ = length(λ), length(φ)

include("saturn_frame.jl")
tilt, tilt_lon = jldopen(saturn_tilt, filename)
resample = SaturnResampler(λ, φ, saturn_rotation(tilt, tilt_lon))
tilt > 0 && @info @sprintf("Saturn's axis is tilted by %.0f° toward %.0f°E of the grid's: resampling onto Saturn's frame", tilt, tilt_lon)

grid_snapshot(fts, n) = Array(interior(fts[n], :, :, 1))
snapshot(fts, n) = resample(grid_snapshot(fts, n)) # scalars: ζ and η

# Saturn's eastward velocity
eastward_velocity(n) = isnothing(resample.rotation) ? grid_snapshot(ut, n) :
                                                      first(resample(grid_snapshot(ut, n), grid_snapshot(vt, n)))

# ## Zonal-mean wind

ū(n) = vec(mean(eastward_velocity(n), dims = 1))

fig = Figure(size = (500, 600))
ax = Axis(fig[1, 1]; xlabel = "zonal-mean u (m s⁻¹)", ylabel = "latitude (planetocentric)",
          yticks = -90:15:90)
lines!(ax, ū(1), φ; label = @sprintf("t = %.0f days", times[1] / 86400))
lines!(ax, ū(Nt), φ; label = @sprintf("t = %.0f days", times[Nt] / 86400))
axislegend(ax; position = :rb)
save(prefix * "_zonal_wind.png", fig)

# ## Wavenumber power in latitude bands

decagon_latitude = atand((54364 / 60268)^2 * tand(-63)) # 63°S planetographic
bands = (hexagon = (75.5 - 3, 75.5 + 3),
         decagon = (decagon_latitude - 3, decagon_latitude + 3))

const m_max = 20

function band_power(n, (φ₁, φ₂))
    js = findall(φ₁ .≤ φ .≤ φ₂)
    η = snapshot(ηt, n)[:, js]
    η̂ = rfft(η .- mean(η, dims = 1), 1) ./ Nλ
    return vec(mean(abs2.(η̂[2:m_max+1, :]), dims = 2)) # m = 1 … m_max
end

fig = Figure(size = (1000, 450))
for (column, (name, band)) in enumerate(pairs(bands))
    P = reduce(hcat, band_power(n, band) for n in 1:Nt) # m × t
    m_dominant = argmax(P[:, end])
    @info @sprintf("%s band %.1f°–%.1f°: dominant zonal wavenumber at t = %.0f days is m = %d",
                   name, band..., times[end] / 86400, m_dominant)
    local ax = Axis(fig[1, column]; xlabel = "zonal wavenumber m", ylabel = "time (days)",
              title = @sprintf("η power, %s band (%.0f° to %.0f°)", name, band...), xticks = 2:2:m_max)
    local hm = heatmap!(ax, 1:m_max, times ./ 86400, log10.(P .+ 1e-12); colormap = :viridis)
    Colorbar(fig[2, column], hm; vertical = false, label = "log₁₀ |η̂ₘ|² (m²)")
end
save(prefix * "_wavenumbers.png", fig)

# ## Polar maps of potential vorticity
#
# We resample onto a square grid in polar stereographic coordinates by nearest neighbour.

function polar_map(field, pole_sign; edge_latitude = 50, N = 600)
    ρ_max = 2tand((90 - edge_latitude) / 2)
    x = range(-ρ_max, ρ_max, length = N)
    image = fill(NaN, N, N)
    Δλ, Δφ = λ[2] - λ[1], φ[2] - φ[1]
    for j in 1:N, i in 1:N
        ρ = hypot(x[i], x[j])
        ρ > ρ_max && continue
        lat = pole_sign * (90 - 2atand(ρ / 2))
        lon = atand(x[j], x[i]) * pole_sign
        ii = mod(round(Int, (lon - λ[1]) / Δλ), Nλ) + 1
        jj = clamp(round(Int, (lat - φ[1]) / Δφ) + 1, 1, Nφ)
        image[i, j] = field[ii, jj]
    end
    return x, image
end

function potential_vorticity(n)
    ζ = snapshot(ζt, n)
    η = snapshot(ηt, n)
    f = 2Ω .* sind.(φ)'
    return (ζ .+ f) ./ (H .+ η)
end

q = potential_vorticity(Nt)

fig = Figure(size = (1000, 520))
for (column, (name, pole_sign, edge)) in enumerate((("North", +1, 55), ("South", -1, 40)))
    x, image = polar_map(q, pole_sign; edge_latitude = edge)
    local ax = Axis(fig[1, column]; aspect = 1, title = @sprintf("%s pole, PV at t = %.0f days", name, times[Nt] / 86400))
    hidedecorations!(ax)
    finite = filter(isfinite, image)
    lo, hi = quantile(finite, (0.02, 0.98))
    local hm = heatmap!(ax, x, x, image; colormap = :balance, colorrange = (lo, hi), nan_color = :white)
    Colorbar(fig[2, column], hm; vertical = false, label = "(ζ + f) / h  (m⁻¹ s⁻¹)")
end
save(prefix * "_polar_pv.png", fig)
