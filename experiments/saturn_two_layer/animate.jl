# # Movie of a two-layer run
#
# Reads output of `saturn_two_layer.jl` and films, one frame per output, the upper layer's
# potential vorticity seen from above the North Pole, beside the zonal-mean winds. Longitude 0
# points down and east is anticlockwise. The colour range is fixed: that of the first output.
#
# ```
# julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/animate.jl run1.jld2 [run2.jld2 ...]
# ```
#
# writes run1.mp4, and so on. It needs no GPU. Environment variables: `ANIMATE_FPS` (default 12),
# `ANIMATE_EDGE`, the southernmost latitude shown (default 67.3, the channel's edge), and
# `ANIMATE_TITLE`, a title for the movie (default: the file's name).

using Oceananigans
using Oceananigans.Units
using CairoMakie
using Printf
using Statistics

const Ω = 2π / (10hours + 39minutes + 22.4seconds)
const φ_jet = 78.3
const fps = parse(Int, get(ENV, "ANIMATE_FPS", "12"))
const edge = parse(Float64, get(ENV, "ANIMATE_EDGE", "67.3"))

function animate(filename; pixels = 600)
    prefix = replace(filename, r"\.jld2$" => "")
    title = get(ENV, "ANIMATE_TITLE", basename(prefix))
    ζt, bt, ut = (FieldTimeSeries(filename, name; backend = OnDisk()) for name in ("ζ", "b", "u"))
    grid = ζt.grid
    λ, φ = Array(λnodes(grid, Center())), Array(φnodes(grid, Center()))
    Nλ, Nφ = length(λ), length(φ)
    Δλ, Δφ = λ[2] - λ[1], φ[2] - φ[1]
    t = ζt.times ./ days
    level(fts, n, k) = Array(interior(fts[n], :, :, k))

    ## The PV of analyze.jl: f + ζ₁ - f h₂ (b₁ + b₂ + Δb) / (d Δb)
    zᶠ = Array(znodes(grid, Face()))
    h₁, h₂ = zᶠ[3] - zᶠ[2], zᶠ[2] - zᶠ[1]
    d = (h₁ + h₂) / 2
    j★ = argmin(abs.(φ .- φ_jet))
    Δb = mean(level(bt, 1, 2)[:, j★] .- level(bt, 1, 1)[:, j★])
    f = 2Ω .* sind.(φ)'
    pv(n) = 1e4 .* (f .+ level(ζt, n, 2) .- f .* h₂ .* (level(bt, n, 2) .+ level(bt, n, 1) .+ Δb) ./ (d * Δb))

    ## Bilinear interpolation onto a square image, with colatitude as the radius
    r_max = 90 - edge
    x = range(-r_max, r_max, length = pixels)
    function polar_image(q)
        image = fill(NaN32, pixels, pixels)
        for j in 1:pixels, i in 1:pixels
            r = hypot(x[i], x[j])
            y = (90 - r - φ[1]) / Δφ + 1
            (r > r_max || y < 0.5 || y > Nφ + 0.5) && continue
            j₁ = clamp(floor(Int, y), 1, Nφ - 1)
            wʸ = clamp(y - j₁, 0, 1)
            s = mod(atand(x[i], -x[j]) - λ[1], 360) / Δλ
            i₁ = floor(Int, s)
            wˣ = s - i₁
            i₁, i₂ = mod1(i₁ + 1, Nλ), mod1(i₁ + 2, Nλ)
            image[i, j] = (1 - wʸ) * ((1 - wˣ) * q[i₁, j₁]     + wˣ * q[i₂, j₁]) +
                               wʸ  * ((1 - wˣ) * q[i₁, j₁ + 1] + wˣ * q[i₂, j₁ + 1])
        end
        return image
    end

    ū(n, k) = vec(mean(level(ut, n, k), dims = 1))
    shown = findall(φ .≥ edge)
    n = Observable(1)
    image = @lift polar_image(pv($n))
    upper, lower = (@lift(ū($n, k)) for k in (2, 1))
    u₀ = ū(1, 2)

    fig = Figure(size = (1100, 640), fontsize = 16)
    Label(fig[0, 1:3], @lift(@sprintf("%s,  day %.0f", title, t[$n])); fontsize = 20, font = :bold)
    ax = Axis(fig[1, 1]; aspect = DataAspect(), title = "upper-layer potential vorticity")
    hidedecorations!(ax); hidespines!(ax)
    colorrange = extrema(pv(1)[:, shown])
    hm = heatmap!(ax, x, x, image; colormap = :turbo, colorrange, nan_color = :transparent)
    arc!(ax, Point2f(0), 90 - φ_jet, 0, 2π; color = (:black, 0.5), linestyle = :dash, linewidth = 1)
    Colorbar(fig[1, 2], hm; label = "PV (10⁻⁴ s⁻¹)", height = Relative(0.8))
    ax = Axis(fig[1, 3]; xlabel = "zonal-mean wind (m s⁻¹)", ylabel = "planetographic latitude (°N)", title = "winds")
    lines!(ax, u₀, φ; color = :gray65, linewidth = 2, label = "upper, day 0")
    lines!(ax, upper, φ; color = :black, linewidth = 3, label = "upper")
    lines!(ax, lower, φ; color = :royalblue, linewidth = 2, linestyle = :dash, label = "lower")
    ylims!(ax, edge, 90)
    xlims!(ax, -70, 1.15maximum(u₀))
    axislegend(ax; position = :rb, framevisible = false)
    colsize!(fig.layout, 3, Relative(0.32))

    record(fig, prefix * ".mp4", 1:length(t); framerate = fps, px_per_unit = 1.5) do i
        n[] = i
    end
    @info @sprintf("%s.mp4: %d frames to day %.0f", prefix, length(t), t[end])
    return nothing
end

foreach(animate, ARGS)
