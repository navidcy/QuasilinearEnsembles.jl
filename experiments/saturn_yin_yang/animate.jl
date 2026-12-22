# # Saturn's polygons on the sphere: an animation
#
# Reads the latitude-longitude output of `saturn.jl` and records relative vorticity on the
# sphere while the camera moves from above the north pole (the hexagon) down to the south
# pole (the decagon). Each pole is labelled. If the run tilted Saturn's axis away from the
# grid's (`SATURN_TILT_DEG`), the output is resampled onto Saturn's frame first, so the camera
# still flies from Saturn's north pole to its south pole.
#
# ```
# julia --project=experiments/saturn_yin_yang experiments/saturn_yin_yang/animate.jl saturn_yin_yang.jld2
# ```
#
# Environment variables (all optional):
#
# | variable             | default | meaning                                                     |
# |----------------------|---------|-------------------------------------------------------------|
# | `ANIMATE_FIRST_DAY`  | `0`     | first output (in days) to show                              |
# | `ANIMATE_COARSEN`    | `2`     | plot every n-th point in longitude and latitude              |
# | `ANIMATE_FRAMES`     | `360`   | number of frames (snapshots are repeated or skipped to fit)  |
# | `ANIMATE_FRAMERATE`  | `24`    |                                                             |
# | `ANIMATE_HOLD`       | `0.3`   | fraction of the frames held over each pole                   |

using Oceananigans
using JLD2
using CairoMakie
using Printf
using Statistics

filename = length(ARGS) > 0 ? ARGS[1] : "saturn_yin_yang.jld2"
prefix   = replace(filename, ".jld2" => "")

getenv(name, default) = get(ENV, name, string(default))
first_day = parse(Float64, getenv("ANIMATE_FIRST_DAY", 0))
coarsen   = parse(Int,     getenv("ANIMATE_COARSEN", 2))
Nframes   = parse(Int,     getenv("ANIMATE_FRAMES", 360))
framerate = parse(Int,     getenv("ANIMATE_FRAMERATE", 24))
hold      = parse(Float64, getenv("ANIMATE_HOLD", 0.3))

ζt = FieldTimeSeries(filename, "ζ"; backend = OnDisk())
times = ζt.times
snapshots = findall(t -> t ≥ first_day * 86400, times)

grid = ζt.grid
λ_full = Array(λnodes(grid, Center()))
φ_full = Array(φnodes(grid, Center()))
λ = λ_full[1:coarsen:end]
φ = φ_full[1:coarsen:end]

include("saturn_frame.jl")
tilt, tilt_lon = jldopen(saturn_tilt, filename)
resample = SaturnResampler(λ_full, φ_full, saturn_rotation(tilt, tilt_lon))

# Points on the unit sphere, with the longitude closed so the surface has no seam
λc = [λ; λ[1] + 360]
x = [cosd(φⱼ) * cosd(λᵢ) for λᵢ in λc, φⱼ in φ]
y = [cosd(φⱼ) * sind(λᵢ) for λᵢ in λc, φⱼ in φ]
z = [sind(φⱼ) for λᵢ in λc, φⱼ in φ]

function vorticity(n)
    ζ = resample(Array(interior(ζt[n], :, :, 1)))[1:coarsen:end, 1:coarsen:end]
    return vcat(ζ, ζ[1:1, :])
end

# Colour range from the vorticity between 50° and 82° of the last snapshot, so that the
# strong polar vortices saturate and the jets set the scale
let ζ = vorticity(last(snapshots)), band = 50 .< abs.(φ) .< 82
    global ζmax = quantile(abs.(vec(ζ[:, band])), 0.995)
end

# ## Camera path
#
# The camera holds over the north pole, swings down across the equator to the south pole,
# and holds there. Time advances through the chosen snapshots during the whole flight.

smooth(s) = s^2 * (3 - 2s)

function elevation(frame)
    s = (frame - 1) / max(Nframes - 1, 1)
    s < hold && return π/2 - 1e-3
    s > 1 - hold && return -π/2 + 1e-3
    σ = smooth((s - hold) / (1 - 2hold))
    return (π/2 - 1e-3) * (1 - 2σ)
end

snapshot_of(frame) = snapshots[clamp(round(Int, 1 + (frame - 1) * (length(snapshots) - 1) / max(Nframes - 1, 1)), 1, length(snapshots))]

frame = Observable(1)
ζₙ = @lift vorticity(snapshot_of($frame))
el = @lift elevation($frame)

fig = Figure(size = (800, 900), backgroundcolor = :black)
title = @lift @sprintf("Saturn, shallow water on a Yin-Yang grid: relative vorticity, day %.0f",
                       times[snapshot_of($frame)] / 86400)
Label(fig[1, 1], title; color = :white, fontsize = 18, tellwidth = false)

# As in Oceananigans' Yin-Yang example, the box is fitted inside the sphere so that the
# sphere fills the axis as the camera moves.
ax = Axis3(fig[2, 1]; aspect = :data, elevation = el, azimuth = -π/2, viewmode = :fit, width = 720, height = 720,
           limits = (-0.6, 0.6, -0.6, 0.6, -0.6, 0.6), protrusions = 0, clip = false, backgroundcolor = :black)
hidedecorations!(ax)
hidespines!(ax)

surface!(ax, x, y, z; color = ζₙ, colormap = :balance, colorrange = (-ζmax, ζmax), shading = NoShading)

# The poles are marked on the sphere, and a caption says which one the camera is over.
scatter!(ax, [Point3f(0, 0, 1.01), Point3f(0, 0, -1.01)]; color = :yellow, markersize = 7)
# CairoMakie does not hide text behind the sphere, so each letter shows only while its pole faces the camera.
text!(ax, Point3f(0, 0, 1.01); text = "N", color = :yellow, fontsize = 18, offset = (8, 4), visible = @lift($el > -0.3))
text!(ax, Point3f(0, 0, -1.01); text = "S", color = :yellow, fontsize = 18, offset = (8, 4), visible = @lift($el < 0.3))

caption = @lift $el > 1.2  ? "North pole: hexagon jet at 78°N (planetographic)" :
                $el < -1.2 ? "South pole: decagon jet at 60.5°S (planetographic)" : " "
Label(fig[0, 1], caption; color = :yellow, fontsize = 20, tellwidth = false)

Colorbar(fig[3, 1]; colormap = :balance, colorrange = (-ζmax, ζmax), vertical = false, width = 400,
         label = "ζ (s⁻¹)", labelcolor = :white, ticklabelcolor = :white, tickcolor = :white)

CairoMakie.record(fig, prefix * "_sphere.mp4", 1:Nframes; framerate) do n
    frame[] = n
end

@info "Saved $(prefix)_sphere.mp4"
