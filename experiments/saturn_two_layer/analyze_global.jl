# # Both poles: hexagon in the north, decagon in the south?
#
# Reads output of `saturn_two_layer.jl` with `SATURN_WINDS=cassini`. For each file it makes one
# figure: the upper layer's potential vorticity at the last output seen from above each pole, the
# zonal-mean winds at the start and the end, and against time the share of the wave power in each
# zonal wavenumber along the hexagon and the decagon jets, with the jets' speed and the eddies'
# strength, which show whether the run has reached an equilibrium. It prints a summary, and writes
# the wavenumber powers to a CSV file and a movie of the potential vorticity at both poles.
#
# ```
# julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/analyze_global.jl run1.jld2 [run2.jld2 ...]
# ```
#
# `ANALYZE_DAYS` (default 50) is the length of the final window of the summary.

using Oceananigans
using Oceananigans.Units
using CairoMakie
using FFTW
using Printf
using Statistics

const radius = 58232kilometers
const Ω = 2π / (10hours + 39minutes + 22.4seconds)
const g = 10.44
const m_max = 20
const window = parse(Float64, get(ENV, "ANALYZE_DAYS", "50"))

const jets = ((name = "hexagon jet", φ = 75.5, target = 6), (name = "decagon jet", φ = -55.2, target = 10))

function analyze(filename)
    prefix = replace(filename, r"\.jld2$" => "")
    ζt, bt, ut, vt = (FieldTimeSeries(filename, name; backend = OnDisk()) for name in ("ζ", "b", "u", "v"))
    grid = ζt.grid
    λ, φ = Array(λnodes(grid, Center())), Array(φnodes(grid, Center()))
    t = ζt.times ./ days
    Nt, Nλ = length(t), length(λ)
    level(fts, n, k) = Array(interior(fts[n], :, :, k))
    final = findall(≥(t[end] - window), t)

    ## Power of the upper layer's eddies along each jet, averaged over ±3°. As the one-layer runs measure
    ## the surface height η, v is turned into the height in geostrophic balance with it, η̂ = f v̂ / (i k g).
    bands = [findall(abs.(φ .- jet.φ) .≤ 3) for jet in jets]
    power = [zeros(m_max, Nt) for _ in jets]
    v̂_jet = [zeros(ComplexF64, m_max, Nt) for _ in jets]
    speed, eddy = zeros(2, Nt), zeros(2, Nt)
    for n in 1:Nt
        u, v = level(ut, n, 2), level(vt, n, 2)
        for (J, band) in enumerate(bands)
            v̂ = rfft(v[:, band], 1)[2:m_max+1, :] ./ Nλ
            η̂ = v̂ .* (2Ω .* sind.(φ[band])' .* radius .* cosd.(φ[band])') ./ (g .* (1:m_max))
            power[J][:, n] = mean(abs2, η̂, dims = 2)
            v̂_jet[J][:, n] = v̂[:, argmin(abs.(φ[band] .- jets[J].φ))]
            speed[J, n] = maximum(mean(u[:, band], dims = 1))
            eddy[J, n] = sqrt(mean(abs2, v[:, band]))
        end
    end

    @info @sprintf("%s, day %.0f; means over the last %.0f days", basename(prefix), t[end], t[end] - t[final[1]])
    for (J, jet) in enumerate(jets)
        P = vec(mean(power[J][:, final], dims = 2))
        share = P ./ sum(P)
        dominant = [argmax(power[J][:, n]) for n in 1:Nt]
        m = argmax(P)
        ## Drift of m from its phase between outputs, known up to multiples of the distance m moves per output
        ẑ = v̂_jet[J][m, final]
        distance = 2π * radius * cosd(jet.φ) / m
        steps = angle.(ẑ[2:end] .* conj.(ẑ[1:end-1]))
        drift = isempty(steps) ? NaN : -mean(steps) / 2π * distance / ((t[final[end]] - t[final[1]]) / length(steps) * days)
        alias = Nt > 1 ? distance / ((t[2] - t[1]) * days) : NaN
        change = something(findlast(!=(dominant[end]), dominant), 0)
        @info @sprintf("  %s: m = %d with %.0f%% of the power (m = %d: %.0f%%), drift %.1f m/s (up to multiples of %.0f), last change of m on day %.0f, jet %.0f → %.0f m/s, rms v %.1f m/s",
                       jet.name, m, 100share[m], jet.target, 100share[jet.target], drift, alias,
                       change == 0 ? 0 : t[change], speed[J, 1], mean(speed[J, final]), mean(eddy[J, final]))
    end

    open(prefix * "_wavenumbers.csv", "w") do io
        println(io, "day,jet," * join(("m$m" for m in 1:m_max), ","))
        for (J, jet) in enumerate(jets), n in 1:Nt
            println(io, @sprintf("%.2f,%.1f,", t[n], jet.φ) * join((@sprintf("%.4g", p) for p in power[J][:, n]), ","))
        end
    end

    ## PV conserved by the upper level for small perturbations: f + ζ₁ - f h₂ (b₁ + b₂ + Δb) / (d Δb)
    j★ = argmin(abs.(φ .- jets[1].φ))
    Δb = mean(level(bt, 1, 2)[:, j★] .- level(bt, 1, 1)[:, j★])
    f = 2Ω .* sind.(φ)'
    zᶠ = Array(znodes(grid, Face()))
    h₁, h₂ = zᶠ[3] - zᶠ[2], zᶠ[2] - zᶠ[1]
    pv(n) = 1e4 .* (f .+ level(ζt, n, 2) .- f .* h₂ .* (level(bt, n, 2) .+ level(bt, n, 1) .+ Δb) ./ ((h₁ + h₂) / 2 * Δb))
    q = pv(Nt)
    edges = (60, 40) # the lowest latitude shown at each pole

    fig = Figure(size = (1500, 950))
    for (J, (jet, edge)) in enumerate(zip(jets, edges))
        s = sign(jet.φ)
        x, image = polar_map(q, λ, φ, s, edge)
        ax = Axis(fig[1, 2J-1]; aspect = DataAspect(), title = @sprintf("%s pole, upper-layer PV, day %.0f", s > 0 ? "north" : "south", t[end]))
        hidedecorations!(ax); hidespines!(ax)
        hm = heatmap!(ax, x, x, image; colormap = :turbo, colorrange = quantile(filter(isfinite, image), (0.01, 0.99)), nan_color = :transparent)
        arc!(ax, Point2f(0), 90 - abs(jet.φ), 0, 2π; color = (:black, 0.5), linestyle = :dash, linewidth = 1)
        Colorbar(fig[1, 2J], hm; label = "PV (10⁻⁴ s⁻¹)")

        ax = Axis(fig[2, 2J-1]; xlabel = "zonal wavenumber m", ylabel = "time (days)", xticks = 2:2:m_max, title = "share of wave power, $(jet.name)")
        hm = heatmap!(ax, 1:m_max, t, 100 .* power[J] ./ (sum(power[J], dims = 1) .+ eps()); colormap = :viridis, colorrange = (0, 80))
        vlines!(ax, [jet.target]; color = (:white, 0.6), linestyle = :dash)
        Colorbar(fig[2, 2J], hm; label = "%")
    end

    ax = Axis(fig[1, 5]; xlabel = "zonal-mean wind (m s⁻¹)", ylabel = "planetocentric latitude (°)", yticks = -90:15:90)
    for (n, color) in ((1, :gray65), (Nt, :black)), (k, name, linestyle) in ((2, "upper", :solid), (1, "lower", :dash))
        lines!(ax, vec(mean(level(ut, n, k), dims = 1)), φ; color, linestyle, label = @sprintf("%s, day %.0f", name, t[n]))
    end
    axislegend(ax; position = :rt, framevisible = false, labelsize = 11)

    ax = Axis(fig[2, 5]; xlabel = "time (days)", ylabel = "m s⁻¹", title = "is it in equilibrium?")
    for (J, (jet, color)) in enumerate(zip(jets, (:royalblue, :darkorange)))
        lines!(ax, t, speed[J, :]; color, label = "$(jet.name), zonal mean")
        lines!(ax, t, eddy[J, :]; color, linestyle = :dash, label = "$(jet.name), rms v")
    end
    ylims!(ax, 0, 1.4maximum(speed))
    axislegend(ax; position = :rt, framevisible = false, labelsize = 11, nbanks = 2)
    save(prefix * "_poles.png", fig; px_per_unit = 2)

    ## Movie, one frame per output, with the colours of the first
    n = Observable(1)
    qₙ = @lift pv($n)
    fig = Figure(size = (1300, 640), fontsize = 16)
    Label(fig[0, 1:4], @lift(@sprintf("%s,  day %.0f", get(ENV, "ANALYZE_TITLE", basename(prefix)), t[$n])); fontsize = 20, font = :bold)
    for (J, (jet, edge)) in enumerate(zip(jets, edges))
        s = sign(jet.φ)
        x, first_image = polar_map(pv(1), λ, φ, s, edge)
        ax = Axis(fig[1, 2J-1]; aspect = DataAspect(), title = (s > 0 ? "north" : "south") * " pole, upper-layer potential vorticity")
        hidedecorations!(ax); hidespines!(ax)
        hm = heatmap!(ax, x, x, @lift(polar_map($qₙ, λ, φ, s, edge)[2]); colormap = :turbo,
                      colorrange = quantile(filter(isfinite, first_image), (0.01, 0.99)), nan_color = :transparent)
        arc!(ax, Point2f(0), 90 - abs(jet.φ), 0, 2π; color = (:black, 0.5), linestyle = :dash, linewidth = 1)
        Colorbar(fig[1, 2J], hm; label = "PV (10⁻⁴ s⁻¹)", height = Relative(0.8))
    end
    record(i -> n[] = i, fig, prefix * "_poles.mp4", 1:Nt; framerate = 12, px_per_unit = 1.5)
    return nothing
end

# A pole seen from above, with colatitude as the radius, by nearest neighbour

function polar_map(q, λ, φ, s, edge; pixels = 700)
    r_max = 90 - edge
    x = range(-r_max, r_max, length = pixels)
    image = fill(NaN, pixels, pixels)
    for j in 1:pixels, i in 1:pixels
        r = hypot(x[i], x[j])
        r > r_max && continue
        longitude = s * atand(x[i], -x[j])
        i′ = mod(round(Int, (longitude - λ[1]) / (λ[2] - λ[1])), length(λ)) + 1
        j′ = clamp(round(Int, (s * (90 - r) - φ[1]) / (φ[2] - φ[1])) + 1, 1, length(φ))
        image[i, j] = q[i′, j′]
    end
    return x, image
end

foreach(analyze, ARGS)
