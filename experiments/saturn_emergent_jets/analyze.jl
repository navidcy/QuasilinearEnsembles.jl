# # Which jets and waves emerged?
#
# Reads the output of `saturn_emergent_jets.jl` and makes one figure and one movie per run.
# The figure shows the zonal-mean wind of the upper layer against latitude and time, the winds of both
# layers over the last days beside Saturn's, the energy of the jets and of the eddies, the potential
# vorticity seen from above each pole, and the eddies' power in each zonal wavenumber at each latitude.
#
# ```
# julia --project=experiments/saturn_emergent_jets experiments/saturn_emergent_jets/analyze.jl prefix1 [prefix2 ...]
# ```
#
# It also prints the energy of the jets and the eddies in successive parts of the run, to tell whether they have settled.
# For a run in several parts, give the last part and name the earlier ones in `ANALYZE_EARLIER`, separated by colons. The
# zonal means and energies then cover all of them, the maps and the movie only the last.
#
# `ANALYZE_DAYS` (default 100) is the length of the final window, `ANALYZE_MOVIE=false` skips the movie.

using Oceananigans
using Oceananigans.Units
using Oceananigans.Architectures: on_architecture
using Oceananigans.Operators: Δzᶜᶜᶜ
using CairoMakie
using CUDA # to read the grids saved by a run on a GPU
using FFTW
using Printf
using Statistics

const radius = 58232kilometers
const Ω = 2π / (10hours + 39minutes + 22.4seconds)
const m_max = 24
const window = parse(Float64, get(ENV, "ANALYZE_DAYS", "100"))
const movie = parse(Bool, get(ENV, "ANALYZE_MOVIE", "true"))

# Saturn's cloud-level wind (García-Melendo et al. 2011, Icarus 215, 62–74)

const observed = let file = joinpath(@__DIR__, "..", "saturn_jet_stability", "data", "contzonal.csv")
    rows = [parse.(Float64, split(line, ',')) for line in eachline(file)]
    (φ = getindex.(rows, 1), u = getindex.(rows, 3))
end

function analyze(prefix)
    parts = [String.(split(get(ENV, "ANALYZE_EARLIER", ""), ':'; keepempty = false)); prefix]
    part(p, name) = FieldTimeSeries(p * "_means.jld2", name)
    φ = Array(φnodes(part(prefix, "u").grid, Center()))
    times = [part(p, "u").times ./ days for p in parts]
    kept = [n == length(parts) ? eachindex(times[n]) : findall(<(times[n+1][1]), times[n]) for n in eachindex(parts)]
    t = reduce(vcat, times[n][kept[n]] for n in eachindex(parts))
    series(name) = cat((Array(interior(part(p, name), 1, :, :, :))[:, :, kept[n]] for (n, p) in enumerate(parts))...; dims = 3) # latitude, level, time
    ū, v̄, uu, vv = series.(("u", "v", "uu", "vv"))
    final = findall(≥(t[end] - window), t)

    area = cosd.(φ) ./ sum(cosd.(φ))
    global_mean(f) = dropdims(sum(area .* f, dims = 1), dims = 1) # level, time
    jet_energy  = global_mean(ū .^ 2) ./ 2
    eddy_energy = global_mean(uu .- ū .^ 2 .+ vv .- v̄ .^ 2) ./ 2
    momentum = global_mean(ū .* cosd.(φ))

    U = dropdims(mean(ū[:, :, final], dims = 3), dims = 3)
    @info @sprintf("%s, day %.0f; means over the last %.0f days", basename(prefix), t[end], t[end] - t[final[1]])
    @info @sprintf("  energy (m²/s²): jets %.1f above, %.1f below; eddies %.1f above, %.1f below; angular momentum / a: %.3f above, %.3f below",
                   mean(jet_energy[2, final]), mean(jet_energy[1, final]), mean(eddy_energy[2, final]), mean(eddy_energy[1, final]),
                   momentum[2, end], momentum[1, end])
    edges = range(t[1], t[end], length = 11)
    @info "  energy of jets / eddies, mean of both layers (m²/s²): " *
          join((@sprintf("to day %.0f: %.1f / %.1f", b, mean(jet_energy[:, a .≤ t .≤ b]), mean(eddy_energy[:, a .≤ t .≤ b])) for (a, b) in zip(edges[1:end-1], edges[2:end])), ", ")
    peaks = [j for j in 2:length(φ)-1 if U[j, 2] > max(U[j-1, 2], U[j+1, 2]) && U[j, 2] > maximum(abs, U[:, 2]) / 10]
    @info "  eastward jets above: " * join((@sprintf("%.0f m/s at %.0f°", U[j, 2], φ[j]) for j in peaks), ", ")

    fields = NamedTuple(name => FieldTimeSeries(prefix * "_fields.jld2", string(name); backend = OnDisk()) for name in (:ζ, :b, :u, :v))
    λ, φᶠ = Array(λnodes(fields.ζ.grid, Center())), Array(φnodes(fields.ζ.grid, Center()))
    tᶠ = fields.ζ.times ./ days
    level(name, n, k) = Array(interior(fields[name][n], :, :, k))

    ## Shape of the eddies: power of v above, in each zonal wavenumber at each latitude
    frames = findall(≥(tᶠ[end] - window), tᶠ)
    power = mean(abs2.(rfft(level(:v, n, 2), 1)[2:m_max+1, :]) for n in frames)
    share = 100 .* power ./ (sum(power, dims = 1) .+ eps())
    for j in peaks
        J = argmin(abs.(φᶠ .- φ[j]))
        m = argmax(power[:, J])
        @info @sprintf("  on the jet at %.0f°: m = %d with %.0f%% of the power in m ≤ %d", φ[j], m, share[m, J], m_max)
    end

    ## Upper-layer potential vorticity for small interface displacements: f + ζ₁ - f (b₁′ + r b₂′) / Δb, where b′ is the change since
    ## the start, when each layer is uniform, and r is the lower layer's thickness over the upper one's
    b₁, b₂ = mean(level(:b, 1, 2)), mean(level(:b, 1, 1))
    Δb = b₁ - b₂
    grid = on_architecture(CPU(), fields.ζ.grid)
    r = [Δzᶜᶜᶜ(1, j, 1, grid) / Δzᶜᶜᶜ(1, j, 2, grid) for j in eachindex(φᶠ)]'
    f = 2Ω .* sind.(φᶠ)'
    pv(n) = 1e4 .* (f .+ level(:ζ, n, 2) .- f .* (level(:b, n, 2) .- b₁ .+ r .* (level(:b, n, 1) .- b₂)) ./ Δb)
    N = length(tᶠ)

    fig = Figure(size = (1700, 1000), fontsize = 15)
    limit = maximum(abs, U)
    ax = Axis(fig[1, 1:2]; xlabel = "time (days)", ylabel = "latitude (°)", yticks = -90:30:90, title = "zonal-mean wind, upper layer")
    hm = heatmap!(ax, t, φ, permutedims(ū[:, 2, :]); colormap = :balance, colorrange = (-limit, limit))
    Colorbar(fig[1, 3], hm; label = "m s⁻¹")

    ax = Axis(fig[1, 4]; xlabel = "zonal-mean wind (m s⁻¹)", ylabel = "latitude (°)", yticks = -90:30:90,
              title = @sprintf("last %.0f days", t[end] - t[final[1]]))
    lines!(ax, observed.u, observed.φ; color = :gray75, label = "Saturn's clouds")
    lines!(ax, U[:, 2], φ; color = :black, label = "upper layer")
    lines!(ax, U[:, 1], φ; color = :firebrick, linestyle = :dash, label = "lower layer")
    axislegend(ax; position = :rt, framevisible = false, labelsize = 12)

    ax = Axis(fig[1, 5]; xlabel = "time (days)", ylabel = "m² s⁻²", title = "kinetic energy")
    for (energy, name, color) in ((jet_energy, "jets", :royalblue), (eddy_energy, "eddies", :darkorange)), (k, layer, linestyle) in ((2, "above", :solid), (1, "below", :dash))
        lines!(ax, t, energy[k, :]; color, linestyle, label = "$name, $layer")
    end
    axislegend(ax; position = :lt, framevisible = false, labelsize = 12)

    polar_range = quantile(filter(isfinite, polar_map(pv(N), λ, φᶠ, 1, 45)[2]), (0.01, 0.99))
    for (column, s) in ((1, 1), (2, -1)) # with the sign of the south reversed, to compare the poles
        x, image = polar_map(s .* pv(N), λ, φᶠ, s, 45)
        ax = Axis(fig[2, column]; aspect = DataAspect(), title = @sprintf("%s pole to 45°, upper-layer PV, day %.0f", s > 0 ? "north" : "south", tᶠ[N]))
        hidedecorations!(ax); hidespines!(ax)
        hm = heatmap!(ax, x, x, image; colormap = :turbo, colorrange = polar_range, nan_color = :transparent)
        column == 1 && Colorbar(fig[2, 3], hm; label = "|PV| (10⁻⁴ s⁻¹)")
    end
    sharegrid = fig[2, 4] = GridLayout()
    ax = Axis(sharegrid[1, 1]; xlabel = "zonal wavenumber m", ylabel = "latitude (°)", xticks = 2:4:m_max, yticks = -90:30:90, title = "share of the eddies' power (v)")
    hm = heatmap!(ax, 1:m_max, φᶠ, share; colormap = :viridis, colorrange = (0, 40))
    Colorbar(sharegrid[1, 2], hm; label = "%")
    mapgrid = fig[2, 5] = GridLayout()
    u_range = quantile(abs.(vec(level(:u, N, 2))), 0.995)
    ax = Axis(mapgrid[1, 1]; xlabel = "longitude (°)", yticks = -90:30:90, title = @sprintf("zonal wind, upper layer, day %.0f", tᶠ[N]))
    hm = heatmap!(ax, λ, φᶠ, level(:u, N, 2); colormap = :balance, colorrange = (-u_range, u_range))
    Colorbar(mapgrid[1, 2], hm; label = "m s⁻¹")
    colsize!(fig.layout, 5, Relative(0.26))
    save(prefix * "_summary.png", fig; px_per_unit = 2)

    movie || return nothing
    n = Observable(1)
    fig = Figure(size = (1500, 560), fontsize = 16)
    Label(fig[0, 1:4], @lift(@sprintf("%s,  day %.0f", get(ENV, "ANALYZE_TITLE", basename(prefix)), tᶠ[$n])); fontsize = 20, font = :bold)
    wind_range = max(1.15limit, u_range)
    ax = Axis(fig[1, 1]; xlabel = "longitude (°)", ylabel = "latitude (°)", yticks = -90:30:90, title = "zonal wind, upper layer")
    hm = heatmap!(ax, λ, φᶠ, @lift(level(:u, $n, 2)); colormap = :balance, colorrange = (-wind_range, wind_range))
    Colorbar(fig[1, 2], hm; label = "m s⁻¹")
    ax = Axis(fig[1, 3]; xlabel = "zonal-mean wind (m s⁻¹)", yticks = -90:30:90, limits = (-wind_range, wind_range, -90, 90), title = "zonal mean")
    lines!(ax, @lift(vec(mean(level(:u, $n, 2), dims = 1))), φᶠ; color = :black)
    lines!(ax, @lift(vec(mean(level(:u, $n, 1), dims = 1))), φᶠ; color = :firebrick, linestyle = :dash)
    ax = Axis(fig[1, 4]; aspect = DataAspect(), title = "north pole to 45°, potential vorticity")
    hidedecorations!(ax); hidespines!(ax)
    x = polar_map(pv(N), λ, φᶠ, 1, 45)[1]
    heatmap!(ax, x, x, @lift(polar_map(pv($n), λ, φᶠ, 1, 45)[2]); colormap = :turbo,
             colorrange = polar_range, nan_color = :transparent)
    colsize!(fig.layout, 1, Relative(0.42))
    CairoMakie.record(i -> n[] = i, fig, prefix * ".mp4", 1:N; framerate = 12)
    return nothing
end

# A pole seen from above, with colatitude as the radius, by nearest neighbour

function polar_map(q, λ, φ, s, edge; pixels = 600)
    r_max = 90 - edge
    x = range(-r_max, r_max, length = pixels)
    image = fill(NaN, pixels, pixels)
    for j in 1:pixels, i in 1:pixels
        r = hypot(x[i], x[j])
        (r > r_max || 90 - r > maximum(abs, φ) + φ[2] - φ[1]) && continue # nothing beyond the walls
        longitude = s * atand(x[i], -x[j])
        i′ = mod(round(Int, (longitude - λ[1]) / (λ[2] - λ[1])), length(λ)) + 1
        j′ = clamp(round(Int, (s * (90 - r) - φ[1]) / (φ[2] - φ[1])) + 1, 1, length(φ))
        image[i, j] = q[i′, j′]
    end
    return x, image
end

foreach(analyze, ARGS)
