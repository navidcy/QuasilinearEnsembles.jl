# # Meander or vortex street? Which wavenumber, and how fast does it drift?
#
# Reads output of `saturn_two_layer.jl` and makes one figure per file, laid out like Figs. 2 and
# 3 of Morales-Juberías et al. (2015): the upper layer's potential vorticity at the last output
# seen from above the pole, the relative vorticity at the jet's latitude against longitude and
# time, the zonal-mean winds at the start and the end, and the power in each zonal wavenumber
# against time. It also prints the dominant wavenumber, its drift speed, and early growth rates.
#
# ```
# julia --project=experiments/saturn_two_layer experiments/saturn_two_layer/analyze.jl run1.jld2 [run2.jld2 ...]
# ```

using Oceananigans
using Oceananigans.Units
using CairoMakie
using FFTW
using Printf
using Statistics

const radius = (60268kilometers)^2 / 54364kilometers
const Ω = 2π / (10hours + 39minutes + 22.4seconds)
const φ_jet = 78.3
const m_max = 16

function analyze(filename)
    prefix = replace(filename, r"\.jld2$" => "")
    series(name) = FieldTimeSeries(filename, name; backend = OnDisk())
    ζt, bt, ut = series("ζ"), series("b"), series("u")
    grid = ζt.grid
    λ, φ = Array(λnodes(grid, Center())), Array(φnodes(grid, Center()))
    t = ζt.times ./ days
    Nt = length(t)
    level(fts, n, k) = Array(interior(fts[n], :, :, k))
    j★ = argmin(abs.(φ .- φ_jet))

    ## Upper-layer vorticity at the jet and its zonal Fourier coefficients, averaged in power over ±3°
    band = findall(abs.(φ .- φ_jet) .≤ 3)
    hovmöller = zeros(length(λ), Nt)
    power = zeros(m_max, Nt)
    ẑ = zeros(ComplexF64, m_max, Nt)
    for n in 1:Nt
        ζ = level(ζt, n, 2)
        hovmöller[:, n] = ζ[:, j★]
        ζ̂ = rfft(ζ[:, band], 1) ./ length(λ)
        power[:, n] = mean(abs2, ζ̂[2:m_max+1, :], dims = 2)
        ẑ[:, n] = rfft(ζ[:, j★])[2:m_max+1]
    end

    dominant = [argmax(power[:, n]) for n in 1:Nt]
    m = dominant[end]
    late = max(2, Nt - round(Int, 100 / (t[end] / (Nt - 1)))):Nt # last 100 days
    phase = [0; cumsum(angle.(ẑ[m, late[2:end]] .* conj.(ẑ[m, late[1:end-1]])))]
    x = (t[late] .- mean(t[late])) .* days
    drift = -sum(x .* phase) / sum(abs2, x) / m * radius * cosd(φ_jet)
    alias = 2π * radius * cosd(φ_jet) / m / ((t[2] - t[1]) * days)
    @info @sprintf("%s, day %.0f: dominant m = %d, drift %.1f m/s (known up to multiples of %.0f m/s), last change of m on day %.0f",
                   basename(prefix), t[end], m, drift, alias,
                   t[something(findlast(!=(m), dominant), 1)])
    u₀, u₁ = (n -> [vec(mean(level(ut, n, k), dims = 1)) for k in 1:2]).((1, Nt))
    @info @sprintf("  peak zonal-mean wind %.0f → %.0f m/s", maximum(u₀[2]), maximum(u₁[2]))

    fig = Figure(size = (1100, 950))

    ## PV conserved by the upper level for small perturbations: f + ζ₁ - f h₂ (b₁ + b₂ + Δb) / (d Δb)
    b₁, b₂ = level(bt, Nt, 2), level(bt, Nt, 1)
    Δb = mean(level(bt, 1, 2)[:, j★] .- level(bt, 1, 1)[:, j★])
    f = 2Ω .* sind.(φ)'
    zᶠ = Array(znodes(grid, Face()))
    h₁, h₂ = zᶠ[3] - zᶠ[2], zᶠ[2] - zᶠ[1]
    d = (h₁ + h₂) / 2
    q = f .+ level(ζt, Nt, 2) .- f .* h₂ .* (b₁ .+ b₂ .+ Δb) ./ (d * Δb)
    ax = PolarAxis(fig[1, 1]; title = @sprintf("upper-layer PV, day %.0f", t[end]),
                   thetaticklabelsvisible = false, rticklabelsvisible = false, rgridvisible = false, thetagridvisible = false)
    cap = findall(φ .≥ 67)
    r = 90 .- reverse(φ[cap])
    pv = reverse(q[:, cap], dims = 2) .* 1e4
    surface!(ax, [deg2rad.(λ); deg2rad(λ[1]) + 2π], r, zeros(length(λ) + 1, length(r)); color = vcat(pv, pv[1:1, :]), shading = NoShading, colormap = :turbo)
    rlims!(ax, 0, 22.7)
    Colorbar(fig[1, 2]; colormap = :turbo, limits = extrema(pv), label = "PV (10⁻⁴ s⁻¹)")

    ax = Axis(fig[1, 3]; xlabel = "longitude (°)", ylabel = "time (days)", title = "upper-layer relative vorticity at $(φ_jet)°N")
    top = quantile(abs.(vec(hovmöller .- mean(hovmöller, dims = 1))), 0.99) * 1e5
    hm = heatmap!(ax, λ, t, (hovmöller .- mean(hovmöller, dims = 1)) .* 1e5; colormap = :balance, colorrange = (-top, top))
    Colorbar(fig[1, 4], hm; label = "ζ′ (10⁻⁵ s⁻¹)")

    ax = Axis(fig[2, 1]; xlabel = "latitude (planetographic °N)", ylabel = "zonal-mean wind (m s⁻¹)")
    for (u, day, color) in ((u₀, t[1], :gray60), (u₁, t[end], :black))
        lines!(ax, φ, u[2]; color, label = @sprintf("upper, day %.0f", day))
        lines!(ax, φ, u[1]; color, linestyle = :dash, label = @sprintf("lower, day %.0f", day))
    end
    xlims!(ax, 67, 90)
    axislegend(ax; position = :lt, framevisible = false, labelsize = 11)

    ax = Axis(fig[2, 3]; xlabel = "zonal wavenumber m", ylabel = "time (days)", title = "vorticity power near the jet", xticks = 2:2:m_max)
    P = log10.(power .+ 1e-30)
    hm = heatmap!(ax, 1:m_max, t, P; colormap = :viridis, colorrange = (maximum(P) - 5, maximum(P)))
    scatter!(ax, dominant, t; color = :white, markersize = 3)
    Colorbar(fig[2, 4], hm; label = "log₁₀ |ζ̂ₘ|² (s⁻²)")

    save(prefix * ".png", fig; px_per_unit = 2)

    ## Growth rate while a wavenumber's power is between 10 and 1000 times that of the second output
    ## (the vorticity is not perturbed at the first)
    rates = map(1:m_max) do m
        first_day = findfirst(>(10power[m, 2]), power[m, :])
        last_day = findfirst(>(1000power[m, 2]), power[m, :])
        (isnothing(first_day) || isnothing(last_day) || last_day ≤ first_day) && return NaN
        log(power[m, last_day] / power[m, first_day]) / 2 / (t[last_day] - t[first_day])
    end
    @info "  early growth rates (per day): " * join((@sprintf("m%d %.2f", m, rates[m]) for m in 1:m_max if isfinite(rates[m])), ", ")
    return nothing
end

foreach(analyze, ARGS)
