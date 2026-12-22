# Stochastic forcing

[`RingForcing`](@ref) is white in time and non-divergent: ``\boldsymbol{f} = \hat{\boldsymbol{z}} \times \boldsymbol{\nabla} \psi_f``. The streamfunction is a random combination of real spherical harmonics with degrees in a narrow ring, ``\ell_f - \delta\ell \le \ell \le \ell_f + \delta\ell``, and all orders ``m``:

```math
\psi_f(\lambda, \varphi) = \sum_{\ell} \sum_{m} a_{\ell m}\, Y_{\ell m}(\lambda, \varphi), \qquad a_{\ell m} \sim \mathcal{N}(0, 1) \text{ independent}.
```

Rotations act within each degree ``\ell``, so this forcing is statistically homogeneous and isotropic on the sphere. Its covariance is diagonal in ``(\ell, m)``, which is the forcing assumed in the S3T formulation. Each realisation is normalised so that ``\tfrac{1}{2}\langle|\boldsymbol{f}|^2\rangle = \varepsilon``. [`apply_stochastic_forcing!`](@ref) then adds ``\sqrt{\Delta t}\,\boldsymbol{f}`` to the velocities after each time step, so energy is injected at the expected rate ``\varepsilon``.

## An isotropic realisation

```@example forcing
using Oceananigans
using QuasilinearEnsembles
using QuasilinearEnsembles: draw!
using Random
using CairoMakie

grid = LatitudeLongitudeGrid(size = (360, 176, 1),
                             longitude = (0, 360),
                             latitude = (-88, 88),
                             z = (-1, 0))

forcing = RingForcing(grid; forcing_wavenumber = 20, width = 1,
                      energy_injection_rate = 1e-4, rng = Xoshiro(42))
draw!(forcing)

# Repeat the first longitude at the end, so the surface closes at λ = 360°.
wrap(a) = vcat(a, a[1:1, :])
λ = vcat(λnodes(grid, Face()), 360)
φ = φnodes(grid, Face())
x = [cosd(φj) * cosd(λi) for λi in λ, φj in φ]
y = [cosd(φj) * sind(λi) for λi in λ, φj in φ]
z = [sind(φj)            for λi in λ, φj in φ]

ψ = wrap(interior(forcing.ψ, :, :, 1))
ψmax = maximum(abs, ψ)

fig = Figure(size = (900, 420))
for (n, (elevation, title)) in enumerate(((0.0, "seen from the equator"), (π/2, "seen from above the north pole")))
    ax = Axis3(fig[1, n]; aspect = :data, azimuth = 0.0, elevation, title,
               protrusions = 0, viewmode = :fit)
    surface!(ax, x, y, z; color = ψ, colormap = :balance, colorrange = (-ψmax, ψmax), shading = NoShading)
    hidedecorations!(ax); hidespines!(ax)
end
Colorbar(fig[1, 3]; colormap = :balance, colorrange = (-ψmax, ψmax), label = "ψ_f")
fig
```

The eddies have the same size and shape at the equator and at the pole. A latitude–longitude plot would stretch them near the poles, but on the sphere they are statistically identical.

## Forcing concentrated in a latitude band

An `envelope(λ, φ)` multiplies ``\psi_f``. That concentrates the forcing in a band, as in the jet experiments of [FarrellIoannou2017](@citet) for Saturn's north polar jet. Below, the forcing is confined to a Gaussian band centred at 74°N with an e-folding half-width of 8°:

```@example forcing
band(λ, φ) = exp(-((φ - 74) / 8)^2)

banded = RingForcing(grid; forcing_wavenumber = 20, width = 1, envelope = band,
                     energy_injection_rate = 1e-4, rng = Xoshiro(42))
draw!(banded)

ψb = wrap(interior(banded.ψ, :, :, 1))
ψbmax = maximum(abs, ψb)

fig = Figure(size = (900, 420))
ax = Axis3(fig[1, 1]; aspect = :data, azimuth = 0.0, elevation = π/2,
           title = "seen from above the north pole", protrusions = 0, viewmode = :fit)
surface!(ax, x, y, z; color = ψb, colormap = :balance, colorrange = (-ψbmax, ψbmax), shading = NoShading)
hidedecorations!(ax); hidespines!(ax)

# Zonal-mean variance of ψ_f, averaged over 50 realisations, against the envelope squared.
variance = zeros(length(φ))
for _ in 1:50
    draw!(banded)
    variance .+= vec(sum(abs2, interior(banded.ψ, :, :, 1); dims = 1)) ./ (length(λ) - 1)
end
variance ./= maximum(variance)

ax2 = Axis(fig[1, 2]; xlabel = "latitude (°)", ylabel = "normalised variance",
           title = "zonal-mean variance of ψ_f (50 realisations)")
lines!(ax2, φ, variance; label = "⟨ψ_f²⟩")
lines!(ax2, φ, band.(0, φ) .^ 2; linestyle = :dash, label = "envelope²")
xlims!(ax2, 40, 88)
axislegend(ax2; position = :lt)
fig
```

The variance follows the envelope. The forcing is still built from degree-20 harmonics, so its eddies keep their scale (about ``\pi a / 20``) inside the band.

## Cost

The basis is evaluated once at every streamfunction node and stored. Memory is (number of nodes) × (number of modes): here 360 × 177 × 123 ≈ 8 × 10⁶ numbers. That is fine for tests, benchmarks and moderate resolution. Production runs at high resolution will need an on-the-fly evaluation, planned with M5.
