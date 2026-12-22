# Linear stability of zonal jets

The submodule `QuasilinearEnsembles.LinearStability` finds the normal modes of a zonal flow in one-layer shallow water on the sphere. It answers which zonal wavenumbers grow on a given jet before running a nonlinear or quasilinear simulation, and its growth rates are a reference to test those simulations against. It uses only linear algebra in latitude, with no Oceananigans grid.

## Equations

The basic state is a zonal wind ``u(φ)`` and a layer depth ``h(φ)`` in gradient-wind balance. Perturbations are

```math
(u', v', η') = \mathrm{Re} \left [ (\hat u, i \hat v, \hat η)(φ) \, e^{i (m λ - σ t)} \right ] ,
```

and with ``ω = u / (a \cos φ)``, ``F = 2Ω \sin φ + 2 u \tan φ / a`` and the absolute vorticity ``Q = 2Ω \sin φ - (a \cos φ)^{-1} \, \mathrm{d}(u \cos φ) / \mathrm{d}φ``,

```math
\begin{aligned}
σ \hat u & = m ω \hat u - Q \hat v + \frac{m g}{a \cos φ} \hat η - i r \hat u , \\
σ \hat v & = m ω \hat v - F \hat u - \frac{g}{a} \frac{\mathrm{d} \hat η}{\mathrm{d} φ} - i r \hat v , \\
σ \hat η & = m ω \hat η + \frac{1}{a \cos φ} \left [ m h \hat u + \frac{\mathrm{d} (h \hat v \cos φ)}{\mathrm{d} φ} \right ] .
\end{aligned}
```

The growth rate is ``\mathrm{Im} \, σ``, and ``r`` is the rate at which the velocities relax to the basic state. Latitude is staggered, with ``\hat v`` at the cell faces, and each ``m`` is a dense eigenvalue problem.

## Example: which wavenumber grows on a polar jet?

We take a jet like the one that carries Saturn's hexagon: 104 m s⁻¹ at 75.5°N, Gaussian in the distance from its axis, in a layer with a mean depth of 110 km. We compare two widths.

```@example stability
using QuasilinearEnsembles.LinearStability
using Oceananigans.Units
using CairoMakie

saturn = (radius = 58232kilometers, rotation_rate = 2π / 38362.4, gravitational_acceleration = 10.44)

jet(width) = φ -> 104exp(-(deg2rad(φ - 75.5) * saturn.radius / width)^2 / 2)

widths = (1300kilometers, 1900kilometers)
flows = [BalancedZonalFlow(jet(width); depth = 110kilometers, saturn...) for width in widths]
nothing # hide
```

The layer is shallower on the poleward side of the jet, as gradient-wind balance requires. The deformation radius on the jet axis, in km, is

```@example stability
[round(deformation_radius(flow, 75.5) / kilometer) for flow in flows]
```

We measure time in the planet's own days, that is, in rotation periods ``2π / Ω``. `Oceananigans.Units.day` is an Earth day, so in Earth days Saturn's day is

```@example stability
saturn_day = 2π / saturn.rotation_rate # s

round(saturn_day / day, digits = 3)
```

A growth rate per Earth day is the rate per Saturn day divided by this number.

Each call to [`normal_modes`](@ref QuasilinearEnsembles.LinearStability.normal_modes) solves for one zonal wavenumber and returns the fastest-growing mode first. We solve in the band 45°–90°N, whose southern end is far from the jet.

```@example stability
wavenumbers = 1:13
modes = [first(normal_modes(flow, m; latitude = (45, 90))) for m in wavenumbers, flow in flows]
growth_rates = growth_rate.(modes) .* saturn_day # per Saturn day

fastest = [wavenumbers[argmax(rates)] for rates in eachcol(growth_rates)]
```

The wider jet favours a lower wavenumber and is less unstable:

```@example stability
labels = ["$(round(Int, width / kilometer)) km" for width in widths]
colors = Makie.wong_colors()

fig = Figure(size = (850, 350))
ax_u = Axis(fig[1, 1], xlabel = "Zonal velocity (m s⁻¹)", ylabel = "Latitude (°)", limits = (nothing, (60, 90)))
ax_h = Axis(fig[1, 2], xlabel = "Layer depth (km)", limits = ((0, 125), (60, 90)))
ax_σ = Axis(fig[1, 3], xlabel = "Zonal wavenumber m", ylabel = "Growth rate (per Saturn day)", xticks = 0:2:12)

φ = 60:0.1:90
for (n, flow) in enumerate(flows)
    lines!(ax_u, zonal_velocity.(Ref(flow), φ), φ, color = colors[n])
    lines!(ax_h, layer_depth.(Ref(flow), φ) ./ kilometer, φ, color = colors[n], label = labels[n])
    scatterlines!(ax_σ, wavenumbers, growth_rates[:, n], color = colors[n], marker = (:circle, :rect)[n])
end
hideydecorations!(ax_h, grid = false)
axislegend(ax_h, "Jet width", position = :lc)
fig
```

A mode is stored as complex profiles in latitude. Its surface displacement at longitude ``λ`` is ``\mathrm{Re} \, [\hat η(φ) \, e^{i m λ}]``. Here is the fastest mode of each jet, seen from above the pole. The amplitude is arbitrary, and the dashed circle is the jet axis.

```@example stability
fig = Figure(size = (850, 430))

λ = range(0, 2π, length = 361)
for (n, m) in enumerate(fastest)
    mode = modes[findfirst(==(m), wavenumbers), n]
    colatitude = 90 .- mode.latitude
    η = [real(η̂ * cis(m * λ)) for λ in λ, η̂ in mode.η]
    η ./= maximum(abs, η)

    ax = Axis(fig[1, n], title = "Jet width $(labels[n]): m = $m", aspect = DataAspect(), limits = (-25, 25, -25, 25))
    hidedecorations!(ax)
    hidespines!(ax)
    global plt = surface!(ax, cos.(λ) .* colatitude', sin.(λ) .* colatitude', zero(η); color = η,
                          colormap = :balance, colorrange = (-1, 1), shading = NoShading)
    lines!(ax, 14.5cos.(λ), 14.5sin.(λ), color = :black, linestyle = :dash)
end
Colorbar(fig[1, 3], plt, label = "Surface displacement (normalised)")
fig
```

The pattern of each mode turns eastward with a period, in Saturn days, of

```@example stability
[round(2π / angular_velocity(modes[findfirst(==(m), wavenumbers), n]) / saturn_day, digits = 1) for (n, m) in enumerate(fastest)]
```

### Several jets

A wind with several jets has several unstable modes at each ``m``. [`energy_latitude`](@ref QuasilinearEnsembles.LinearStability.energy_latitude) tells which jet a mode belongs to. Here we add a second jet at 60°N:

```@example stability
two_jets = BalancedZonalFlow(φ -> jet(1300kilometers)(φ) + 90exp(-(φ - 60)^2 / 3); depth = 110kilometers, saturn...)

for mode in normal_modes(two_jets, 8; latitude = (40, 90), count = 2)
    println(round(growth_rate(mode) * saturn_day, digits = 2), " per Saturn day, centred at ", round(energy_latitude(mode), digits = 1), "°N")
end
```

`experiments/saturn_jet_stability` applies this to Saturn's hexagon and decagon jets with the observed Cassini winds. It reports rates per Earth day.

## Tests

- Rossby–Haurwitz waves on solid-body rotation have the exact frequencies in a deep layer.
- Growth rates in a deep layer match those of the barotropic vorticity equation, solved separately in terms of the streamfunction.
- Relaxation damps a nondivergent mode at exactly the relaxation rate.
- With the jet and polar vortex fitted by [Rostami2017](@citet), the fastest-growing mode has ``m = 6``, as they find.

## Reference

```@autodocs
Modules = [QuasilinearEnsembles.LinearStability]
```
