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

## Example

```@example stability
using QuasilinearEnsembles.LinearStability

flow = BalancedZonalFlow(φ -> 104exp(-(φ - 75.5)^2 / 3.3); depth = 110e3, radius = 58232e3,
                         rotation_rate = 1.638e-4, gravitational_acceleration = 10.44)

for m in 4:2:10
    mode = first(normal_modes(flow, m; latitude = (55, 90)))
    println("m = ", m, ": ", round(86400growth_rate(mode), digits = 2), " per day at ", round(energy_latitude(mode), digits = 1), "°")
end
```

A wind with several jets has several unstable modes at each ``m``. [`energy_latitude`](@ref QuasilinearEnsembles.LinearStability.energy_latitude) tells which jet a mode belongs to.

`experiments/saturn_jet_stability` applies this to Saturn's hexagon and decagon jets with the observed Cassini winds.

## Tests

- Rossby–Haurwitz waves on solid-body rotation have the exact frequencies in a deep layer.
- Growth rates in a deep layer match those of the barotropic vorticity equation, solved separately in terms of the streamfunction.
- Relaxation damps a nondivergent mode at exactly the relaxation rate.
- With the jet and polar vortex fitted by [Rostami2017](@citet), the fastest-growing mode has ``m = 6``, as they find.

## Reference

```@autodocs
Modules = [QuasilinearEnsembles.LinearStability]
```
