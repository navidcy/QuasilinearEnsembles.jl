# Ensemble QL model

[`EnsembleQLModel`](@ref) puts the pieces together. It holds

- a *coherent* `HydrostaticFreeSurfaceModel` for ``\boldsymbol{U} = P\boldsymbol{u}``, forced by the eddy flux ``-P\langle N(\boldsymbol{u}')\rangle``, and
- ``N`` *member* `HydrostaticFreeSurfaceModel`s for the eddies ``\boldsymbol{u}'_n``, each with [`Linearized`](@ref) momentum advection about ``\boldsymbol{U}``.

Here ``N(\boldsymbol{a}) = B(\boldsymbol{a}, \boldsymbol{a})`` is the momentum advection term of the chosen scheme and ``\langle\cdot\rangle = N^{-1}\sum_n`` is the ensemble average. The equations are

```math
\begin{aligned}
\partial_t \boldsymbol{U} &= -N(\boldsymbol{U}) - P\langle N(\boldsymbol{u}')\rangle + \text{(linear terms)}, \\
\partial_t \boldsymbol{u}'_n &= -B(\boldsymbol{U}, \boldsymbol{u}'_n) - B(\boldsymbol{u}'_n, \boldsymbol{U}) + \text{(linear terms)} + \boldsymbol{\xi}_n ,
\end{aligned}
```

with the members kept in the range of ``I - P``. The "linear terms" (Coriolis, pressure gradient, free surface, linear closures) are the same in both. The coherent model receives the eddy flux through a [`FieldForcing`](@ref), which also works on multi-region grids.

## Time stepping

Each `time_step!(model, Δt)`

1. advances every member and then the coherent model with their own time steppers,
2. adds an independent realisation of the [`RingForcing`](@ref), ``\sqrt{\Delta t}\,\boldsymbol{\xi}_n``, to each member,
3. projects the coherent state (``\boldsymbol{U} \leftarrow P\boldsymbol{U}``) and removes the coherent part from each member (``\boldsymbol{u}'_n \leftarrow (I-P)\boldsymbol{u}'_n``; for `EnsembleMean()`, the ensemble mean is subtracted from the members),
4. recomputes the eddy flux, and
5. recomputes every model's tendencies with all states at the new time.

Step 5 repeats the tendency computation that each model's own `time_step!` already did with a partly updated state. That doubles the tendency cost. It keeps the scheme simple and correct, and removing it needs a lockstep hook in Oceananigans.

## Energy transfer

The eddy flux only moves energy between the coherent flow and the eddies. If the advection scheme conserves kinetic energy, ``\langle \boldsymbol{w}\cdot N(\boldsymbol{w})\rangle = 0`` for every non-divergent ``\boldsymbol{w}``. Setting ``\boldsymbol{w} = \boldsymbol{U} + s\boldsymbol{u}'`` and taking the coefficient of ``s^2`` gives

```math
\big\langle \boldsymbol{U}\cdot N(\boldsymbol{u}')\big\rangle
+ \big\langle \boldsymbol{u}'\cdot\big[B(\boldsymbol{U},\boldsymbol{u}') + B(\boldsymbol{u}',\boldsymbol{U})\big]\big\rangle = 0 .
```

[`advective_energy_transfer`](@ref) returns the two terms, ensemble-averaged and integrated over the domain. With `VectorInvariant(vorticity_scheme = EnergyConserving())` they cancel to round-off. The default `VectorInvariant()` conserves enstrophy rather than energy, so for it the cancellation is only approximate.

```@example ensemble
using Oceananigans, QuasilinearEnsembles
using Oceananigans.Advection: EnergyConserving
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Operators: δxᶜᶠᶜ, δyᶠᶜᶜ, Δxᶜᶠᶜ, Δyᶠᶜᶜ

grid = LatitudeLongitudeGrid(size = (48, 24, 1), longitude = (0, 360), latitude = (-80, 80), z = (-1, 0))

model = EnsembleQLModel(grid; ensemble_size = 3,
                        momentum_advection = VectorInvariant(vorticity_scheme = EnergyConserving()),
                        free_surface = ExplicitFreeSurface(gravitational_acceleration = 10),
                        coriolis = HydrostaticSphericalCoriolis(),
                        buoyancy = nothing, tracers = ())

# A zonal jet for the coherent flow...
set!(model.coherent, u = (λ, φ, z) -> 20cosd(φ)^2 + 5sind(3φ))

# ...and non-divergent eddies with tilted phase lines, from a streamfunction at cell corners
# that vanishes on the boundaries.
u_from_ψ(i, j, k, grid, ψ) = - δyᶠᶜᶜ(i, j, k, grid, ψ) / Δyᶠᶜᶜ(i, j, k, grid)
v_from_ψ(i, j, k, grid, ψ) = + δxᶜᶠᶜ(i, j, k, grid, ψ) / Δxᶜᶠᶜ(i, j, k, grid)

for (n, member) in enumerate(model.members)
    ψ = Field{Face, Face, Center}(grid)
    set!(ψ, (λ, φ, z) -> 1e6 * sind(180(φ + 80) / 160)^2 * sind((3 + n) * λ + 4φ + 40n) * cosd(2φ))
    fill_halo_regions!(ψ)
    set!(member, u = compute!(Field(KernelFunctionOperation{Face, Center, Center}(u_from_ψ, grid, ψ))),
                 v = compute!(Field(KernelFunctionOperation{Center, Face, Center}(v_from_ψ, grid, ψ))))
end

initialize_ensemble!(model)
transfer = advective_energy_transfer(model)
(; transfer..., relative_imbalance = abs(transfer.coherent + transfer.eddies) / abs(transfer.coherent))
```

## Stochastically forced run

A short run on the same grid, starting from rest and forced at total wavenumber 10:

```@example ensemble
forcing = RingForcing(grid; forcing_wavenumber = 10, energy_injection_rate = 1e-6)

model = EnsembleQLModel(grid; ensemble_size = 4, stochastic_forcing = forcing,
                        free_surface = ExplicitFreeSurface(gravitational_acceleration = 10),
                        coriolis = HydrostaticSphericalCoriolis(),
                        buoyancy = nothing, tracers = ())

eddy_energy(model) = sum(kinetic_energy(m.velocities.u, m.velocities.v) for m in model.members) / length(model.members)

Δt = 600
for _ in 1:20
    time_step!(model, Δt)
end

(time = model.clock.time,
 eddy_kinetic_energy = eddy_energy(model),
 injected = 1e-6 * model.clock.time,
 coherent_kinetic_energy = kinetic_energy(model.coherent.velocities.u, model.coherent.velocities.v))
```

Over this short time the eddy energy is close to the injected energy ``\varepsilon t``. The coherent flow starts to grow through the eddy flux. Jet formation needs much longer runs, which are planned for the benchmarks in M3.

## Supported configurations

| Grid | `ZonalMean()`, `ZonalCutoff(K)`, `RotationalAverage(n)` | `EnsembleMean()` |
|---|---|---|
| `LatitudeLongitudeGrid` (uniform longitude spacing) | yes | yes |
| `YinYangGrid` | yes, up to interpolation error (see [Projections](projections.md)) | yes |

For the non-zonal projections the coherent flow keeps its own nonlinear interactions within the range of ``P``: the coherent state is projected after each step, which drops the part of ``N(\boldsymbol{U})`` outside the range of ``P``, as in GQL. The energy-transfer identity above holds for every orthogonal projection, and the tests check it with a wave-3 coherent flow for `ZonalCutoff(3)` and `RotationalAverage(3)`.

[`advective_energy_transfer`](@ref) works on single-region grids only, since the Yin-Yang panels overlap.

## Yin-Yang versus latitude-longitude

The same run on a `LatitudeLongitudeGrid` and on a `YinYangGrid` should agree away from the poles. The tests start both from one zonal jet and two members of tilted eddies, all set from streamfunctions that vanish poleward of 75°, and use `ZonalMean()` with no stochastic forcing. After 40 steps of 600 s, they compare the eddy-driven change of the zonal-mean zonal flow (the run with eddies minus the run without) at latitudes 20°–60° in both hemispheres.

| Lat-lon grid | Yin-Yang panel | Relative rms difference |
|---|---|---|
| 96 × 48 | 48 × 16 | 0.27 |
| 192 × 96 | 96 × 32 | 0.079 |
| 288 × 144 | 144 × 48 | 0.037 |

The difference falls at about second order with resolution. It comes from the different discretizations and from the Yin-Yang projection's interpolation error. The tests check the first two rows.
