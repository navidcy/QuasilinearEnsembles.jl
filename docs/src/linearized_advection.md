# Linearised advection

Each eddy member is an ordinary `HydrostaticFreeSurfaceModel` whose momentum advection is linearised about the coherent flow:

```julia
coherent = HydrostaticFreeSurfaceModel(grid; momentum_advection = VectorInvariant(), ...)
member   = HydrostaticFreeSurfaceModel(grid; momentum_advection = Linearized(VectorInvariant(), coherent.velocities), ...)
```

The member's velocities ``\boldsymbol{u}'`` are then advected by

```math
B(\boldsymbol{U}, \boldsymbol{u}') + B(\boldsymbol{u}', \boldsymbol{U}) = N(\boldsymbol{U} + \boldsymbol{u}') - N(\boldsymbol{U}) - N(\boldsymbol{u}') ,
```

where ``N(\boldsymbol{a}) = B(\boldsymbol{a}, \boldsymbol{a})`` is the scheme's advection term. The member holds a reference to the coherent velocities, so it always sees the current coherent flow. The curvature (metric) terms of flux-form schemes on the sphere are linearised the same way.

The identity is exact when the scheme is bilinear. That holds for `VectorInvariant()` with its default centred, energy- and enstrophy-conserving settings, and for `Centered()` flux-form advection. Upwind and WENO schemes are not bilinear, so for them `Linearized` is only an approximation.

## Test

The member tendency must equal the centred finite difference of the full nonlinear tendency about the coherent state,

```math
\frac{G(\boldsymbol{U} + \delta\boldsymbol{u}') - G(\boldsymbol{U} - \delta\boldsymbol{u}')}{2\delta},
```

because advection is bilinear and every other term (Coriolis, pressure gradient, free surface) is linear. The test suite checks this on a polar cap, with `VectorInvariant()` and `Centered()`, and on a `YinYangGrid` with `VectorInvariant()`. The relative error is about ``10^{-15}``.
