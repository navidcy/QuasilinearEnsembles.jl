using Adapt
using Oceananigans.Advection: U_dot_∇u, U_dot_∇v, U_dot_∇u_hydrostatic_metric, U_dot_∇v_hydrostatic_metric
using Oceananigans.Grids: AbstractHorizontallyCurvilinearGrid, OrthogonalSphericalShellGrid
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid
using Oceananigans.Utils: sum_of_velocities
import Oceananigans.Advection
import Oceananigans.TimeSteppers
import Oceananigans.Grids: required_halo_size_x, required_halo_size_y, required_halo_size_z
import Oceananigans.Models.HydrostaticFreeSurfaceModels: validate_momentum_advection
import Oceananigans.Utils: getregion, _getregion

"""
    Linearized(scheme, background)

Momentum advection linearised about the `background` velocities ``U = (u, v, w)``.
A model whose `momentum_advection` is `Linearized(scheme, background)`, and whose prognostic
velocities are ``u'``, advects momentum with

```math
B(U, u') + B(u', U),
```

where ``B(a, b)`` is the advection of ``b`` by ``a`` given by `scheme`. This is computed as
``N(U + u') - N(U) - N(u')``, with ``N(a) = B(a, a)`` the advection term of `scheme`. That
is exact when `scheme` is bilinear in the velocities, as it is for `VectorInvariant()`
with its default (centred, energy-conserving) settings and for `Centered()` flux-form
advection. For upwind or WENO schemes it is an approximation.

`background` is a `NamedTuple` `(; u, v, w)`, usually the `velocities` of the model
that evolves the coherent flow. It is referenced, not copied, so the members always see
the current coherent flow.
"""
struct Linearized{S, U}
    scheme :: S
    background :: U
end

Base.summary(a::Linearized) = "Linearized($(summary(a.scheme)))"
Base.show(io::IO, a::Linearized) = print(io, summary(a))

Adapt.adapt_structure(to, a::Linearized) = Linearized(adapt(to, a.scheme), adapt(to, a.background))

@inline getregion(a::Linearized, r) = Linearized(_getregion(a.scheme, r), _getregion(a.background, r))
@inline _getregion(a::Linearized, r) = Linearized(getregion(a.scheme, r), getregion(a.background, r))

# Implicit vertical advection is not linearised, so only explicit schemes are supported.
TimeSteppers.time_discretization(a::Linearized) = TimeSteppers.time_discretization(a.scheme)

required_halo_size_x(a::Linearized) = required_halo_size_x(a.scheme)
required_halo_size_y(a::Linearized) = required_halo_size_y(a.scheme)
required_halo_size_z(a::Linearized) = required_halo_size_z(a.scheme)

# One method per grid type that Oceananigans dispatches on, to avoid ambiguities.
for Grid in (:RectilinearGrid, :AbstractHorizontallyCurvilinearGrid, :OrthogonalSphericalShellGrid, :ImmersedBoundaryGrid)
    @eval validate_momentum_advection(a::Linearized, grid::$Grid) =
        Linearized(validate_momentum_advection(a.scheme, grid), a.background)
end

@inline function Advection.U_dot_∇u(i, j, k, grid, a::Linearized, u′)
    U = a.background
    U_plus_u′ = sum_of_velocities(U, u′)
    return (U_dot_∇u(i, j, k, grid, a.scheme, U_plus_u′)
          - U_dot_∇u(i, j, k, grid, a.scheme, U)
          - U_dot_∇u(i, j, k, grid, a.scheme, u′))
end

@inline function Advection.U_dot_∇v(i, j, k, grid, a::Linearized, u′)
    U = a.background
    U_plus_u′ = sum_of_velocities(U, u′)
    return (U_dot_∇v(i, j, k, grid, a.scheme, U_plus_u′)
          - U_dot_∇v(i, j, k, grid, a.scheme, U)
          - U_dot_∇v(i, j, k, grid, a.scheme, u′))
end

# Curvature (metric) terms of flux-form advection on curvilinear grids. They are
# quadratic in the velocities, so they are linearised the same way. (They vanish for
# `VectorInvariant`.)
# Defined for a generic grid and for horizontally curvilinear grids, to avoid method
# ambiguities with Oceananigans' own methods.
for Grid in (:Any, :(Oceananigans.Advection.HCGOrIBG))
    @eval begin
        @inline function Advection.U_dot_∇u_hydrostatic_metric(i, j, k, grid::$Grid, a::Linearized, u′, ::Any)
            U = a.background
            U_plus_u′ = sum_of_velocities(U, u′)
            return (U_dot_∇u_hydrostatic_metric(i, j, k, grid, a.scheme, U_plus_u′, U_plus_u′)
                  - U_dot_∇u_hydrostatic_metric(i, j, k, grid, a.scheme, U, U)
                  - U_dot_∇u_hydrostatic_metric(i, j, k, grid, a.scheme, u′, u′))
        end

        @inline function Advection.U_dot_∇v_hydrostatic_metric(i, j, k, grid::$Grid, a::Linearized, u′, ::Any)
            U = a.background
            U_plus_u′ = sum_of_velocities(U, u′)
            return (U_dot_∇v_hydrostatic_metric(i, j, k, grid, a.scheme, U_plus_u′, U_plus_u′)
                  - U_dot_∇v_hydrostatic_metric(i, j, k, grid, a.scheme, U, U)
                  - U_dot_∇v_hydrostatic_metric(i, j, k, grid, a.scheme, u′, u′))
        end
    end
end
