using KernelAbstractions: @kernel, @index
using Oceananigans: fields, prognostic_fields
using Oceananigans.Grids: surface_kernel_parameters
using Oceananigans.ImmersedBoundaries: mask_immersed_field!
using Oceananigans.Models: AbstractModel
using Oceananigans.Models.HydrostaticFreeSurfaceModels: update_vertical_velocities!
using Oceananigans.Operators: Vᶠᶜᶜ, Vᶜᶠᶜ
using Oceananigans.TimeSteppers: QuasiAdamsBashforth2TimeStepper
using Oceananigans.Utils: @apply_regionally, launch!
import Oceananigans.TimeSteppers: time_step!, update_state!

#####
##### A field used as a (discrete-form) forcing, with multi-region support
#####

"""
    FieldForcing(field)

Forcing that returns `field[i, j, k]`. Used to feed the eddy flux back on the coherent
flow. Unlike `Forcing(array)`, it is split region by region on multi-region grids.
"""
struct FieldForcing{F}
    field :: F
end

@inline (f::FieldForcing)(i, j, k, grid, clock, model_fields) = @inbounds f.field[i, j, k]

Adapt.adapt_structure(to, f::FieldForcing) = FieldForcing(adapt(to, f.field))
@inline getregion(f::FieldForcing, r) = FieldForcing(_getregion(f.field, r))
@inline _getregion(f::FieldForcing, r) = FieldForcing(getregion(f.field, r))

#####
##### The model
#####

"""
    EnsembleQLModel

A coherent flow and an ensemble of ``N`` eddy members, stepped in lockstep. See
the constructor `EnsembleQLModel(grid; ...)`.
"""
struct EnsembleQLModel{C, M, P, E, S, F} <: AbstractModel{Nothing, Nothing}
    coherent :: C
    members :: M
    projection :: P
    eddy_flux :: E
    scratch :: S
    stochastic_forcing :: F
end

"""
$(TypedMethodSignatures(defaults = true))

Ensemble quasilinear model. It holds

- `coherent`: a `HydrostaticFreeSurfaceModel` for the coherent flow ``P q``, forced by the
  eddy flux ``-P⟨N(u')⟩``;
- `members`: `ensemble_size` `HydrostaticFreeSurfaceModel`s for the eddies, each with
  `Linearized(momentum_advection, coherent.velocities)`.

Keyword arguments
=================

- `ensemble_size` (required): the number of eddy members.
- `projection`: the [`AbstractProjection`](@ref) that defines the coherent flow.
- `momentum_advection`: the momentum advection scheme.
- `stochastic_forcing`: a [`RingForcing`](@ref) or `nothing`. Each member receives an
  independent realisation every time step.
- `model_kwargs` (for example `coriolis`, `free_surface`, `closure`, `buoyancy`, `tracers`) are
  passed to every model.

Each `time_step!` advances every model, adds the stochastic forcing to the
members, removes the coherent part from the members (``I - P``, or the ensemble mean for
`EnsembleMean()`), projects the coherent flow, recomputes the eddy flux, and updates the
tendencies of every model so they are consistent with the new state.

Each model computes its tendencies once per step, at the end of the ensemble's step: the update
at the end of each model's own `time_step!` is replaced by a cheaper one
(see [`LockstepUpdate`](@ref QuasilinearEnsembles.LockstepUpdate)).
"""
function EnsembleQLModel(grid; ensemble_size,
                         projection = ZonalMean(),
                         momentum_advection = VectorInvariant(),
                         stochastic_forcing = nothing,
                         model_kwargs...)

    haskey(model_kwargs, :forcing) &&
        throw(ArgumentError("EnsembleQLModel sets the coherent model's forcing itself (the eddy flux)."))
    ensemble_size ≥ 1 || throw(ArgumentError("ensemble_size must be at least 1."))
    projection isa EnsembleMean && ensemble_size < 2 &&
        throw(ArgumentError("EnsembleMean needs ensemble_size ≥ 2: a single member equals its own mean."))

    projection isa SpatialProjection && grid isa MultiRegionGrids && !is_yin_yang(grid) &&
        throw(ArgumentError("$(summary(projection)) supports multi-region grids only of the Yin-Yang kind."))

    eddy_flux = (u = XFaceField(grid), v = YFaceField(grid))
    forcing = (u = FieldForcing(eddy_flux.u), v = FieldForcing(eddy_flux.v))

    coherent = HydrostaticFreeSurfaceModel(grid; momentum_advection, forcing, model_kwargs...)

    member_advection = Linearized(momentum_advection, coherent.velocities)
    members = [HydrostaticFreeSurfaceModel(grid; momentum_advection = member_advection, model_kwargs...)
               for _ in 1:ensemble_size]

    scratch = map(similar, prognostic_fields(coherent))

    return EnsembleQLModel(coherent, members, projection, eddy_flux, scratch, stochastic_forcing)
end

ensemble_size(model::EnsembleQLModel) = length(model.members)

Base.summary(model::EnsembleQLModel) =
    string("EnsembleQLModel with ", ensemble_size(model), " members and ", summary(model.projection))

function Base.show(io::IO, model::EnsembleQLModel)
    print(io, summary(model), "\n",
          "├── grid: ", summary(model.coherent.grid), "\n",
          "├── clock: ", summary(model.coherent.clock), "\n",
          "├── momentum advection: ", summary(model.coherent.advection.momentum), "\n",
          "└── stochastic forcing: ", summary(model.stochastic_forcing))
end


Base.getproperty(model::EnsembleQLModel, name::Symbol) =
    name === :clock        ? getfield(model, :coherent).clock :
    name === :grid         ? getfield(model, :coherent).grid :
    name === :architecture ? getfield(model, :coherent).architecture :
    getfield(model, name)

#####
##### Projections of the state
#####

"""
$(TYPEDSIGNATURES)

Project the coherent flow, ``q ← P q``, and remove the coherent part from every member,
``q' ← (I - P) q'``. For `EnsembleMean()` the members have their ensemble mean removed.
"""
function enforce_projection!(model::EnsembleQLModel)
    P = model.projection
    project_coherent!(model, P)
    complement_members!(model, P)
    return model
end

project_coherent!(model, ::EnsembleMean) = nothing

# The horizontal velocities are projected together, as a vector (see `project_vector!`);
# every other prognostic field is projected as a scalar.
scalar_names(fields) = filter(name -> name ∉ (:u, :v), keys(fields))

function project_coherent!(model, P)
    fields, scratch = prognostic_fields(model.coherent), model.scratch
    project_vector!(scratch.u, scratch.v, P, fields.u, fields.v)
    copy_data!(fields.u, scratch.u)
    copy_data!(fields.v, scratch.v)
    for name in scalar_names(fields)
        project!(scratch[name], P, fields[name])
        copy_data!(fields[name], scratch[name])
    end
    return nothing
end

function complement_members!(model, P)
    scratch = model.scratch
    for member in model.members
        fields = prognostic_fields(member)
        complement_vector!(fields.u, fields.v, P, scratch.u, scratch.v)
        for name in scalar_names(fields)
            complement!(fields[name], P, scratch[name])
        end
    end
    return nothing
end

function complement_members!(model, ::EnsembleMean)
    N = ensemble_size(model)
    for name in keys(model.scratch)
        mean = model.scratch[name]
        fill_data!(mean, 0)
        for member in model.members
            axpy_data!(mean, 1 / N, prognostic_fields(member)[name])
        end
        for member in model.members
            subtract_data!(prognostic_fields(member)[name], mean)
        end
    end
    return nothing
end

fill_data!(f::AbstractField, a) = (parent(f) .= a; f)

function fill_data!(f::MultiRegionField, a)
    for r in 1:number_of_regions(f.grid)
        parent(getregion(f, r)) .= a
    end
    return f
end

#####
##### Eddy flux
#####

"""
$(TYPEDSIGNATURES)

Launch `kernel!(args...)` over the interior of `grid`, once per region on a multi-region
grid. `args` that are the grid itself are replaced by the regional grid.
"""
function launch_regions!(kernel!, grid, args...)
    launch!(architecture(grid), grid, :xyz, kernel!, args...)
    return nothing
end

function launch_regions!(kernel!, grid::MultiRegionGrids, args...)
    for r in 1:number_of_regions(grid)
        regional_grid = getregion(grid, r)
        regional_args = map(a -> a === grid ? regional_grid : getregion(a, r), args)
        launch!(architecture(regional_grid), regional_grid, :xyz, kernel!, regional_args...)
    end
    return nothing
end

@kernel function _accumulate_eddy_flux!(Fu, Fv, grid, advection, u′, weight)
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        Fu[i, j, k] -= weight * (U_dot_∇u(i, j, k, grid, advection, u′) +
                                 U_dot_∇u_hydrostatic_metric(i, j, k, grid, advection, u′, u′))
        Fv[i, j, k] -= weight * (U_dot_∇v(i, j, k, grid, advection, u′) +
                                 U_dot_∇v_hydrostatic_metric(i, j, k, grid, advection, u′, u′))
    end
end

"""
$(TYPEDSIGNATURES)

Compute the eddy forcing of the coherent flow, ``-P⟨N(u')⟩``, where ``N(u')`` is the
momentum advection of each member by itself and ``⟨⋅⟩`` is the ensemble average.
"""
function compute_eddy_flux!(model::EnsembleQLModel)
    Fu, Fv = model.eddy_flux
    fill_data!(Fu, 0)
    fill_data!(Fv, 0)

    grid = model.grid
    advection = model.coherent.advection.momentum
    weight = 1 / ensemble_size(model)

    for member in model.members
        launch_regions!(_accumulate_eddy_flux!, grid, Fu, Fv, grid, advection, member.velocities, weight)
    end

    project_eddy_flux!(model, model.projection)
    return model
end

project_eddy_flux!(model, ::EnsembleMean) = nothing

function project_eddy_flux!(model, P)
    F, scratch = model.eddy_flux, model.scratch
    project_vector!(scratch.u, scratch.v, P, F.u, F.v)
    copy_data!(F.u, scratch.u)
    copy_data!(F.v, scratch.v)
    return nothing
end

#####
##### Time stepping
#####

# NOTE: `LockstepUpdate` and its `update_state!` method work around the lack of a hook in
# Oceananigans to skip the `update_state!` at the end of `time_step!`. If they turn out
# useful, move them to Oceananigans, for example as a keyword argument
# `time_step!(model, Δt; update_state = false)`, and delete them here.
# See https://github.com/navidcy/QuasilinearEnsembles.jl/issues/9.

"""
    LockstepUpdate()

Pass as the `callbacks` of a model's `time_step!` to leave out the tendency computation at the
end of the step. `time_step!` hands its `callbacks` on to `update_state!`, so the choice is made
by dispatch. It is an empty collection of callbacks.

Use it only when `update_state!(model)` is called before the model's next step, as
`time_step!(::EnsembleQLModel, Δt)` does. Otherwise the next step uses old tendencies.
"""
struct LockstepUpdate end

Base.iterate(::LockstepUpdate, state = nothing) = nothing

"""
$(TYPEDSIGNATURES)

Update only what the ensemble needs between a model's own step and the full `update_state!`
that ends the ensemble's step: the tracer halos, which the Yin-Yang projections read, and the
vertical velocity, which the eddy flux reads. Tendencies, pressure and closure fields keep
their old values.

Before the first step this is a full `update_state!`, because `time_step!` has then just
reconciled the free surface and the vertical coordinate with the velocities.
"""
function update_state!(model::HydrostaticFreeSurfaceModel{<:QuasiAdamsBashforth2TimeStepper}, ::LockstepUpdate)
    model.clock.iteration == 0 && return update_state!(model)

    grid = model.grid
    @apply_regionally mask_immersed_field!(model.tracers)
    fill_halo_regions!(model.tracers, model.clock, fields(model))
    @apply_regionally begin
        surface_params = surface_kernel_parameters(grid)
        update_vertical_velocities!(model.velocities, model.vertical_coordinate, grid, model, parameters=surface_params)
    end

    return nothing
end

"""
$(TYPEDSIGNATURES)

Enforce the projection, compute the eddy flux and update every model's state. Called
automatically on the first time step; call it yourself after `set!`ting the models
by hand if you need consistent tendencies before stepping.
"""
function initialize_ensemble!(model::EnsembleQLModel)
    enforce_projection!(model)
    compute_eddy_flux!(model)
    update_state!(model.coherent)
    foreach(update_state!, model.members)
    return model
end

"""
$(TypedMethodSignatures(defaults = true))

Advance the coherent flow and every member by `Δt` in lockstep. With `euler = true` the step
is a forward Euler step. `callbacks` are passed to the coherent model's `update_state!`.
"""
function time_step!(model::EnsembleQLModel, Δt; callbacks = [], euler = false)
    model.clock.iteration == 0 && initialize_ensemble!(model)

    # Members first: on their first step they update their state, which must see the
    # coherent flow at the old time.
    for member in model.members
        time_step!(member, Δt; euler, callbacks = LockstepUpdate())
    end
    time_step!(model.coherent, Δt; euler, callbacks = LockstepUpdate())

    forcing = model.stochastic_forcing
    if !isnothing(forcing)
        for member in model.members
            apply_stochastic_forcing!(member, forcing, Δt)
        end
    end

    enforce_projection!(model)
    compute_eddy_flux!(model)

    # Compute the tendencies, once per model, with the coherent flow, the eddy flux and
    # the members all at the new time.
    update_state!(model.coherent, callbacks)
    for member in model.members
        update_state!(member)
    end

    return nothing
end

#####
##### Energy diagnostics
#####

@inline u_times_F(i, j, k, grid, u, F) = @inbounds Vᶠᶜᶜ(i, j, k, grid) * u[i, j, k] * F[i, j, k]
@inline v_times_F(i, j, k, grid, v, F) = @inbounds Vᶜᶠᶜ(i, j, k, grid) * v[i, j, k] * F[i, j, k]

@inline function u′_times_Lu(i, j, k, grid, advection, u′)
    Lu = U_dot_∇u(i, j, k, grid, advection, u′) + U_dot_∇u_hydrostatic_metric(i, j, k, grid, advection, u′, u′)
    return @inbounds Vᶠᶜᶜ(i, j, k, grid) * u′.u[i, j, k] * Lu
end

@inline function v′_times_Lv(i, j, k, grid, advection, u′)
    Lv = U_dot_∇v(i, j, k, grid, advection, u′) + U_dot_∇v_hydrostatic_metric(i, j, k, grid, advection, u′, u′)
    return @inbounds Vᶜᶠᶜ(i, j, k, grid) * u′.v[i, j, k] * Lv
end

volume_sum(op) = sum(interior(compute!(Field(op))))

"""
$(TYPEDSIGNATURES)

Return `(coherent, eddies)`: the rates at which momentum advection changes the kinetic
energy of the coherent flow and the ensemble-mean kinetic energy of the eddies,
integrated over the domain (units of energy per unit density per unit time, times
volume). With an energy-conserving advection scheme and non-divergent velocities the two
cancel: the eddy flux only moves energy between the coherent flow and the eddies.

Only single-region grids are supported.
"""
function advective_energy_transfer(model::EnsembleQLModel)
    grid = model.grid
    grid isa MultiRegionGrids &&
        throw(ArgumentError("advective_energy_transfer does not support multi-region grids."))

    U = model.coherent.velocities
    Fu, Fv = model.eddy_flux
    coherent = volume_sum(KernelFunctionOperation{Face, Center, Center}(u_times_F, grid, U.u, Fu)) +
               volume_sum(KernelFunctionOperation{Center, Face, Center}(v_times_F, grid, U.v, Fv))

    eddies = zero(coherent)
    for member in model.members
        advection = member.advection.momentum
        u′ = member.velocities
        eddies -= volume_sum(KernelFunctionOperation{Face, Center, Center}(u′_times_Lu, grid, advection, u′)) +
                  volume_sum(KernelFunctionOperation{Center, Face, Center}(v′_times_Lv, grid, advection, u′))
    end

    return (; coherent, eddies = eddies / ensemble_size(model))
end
