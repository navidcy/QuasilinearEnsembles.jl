"""
    QuasilinearEnsembles

Ensemble quasilinear (QL) and generalised quasilinear (GQL) simulations on top of
Oceananigans. The flow is split by a projection ``P`` into a coherent part, ``P q``, and
eddies, ``(I - P) q``. The eddies are represented by an ensemble of ``N`` members, each
evolving under dynamics linearised about the coherent flow. The ensemble-averaged eddy
flux feeds back on the coherent flow.

See the design notes in the project plan for the milestones (M0–M5).
"""
module QuasilinearEnsembles

export AbstractProjection, EnsembleMean, ZonalMean, ZonalCutoff, RotationalAverage, project!, complement!
export project_vector!, complement_vector!
export Linearized
export RingForcing, apply_stochastic_forcing!, kinetic_energy
export EnsembleQLModel, FieldForcing, initialize_ensemble!, enforce_projection!, compute_eddy_flux!
export advective_energy_transfer

using DocStringExtensions
using DocStringExtensions: TypedMethodSignatures

include("projections.jl")
include("yin_yang_projections.jl")
include("linearized_advection.jl")
include("stochastic_forcing.jl")
include("ensemble_model.jl")
include("LinearStability.jl")

end # module
