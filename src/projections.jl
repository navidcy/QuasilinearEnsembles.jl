using Oceananigans
using Oceananigans.Fields: AbstractField

"""
    AbstractProjection

Supertype for projections `P` that define the coherent flow. Every projection
implements `project!(out, P, field)`, which writes `P(field)` into `out`. A projection
must be idempotent, `P(P(f)) = P(f)`, and linear.
"""
abstract type AbstractProjection end

"""
    EnsembleMean()

The coherent flow is the ensemble mean; no spatial projection is applied
(`P = I` on a single field).
"""
struct EnsembleMean <: AbstractProjection end

"""
    ZonalMean()

The coherent flow is the zonal (first-dimension) average, `P f = (1/Lλ) ∫ f dλ`.
Valid on grids whose first dimension is periodic in longitude, for example a
`LatitudeLongitudeGrid` with `topology = (Periodic, Bounded, ...)`.
"""
struct ZonalMean <: AbstractProjection end

"""
    project!(out, P::AbstractProjection, field)

Write `P(field)` into `out`. `out` and `field` live on the same grid and location.
"""
function project! end

function project!(out::AbstractField, ::EnsembleMean, field::AbstractField)
    parent(out) .= parent(field)
    return out
end

function project!(out::AbstractField, ::ZonalMean, field::AbstractField)
    # Area-weighted average over the zonal direction. On a latitude-longitude grid the
    # cell areas along a latitude circle are equal, so this is the exact zonal mean.
    zonal_average = Field(Average(field, dims=1))
    compute!(zonal_average)
    out .= zonal_average  # broadcasts the reduced field back along the zonal dimension
    return out
end

"""
    complement!(field, P::AbstractProjection, scratch)

Remove the coherent part in place: `field ← (I - P) field`. `scratch` is a field
with the same location as `field`, used to hold `P(field)`.
"""
function complement!(field::AbstractField, P::AbstractProjection, scratch::AbstractField)
    project!(scratch, P, field)
    parent(field) .-= parent(scratch)
    return field
end
