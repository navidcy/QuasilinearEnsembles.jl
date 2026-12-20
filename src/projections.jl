using Oceananigans
using Oceananigans.Fields: AbstractField
using Oceananigans.MultiRegion: MultiRegionField, MultiRegionGrids, getregion, number_of_regions
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid

# Elementwise helpers that also work on multi-region fields (for example on a
# `YinYangGrid`), where broadcasting over the whole field is not supported.
copy_data!(out::AbstractField, f::AbstractField) = (parent(out) .= parent(f); out)
subtract_data!(a::AbstractField, b::AbstractField) = (parent(a) .-= parent(b); a)

function copy_data!(out::MultiRegionField, f::MultiRegionField)
    for r in 1:number_of_regions(out.grid)
        parent(getregion(out, r)) .= parent(getregion(f, r))
    end
    return out
end

function subtract_data!(a::MultiRegionField, b::MultiRegionField)
    for r in 1:number_of_regions(a.grid)
        parent(getregion(a, r)) .-= parent(getregion(b, r))
    end
    return a
end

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

project!(out::AbstractField, ::EnsembleMean, field::AbstractField) = copy_data!(out, field)

function project!(out::AbstractField, ::ZonalMean, field::AbstractField)
    check_regular_zonal_spacing(field.grid)
    # With uniform zonal spacing the cells along a latitude circle have equal areas, so
    # the arithmetic mean over the first index is the exact (area-weighted) zonal mean.
    # Working on `interior` also handles windowed fields, such as the free surface.
    f = interior(field)
    zonal_mean = sum(f, dims=1) ./ size(f, 1)
    interior(out) .= zonal_mean  # broadcasts back along the zonal dimension
    fill_halo_regions!(out)
    return out
end

check_regular_zonal_spacing(grid) = nothing
check_regular_zonal_spacing(grid::ImmersedBoundaryGrid) = check_regular_zonal_spacing(grid.underlying_grid)

function check_regular_zonal_spacing(grid::LatitudeLongitudeGrid)
    grid.Δλᶠᵃᵃ isa Number ||
        throw(ArgumentError("ZonalMean requires a LatitudeLongitudeGrid with uniform longitude spacing."))
    return nothing
end

project!(out::MultiRegionField, ::ZonalMean, field::MultiRegionField) =
    throw(ArgumentError("ZonalMean is not yet supported on multi-region grids (e.g. YinYangGrid); " *
                        "it needs a remap to a LatitudeLongitudeGrid (planned for M4)."))

"""
    complement!(field, P::AbstractProjection, scratch)

Remove the coherent part in place: `field ← (I - P) field`. `scratch` is a field
with the same location as `field`, used to hold `P(field)`.
"""
function complement!(field::AbstractField, P::AbstractProjection, scratch::AbstractField)
    project!(scratch, P, field)
    return subtract_data!(field, scratch)
end
