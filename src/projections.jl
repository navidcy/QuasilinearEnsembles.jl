using Oceananigans
using Oceananigans.Fields: AbstractField
using Oceananigans.MultiRegion: MultiRegionField, MultiRegionGrids, getregion, number_of_regions
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid
using Oceananigans.Architectures: architecture, on_architecture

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

Supertype for projections ``P`` that define the coherent flow. Every projection
implements `project!(out, P, field)`, which writes `P(field)` into `out`. A projection
must be idempotent, ``P(P(f)) = P(f)``, and linear.
"""
abstract type AbstractProjection end

"""
    EnsembleMean()

The coherent flow is the ensemble mean; no spatial projection is applied
(``P = I`` on a single field).
"""
struct EnsembleMean <: AbstractProjection end

"""
    ZonalMean()

The coherent flow is the zonal (first-dimension) average, ``P f = (1/L_λ) ∫ f \\, \\mathrm{d}λ``.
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
        throw(ArgumentError("Zonal projections require a LatitudeLongitudeGrid with uniform longitude spacing."))
    return nothing
end

"""
    ZonalCutoff(K)

Generalised quasilinear (GQL) projection: keep the zonal Fourier modes with
``|m| ≤ K`` and remove the rest. `ZonalCutoff(0)` is `ZonalMean()`.

``m`` counts wavelengths per zonal period of the domain, so on a global
`LatitudeLongitudeGrid` it is the usual zonal wavenumber. Requires a zonally periodic
grid with uniform zonal spacing and ``K < N_λ / 2``, with ``N_λ`` the number of
cells in longitude.
"""
struct ZonalCutoff <: AbstractProjection
    K :: Int
    function ZonalCutoff(K::Integer)
        K ≥ 0 || throw(ArgumentError("ZonalCutoff needs K ≥ 0."))
        return new(K)
    end
end

"""
    RotationalAverage(n)

Average over rotations by ``2π/n`` about the polar axis,

```math
P f(λ) = \\frac{1}{n} \\sum_{q=0}^{n-1} f(λ + 2πq/n) .
```

This keeps the zonal wavenumbers ``m ∈ n\\mathbb{Z}``, so the coherent flow can carry an
``n``-fold symmetric pattern such as Saturn's hexagon (``n = 6``). `RotationalAverage(1)` is
the identity.

Requires a zonally periodic grid with uniform zonal spacing, and the number of cells in
longitude, ``N_λ``, divisible by ``n``.
"""
struct RotationalAverage <: AbstractProjection
    n :: Int
    function RotationalAverage(n::Integer)
        n ≥ 1 || throw(ArgumentError("RotationalAverage needs n ≥ 1."))
        return new(n)
    end
end

Base.summary(::ZonalMean) = "ZonalMean()"
Base.summary(::EnsembleMean) = "EnsembleMean()"
Base.summary(P::ZonalCutoff) = "ZonalCutoff($(P.K))"
Base.summary(P::RotationalAverage) = "RotationalAverage($(P.n))"
Base.show(io::IO, P::AbstractProjection) = print(io, summary(P))

const SpatialProjection = Union{ZonalMean, ZonalCutoff, RotationalAverage}

# One method per projection, to avoid ambiguities with the single-region methods.
# Yin-Yang grids go through a latitude-longitude remap (see yin_yang_projections.jl).
for Projection in (:ZonalMean, :ZonalCutoff, :RotationalAverage)
    @eval function project!(out::MultiRegionField, P::$Projection, field::MultiRegionField)
        is_yin_yang(field.grid) ||
            throw(ArgumentError("$(summary(P)) supports multi-region grids only of the Yin-Yang kind."))
        return project_yin_yang_scalar!(out, P, field)
    end
end

"""
    zonal_fourier_basis(Nλ, K, FT)

Orthonormal (in the discrete sum over `i`) basis of the zonal modes ``|m| ≤ K`` on `Nλ`
equally spaced points, as the columns of an ``N_λ × (2K + 1)`` matrix. The span does not
depend on where the points sit, so the same basis serves cell centres and faces.
"""
function zonal_fourier_basis(Nλ, K, FT=Float64)
    θ = [2π * (i - 1) / Nλ for i in 1:Nλ]
    B = zeros(FT, Nλ, 2K + 1)
    B[:, 1] .= 1 / sqrt(Nλ)
    for m in 1:K
        B[:, 2m]     .= sqrt(2 / Nλ) .* cos.(m .* θ)
        B[:, 2m + 1] .= sqrt(2 / Nλ) .* sin.(m .* θ)
    end
    return B
end

function project!(out::AbstractField, P::ZonalCutoff, field::AbstractField)
    check_regular_zonal_spacing(field.grid)
    P.K == 0 && return project!(out, ZonalMean(), field)

    f = interior(field)
    Nλ = size(f, 1)
    P.K < Nλ / 2 || throw(ArgumentError("ZonalCutoff($(P.K)) needs K < Nλ / 2 = $(Nλ / 2)."))

    B = on_architecture(architecture(field), zonal_fourier_basis(Nλ, P.K, eltype(field)))
    F = reshape(copy(f), Nλ, :)
    interior(out) .= reshape(B * (transpose(B) * F), size(f))
    fill_halo_regions!(out)
    return out
end

function project!(out::AbstractField, P::RotationalAverage, field::AbstractField)
    check_regular_zonal_spacing(field.grid)
    f = interior(field)
    Nλ = size(f, 1)
    Nλ % P.n == 0 || throw(ArgumentError("RotationalAverage($(P.n)) needs Nλ = $Nλ divisible by $(P.n)."))

    shift = Nλ ÷ P.n
    average = copy(f)
    for q in 1:P.n-1
        average .+= circshift(f, (q * shift, 0, 0))
    end
    interior(out) .= average ./ P.n
    fill_halo_regions!(out)
    return out
end

"""
    complement!(field, P::AbstractProjection, scratch)

Remove the coherent part in place, ``f ← (I - P) f`` with ``f`` the `field`. `scratch` is a
field with the same location as `field`, used to hold `P(field)`.
"""
function complement!(field::AbstractField, P::AbstractProjection, scratch::AbstractField)
    project!(scratch, P, field)
    return subtract_data!(field, scratch)
end
