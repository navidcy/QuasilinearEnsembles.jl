using KernelAbstractions: @kernel, @index
using Oceananigans.Fields: location
using Oceananigans.Grids: λnode, φnode
using Oceananigans.MultiRegion: YinYangPartition, latitude_longitude_grid, remap!, yin_yang_remapping, yin_yang_connectivity
using Oceananigans.Operators: rotation_angle
using Oceananigans.Utils: launch!

#####
##### Zonal and rotational projections on Yin-Yang grids
#####
##### A field is remapped from the two panels onto a global latitude-longitude grid (with
##### Oceananigans' Yin-Yang remapping: each node is interpolated from the panel that owns it,
##### and vectors are rotated into eastward and northward components). The projection acts on
##### the rows of that grid, and the result is interpolated bilinearly back onto the nodes of
##### each panel (and rotated back into the panel basis for vectors).
#####
##### Unlike on a latitude-longitude grid, the result is exact only up to interpolation error:
##### `P` is idempotent and self-adjoint only to that accuracy.
#####

is_yin_yang(grid) = grid isa MultiRegionGrids && grid.partition isa YinYangPartition

struct YinYangProjectionPlan{G, L, F, S, R, B}
    grid :: G
    latlon :: L
    latlon_fields :: F   # four CCC scratch fields on `latlon`
    surface :: S         # a CCC scratch field on the Yin-Yang grid, for single-level fields
    remappings :: R      # Dict: source location(s) => remapping tables
    back :: B            # Dict: destination location => per-panel interpolation tables
end

const YIN_YANG_PLANS = IdDict{Any, Any}()

latlon_size(grid, P) = (4, 2) .* yin_yang_connectivity(grid).core_size[2]

function latlon_size(grid, P::RotationalAverage)
    Nλ, Nφ = (4, 2) .* yin_yang_connectivity(grid).core_size[2]
    return (P.n * cld(Nλ, P.n), Nφ)
end

function latlon_size(grid, P::ZonalCutoff)
    Nλ, Nφ = (4, 2) .* yin_yang_connectivity(grid).core_size[2]
    return (max(Nλ, 2P.K + 2), Nφ)
end

function yin_yang_projection_plan(grid, P)
    size = latlon_size(grid, P)
    return get!(YIN_YANG_PLANS, (grid, size)) do
        latlon = latitude_longitude_grid(grid; size)
        latlon_fields = Tuple(CenterField(latlon) for _ in 1:4)
        surface = CenterField(grid)
        YinYangProjectionPlan(grid, latlon, latlon_fields, surface, Dict{Any, Any}(), Dict{Any, Any}())
    end
end

remapping(plan, destination, source) =
    get!(() -> yin_yang_remapping(destination, source), plan.remappings, locations_of(source))

locations_of(f::AbstractField) = location(f)
locations_of(fs::Tuple) = map(location, fs)

#####
##### Bilinear interpolation from the latitude-longitude grid back to the panels
#####

function back_interpolation(plan, loc)
    return get!(plan.back, loc) do
        grid, latlon = plan.grid, plan.latlon
        Nλ, Nφ = size(latlon, (Center(), Center(), Center()))[1:2]
        Δλ, Δφ = 360 / Nλ, 180 / Nφ
        map(1:number_of_regions(grid)) do r
            panel = on_architecture(CPU(), getregion(grid, r))
            ℓx, ℓy = loc[1](), loc[2]()
            Nx, Ny = size(panel, (ℓx, ℓy, Center()))[1:2]
            tables = (i₀ = zeros(Int, Nx, Ny), i₁ = zeros(Int, Nx, Ny), j₀ = zeros(Int, Nx, Ny),
                      wλ = zeros(Nx, Ny), wφ = zeros(Nx, Ny), cosθ = zeros(Nx, Ny), sinθ = zeros(Nx, Ny))
            for j in 1:Ny, i in 1:Nx
                λ = Float64(λnode(i, j, 1, panel, ℓx, ℓy, Center()))
                φ = Float64(φnode(i, j, 1, panel, ℓx, ℓy, Center()))
                x = mod(λ + 180, 360) / Δλ + 1/2
                i₀ = floor(Int, x)
                tables.wλ[i, j] = x - i₀
                tables.i₀[i, j] = i₀ == 0 ? Nλ : i₀
                tables.i₁[i, j] = mod(i₀, Nλ) + 1
                y = (φ + 90) / Δφ + 1/2
                j₀ = clamp(floor(Int, y), 1, Nφ - 1)
                tables.j₀[i, j] = j₀
                tables.wφ[i, j] = clamp(y - j₀, 0, 1)
                θ = rotation_angle(i, j, panel, ℓx, ℓy)
                tables.cosθ[i, j] = cos(θ)
                tables.sinθ[i, j] = sin(θ)
            end
            arch = architecture(grid)
            FT = eltype(grid)
            (i₀ = on_architecture(arch, tables.i₀), i₁ = on_architecture(arch, tables.i₁),
             j₀ = on_architecture(arch, tables.j₀),
             wλ = on_architecture(arch, FT.(tables.wλ)), wφ = on_architecture(arch, FT.(tables.wφ)),
             cosθ = on_architecture(arch, FT.(tables.cosθ)), sinθ = on_architecture(arch, FT.(tables.sinθ)))
        end
    end
end

@inline function bilinear(g, t, i, j, k)
    @inbounds begin
        i₀, i₁, j₀ = t.i₀[i, j], t.i₁[i, j], t.j₀[i, j]
        wλ, wφ = t.wλ[i, j], t.wφ[i, j]
        south = (1 - wλ) * g[i₀, j₀, k]     + wλ * g[i₁, j₀, k]
        north = (1 - wλ) * g[i₀, j₀ + 1, k] + wλ * g[i₁, j₀ + 1, k]
    end
    return (1 - wφ) * south + wφ * north
end

@kernel function _interpolate_scalar_back!(out, g, tables)
    i, j, k = @index(Global, NTuple)
    @inbounds out[i, j, k] = bilinear(g, tables, i, j, k)
end

@kernel function _interpolate_vector_component_back!(out, gu, gv, ::Val{C}, tables) where C
    i, j, k = @index(Global, NTuple)
    @inbounds begin
        uₑ = bilinear(gu, tables, i, j, k)
        vₑ = bilinear(gv, tables, i, j, k)
        cosθ, sinθ = tables.cosθ[i, j], tables.sinθ[i, j]
        # The intrinsic (panel) components of the geographic vector (uₑ, vₑ)
        out[i, j, k] = C == 1 ? uₑ * cosθ - vₑ * sinθ : uₑ * sinθ + vₑ * cosθ
    end
end

function interpolate_back!(out, plan, kernel!, args...)
    tables = back_interpolation(plan, location(out)[1:2])
    for r in 1:number_of_regions(out.grid)
        regional = getregion(out, r)
        Nx, Ny, Nz = size(interior(regional))
        launch!(architecture(regional.grid), regional.grid, (Nx, Ny, Nz), kernel!,
                interior(regional), args..., tables[r])
    end
    return out
end

#####
##### Scalars
#####

needs_surface_copy(f) = location(f, 3) === Face || size(interior(getregion(f, 1)), 3) != size(f.grid, 3)

# Copy the (single-level) interior of `f` into level 1 of the Yin-Yang scratch field, or back.
function copy_level!(dest::MultiRegionField, src::MultiRegionField)
    for r in 1:number_of_regions(dest.grid)
        d, s = interior(getregion(dest, r)), interior(getregion(src, r))
        view(d, :, :, 1:size(s, 3)) .= view(s, :, :, 1:size(s, 3))
    end
    return dest
end

function copy_level_back!(dest::MultiRegionField, src::MultiRegionField)
    for r in 1:number_of_regions(dest.grid)
        d, s = interior(getregion(dest, r)), interior(getregion(src, r))
        d .= view(s, :, :, 1:size(d, 3))
    end
    return dest
end

function project_yin_yang_scalar!(out, P, field)
    plan = yin_yang_projection_plan(field.grid, P)
    g, Pg, _, _ = plan.latlon_fields

    if needs_surface_copy(field)
        s = plan.surface
        copy_level!(s, field)
        remap!(g, s, remapping(plan, g, s))
        project!(Pg, P, g)
        interpolate_back!(s, plan, _interpolate_scalar_back!, Pg.data)
        copy_level_back!(out, s)
    else
        location(field)[1:2] == (Center, Center) ||
            throw(ArgumentError("Projections on Yin-Yang grids support scalars at (Center, Center) and velocities."))
        remap!(g, field, remapping(plan, g, field))
        project!(Pg, P, g)
        interpolate_back!(out, plan, _interpolate_scalar_back!, Pg.data)
    end

    fill_halo_regions!(out)
    return out
end

#####
##### Horizontal vectors
#####

"""
    project_vector!(Pu, Pv, P, u, v)

Project the horizontal vector `(u, v)`. On latitude-longitude grids each component is
projected separately; on Yin-Yang grids the geographic (eastward and northward) components
are projected, since the panel components of a vector are not scalars.
"""
function project_vector!(Pu, Pv, P, u, v)
    project!(Pu, P, u)
    project!(Pv, P, v)
    return Pu, Pv
end

project_vector!(Pu::MultiRegionField, Pv::MultiRegionField, P::EnsembleMean, u::MultiRegionField, v::MultiRegionField) =
    (project!(Pu, P, u), project!(Pv, P, v))

function project_vector!(Pu::MultiRegionField, Pv::MultiRegionField, P::AbstractProjection,
                         u::MultiRegionField, v::MultiRegionField)

    is_yin_yang(u.grid) || throw(ArgumentError("$(summary(P)) supports multi-region grids only of the Yin-Yang kind."))
    plan = yin_yang_projection_plan(u.grid, P)
    uₑ, vₑ, Puₑ, Pvₑ = plan.latlon_fields

    remap!((uₑ, vₑ), (u, v), remapping(plan, uₑ, (u, v)))
    project!(Puₑ, P, uₑ)
    project!(Pvₑ, P, vₑ)
    interpolate_back!(Pu, plan, _interpolate_vector_component_back!, Puₑ.data, Pvₑ.data, Val(1))
    interpolate_back!(Pv, plan, _interpolate_vector_component_back!, Puₑ.data, Pvₑ.data, Val(2))

    fill_halo_regions!((Pu, Pv))
    return Pu, Pv
end

"""
    complement_vector!(u, v, P, su, sv)

Remove the coherent part of the horizontal vector `(u, v)` in place, using the scratch
fields `su` and `sv`.
"""
function complement_vector!(u, v, P, su, sv)
    project_vector!(su, sv, P, u, v)
    subtract_data!(u, su)
    subtract_data!(v, sv)
    return u, v
end
