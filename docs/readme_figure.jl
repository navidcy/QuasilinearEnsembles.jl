# Generates docs/src/assets/projection.png, the figure in the README.
# Run with: julia --project=docs docs/readme_figure.jl

using Oceananigans
using Oceananigans.Grids: λnodes, φnodes
using Oceananigans.MultiRegion: getregion, number_of_regions
using QuasilinearEnsembles
using CairoMakie
using CairoMakie.GeometryBasics: Mesh, QuadFace

grid = YinYangGrid(size = (270, 90, 1), z = (-1, 0)) # two panels at 1° that cover the whole sphere

f, Pf, g = CenterField(grid), CenterField(grid), CenterField(grid)
set!(f, (λ, φ, z) -> cosd(12φ) + sind(6λ) * sind(8φ))

project!(Pf, ZonalMean(), f)     # coherent part: the zonal mean
set!(g, f)
complement!(g, ZonalMean(), Pf)  # eddies: g = (I - P) f

# Plot the cell centers of both panels as one mesh on the unit sphere. The panels overlap, so there are no gaps.
panels = [getregion(grid, r) for r in 1:number_of_regions(grid)]
nodal_values(f) = reduce(vcat, vec(interior(getregion(f, r), :, :, 1)) for r in eachindex(panels))

on_sphere(λ, φ) = Point3f(cosd(φ) * cosd(λ), cosd(φ) * sind(λ), sind(φ))
centers(panel) = on_sphere.(λnodes(panel, Center(), Center()), φnodes(panel, Center(), Center()))
points = map(centers, panels)

function quads(offset, (Nx, Ny))
    n(i, j) = offset + i + (j - 1) * Nx
    return [QuadFace(n(i, j), n(i+1, j), n(i+1, j+1), n(i, j+1)) for i in 1:Nx-1 for j in 1:Ny-1]
end

vertices = reduce(vcat, vec.(points))
faces = vcat(quads(0, size(points[1])), quads(length(points[1]), size(points[2])))
sphere = Mesh(vertices, faces)

fields = (nodal_values(f), nodal_values(Pf), nodal_values(g))
titles = ("f", "P f  (zonal mean)", "(I − P) f  (eddies)")
c = maximum(abs, fields[1])

fig = Figure(size = (1200, 460), fontsize = 18)
for (n, (data, title)) in enumerate(zip(fields, titles))
    ax = Axis3(fig[1, n]; aspect = :data, azimuth = -π/4, elevation = π/8, title, titlegap = 0,
               protrusions = (0, 0, 0, 30), viewmode = :fitzoom)
    mesh!(ax, sphere; color = data, colormap = :balance, colorrange = (-c, c), shading = NoShading)
    hidedecorations!(ax); hidespines!(ax)
end
Label(fig[1, 1:3, Bottom()], "f = cos 12φ + sin 6λ sin 8φ on a Yin-Yang grid that covers the whole sphere", padding = (0, 0, 0, 10))
Label(fig[1, 2, Left()], "=", fontsize = 40, padding = (0, 10, 0, 0))
Label(fig[1, 3, Left()], "+", fontsize = 40, padding = (0, 10, 0, 0))
Colorbar(fig[1, 4]; colormap = :balance, colorrange = (-c, c))

save(joinpath(@__DIR__, "src", "assets", "projection.png"), fig; px_per_unit = 1.5)
