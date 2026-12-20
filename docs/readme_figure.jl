# Generates docs/src/assets/projection.png, the figure in the README.
# Run with: julia --project=docs docs/readme_figure.jl

using Oceananigans
using QuasilinearEnsembles
using CairoMakie

grid = LatitudeLongitudeGrid(size = (180, 50, 1), longitude = (0, 360), latitude = (60, 85),
                             z = (-1, 0), topology = (Periodic, Bounded, Bounded))

f, Pf, g = CenterField(grid), CenterField(grid), CenterField(grid)
set!(f, (λ, φ, z) -> cosd(φ) + sind(6λ) * sind(2φ))

project!(Pf, ZonalMean(), f)     # coherent part: the zonal mean
set!(g, f)
complement!(g, ZonalMean(), Pf)  # eddies: g = (I - P) f

# Polar view: radius is colatitude, closed at λ = 360°.
λ = vcat(λnodes(grid, Center()), 360 + λnodes(grid, Center())[1])
φ = φnodes(grid, Center())
x = [(90 - φj) * cosd(λi) for λi in λ, φj in φ]
y = [(90 - φj) * sind(λi) for λi in λ, φj in φ]
wrap(a) = vcat(a, a[1:1, :])

fields = (wrap(interior(f, :, :, 1)), wrap(interior(Pf, :, :, 1)), wrap(interior(g, :, :, 1)))
titles = ("f", "P f  (zonal mean)", "(I − P) f  (eddies)")
c = maximum(abs, fields[1])

fig = Figure(size = (1200, 430), fontsize = 18)
for (n, (data, title)) in enumerate(zip(fields, titles))
    ax = Axis(fig[1, n]; aspect = DataAspect(), title)
    surface!(ax, x, y, zero(x); color = data, colormap = :balance, colorrange = (-c, c), shading = NoShading)
    hidedecorations!(ax); hidespines!(ax)
end
Label(fig[1, 1:3, Bottom()], "f = cos φ + sin 6λ sin 2φ on a polar cap, 60°N–85°N, seen from above the pole", padding = (0, 0, 0, 10))
Label(fig[1, 2, Left()], "=", fontsize = 40, padding = (0, 10, 0, 0))
Label(fig[1, 3, Left()], "+", fontsize = 40, padding = (0, 10, 0, 0))
Colorbar(fig[1, 4]; colormap = :balance, colorrange = (-c, c))

save(joinpath(@__DIR__, "src", "assets", "projection.png"), fig; px_per_unit = 1.5)
