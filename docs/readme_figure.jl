# Generates docs/src/assets/projection.png, the figure in the README.
# Run with: julia --project=docs docs/readme_figure.jl

using Oceananigans
using QuasilinearEnsembles
using CairoMakie

grid = LatitudeLongitudeGrid(size = (360, 160, 1), longitude = (0, 360), latitude = (-80, 80),
                             z = (-1, 0), topology = (Periodic, Bounded, Bounded))

f, Pf, g = CenterField(grid), CenterField(grid), CenterField(grid)
set!(f, (λ, φ, z) -> cosd(2φ) + sind(6λ) * sind(2φ))

project!(Pf, ZonalMean(), f)     # coherent part: the zonal mean
set!(g, f)
complement!(g, ZonalMean(), Pf)  # eddies: g = (I - P) f

# Plot on the sphere, closed at λ = 360°. A faint gray sphere underneath fills the poles beyond ±80°.
λ = vcat(λnodes(grid, Center()), 360 + λnodes(grid, Center())[1])
φ = φnodes(grid, Center())
x = [cosd(φj) * cosd(λi) for λi in λ, φj in φ]
y = [cosd(φj) * sind(λi) for λi in λ, φj in φ]
z = [sind(φj)            for λi in λ, φj in φ]
wrap(a) = vcat(a, a[1:1, :])

λs = range(0, 360, length = 121)
φs = range(-90, 90, length = 91)
xs = [cosd(φ) * cosd(λ) for λ in λs, φ in φs]
ys = [cosd(φ) * sind(λ) for λ in λs, φ in φs]
zs = [sind(φ)           for λ in λs, φ in φs]

fields = (wrap(interior(f, :, :, 1)), wrap(interior(Pf, :, :, 1)), wrap(interior(g, :, :, 1)))
titles = ("f", "P f  (zonal mean)", "(I − P) f  (eddies)")
c = maximum(abs, fields[1])

fig = Figure(size = (1200, 460), fontsize = 18)
for (n, (data, title)) in enumerate(zip(fields, titles))
    ax = Axis3(fig[1, n]; aspect = :data, azimuth = -π/4, elevation = π/8, title, titlegap = 0,
               protrusions = (0, 0, 0, 30), viewmode = :fitzoom)
    surface!(ax, 0.995xs, 0.995ys, 0.995zs; color = fill(0.0, size(xs)), colormap = [:gray90, :gray90], shading = NoShading)
    surface!(ax, x, y, z; color = data, colormap = :balance, colorrange = (-c, c), shading = NoShading)
    hidedecorations!(ax); hidespines!(ax)
end
Label(fig[1, 1:3, Bottom()], "f = cos 2φ + sin 6λ sin 2φ on a latitude–longitude grid, 80°S–80°N", padding = (0, 0, 0, 10))
Label(fig[1, 2, Left()], "=", fontsize = 40, padding = (0, 10, 0, 0))
Label(fig[1, 3, Left()], "+", fontsize = 40, padding = (0, 10, 0, 0))
Colorbar(fig[1, 4]; colormap = :balance, colorrange = (-c, c))

save(joinpath(@__DIR__, "src", "assets", "projection.png"), fig; px_per_unit = 1.5)
