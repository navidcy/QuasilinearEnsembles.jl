"""
    LinearStability

Normal modes of a balanced zonal flow in one-layer shallow water on the sphere. For each zonal
wavenumber the linearised equations become an eigenvalue problem in latitude only, so growth
rates cost seconds and carry no imprint of a two-dimensional grid.

```julia
using QuasilinearEnsembles.LinearStability

flow  = BalancedZonalFlow(φ -> 100exp(-(φ - 75)^2 / 2); depth = 100e3, radius = 58232e3,
                          rotation_rate = 1.64e-4, gravitational_acceleration = 10.44)
modes = normal_modes(flow, 6; latitude = (55, 90))
growth_rate(first(modes)) # s⁻¹
```
"""
module LinearStability

export BalancedZonalFlow, zonal_velocity, layer_depth, deformation_radius
export NormalMode, normal_modes, growth_rate, angular_velocity, energy_latitude

using DocStringExtensions
using DocStringExtensions: TypedMethodSignatures
using LinearAlgebra

#####
##### Basic state
#####

struct BalancedZonalFlow{F, T}
    velocity :: F
    latitude :: T            # degrees, a uniform table that `depth` is given on
    depth :: Vector{Float64}
    radius :: Float64
    rotation_rate :: Float64
    gravitational_acceleration :: Float64
end

"""
$(TypedMethodSignatures(defaults = true))

A zonal flow `velocity(φ)`, with ``φ`` in degrees, and the layer depth ``h(φ)`` in gradient-wind
balance with it,

```math
\\frac{g}{a} \\frac{\\mathrm{d}h}{\\mathrm{d}φ} = - u \\left ( 2Ω \\sin φ + \\frac{u \\tan φ}{a} \\right ) .
```

`depth` is the area-weighted mean of ``h`` over the band `latitude`, in degrees. The balance is
integrated on `points` equally spaced latitudes. All quantities are in SI units. Throws an
`ArgumentError` if the layer vanishes anywhere.
"""
function BalancedZonalFlow(velocity; depth, radius, rotation_rate, gravitational_acceleration,
                           latitude = (-90, 90), points = 18001)
    φ = range(Float64(latitude[1]), Float64(latitude[2]), length = points)
    φᶜ = (φ[1:end-1] .+ φ[2:end]) ./ 2
    slope(φ) = (u = velocity(φ);
                -radius / gravitational_acceleration * u * (2rotation_rate * sind(φ) + u * tand(φ) / radius))
    h = [0; cumsum(slope.(φᶜ) .* deg2rad(step(φ)))]
    hᶜ = (h[1:end-1] .+ h[2:end]) ./ 2
    h .+= depth - sum(hᶜ .* cosd.(φᶜ)) / sum(cosd.(φᶜ))
    minimum(h) > 0 || throw(ArgumentError("the layer vanishes: its minimum depth is $(minimum(h)) for a mean depth of $depth"))
    return BalancedZonalFlow(velocity, φ, h, Float64(radius), Float64(rotation_rate), Float64(gravitational_acceleration))
end

Base.summary(flow::BalancedZonalFlow) =
    "BalancedZonalFlow between $(first(flow.latitude))° and $(last(flow.latitude))°, depth $(extrema(flow.depth))"
Base.show(io::IO, flow::BalancedZonalFlow) = print(io, summary(flow))

"""
$(TYPEDSIGNATURES)

Zonal velocity of `flow` at latitude `φ` (degrees).
"""
zonal_velocity(flow::BalancedZonalFlow, φ) = flow.velocity(φ)

"""
$(TYPEDSIGNATURES)

Layer depth of `flow` at latitude `φ` (degrees), interpolated linearly.
"""
function layer_depth(flow::BalancedZonalFlow, φ)
    x = (φ - first(flow.latitude)) / step(flow.latitude) + 1
    i = clamp(floor(Int, x), 1, length(flow.depth) - 1)
    return (1 - (x - i)) * flow.depth[i] + (x - i) * flow.depth[i+1]
end

"""
$(TYPEDSIGNATURES)

Local deformation radius ``\\sqrt{g h} / |2Ω \\sin φ|`` of `flow` at latitude `φ` (degrees).
"""
deformation_radius(flow::BalancedZonalFlow, φ) =
    sqrt(flow.gravitational_acceleration * layer_depth(flow, φ)) / abs(2flow.rotation_rate * sind(φ))

#####
##### Eigenvalue problem
#####

function latitude_grid((south, north), Δφ)
    N = round(Int, (north - south) / Δφ)
    N > 1 || throw(ArgumentError("the band $((south, north)) needs at least two cells of $(Δφ)°"))
    faces = range(Float64(south), Float64(north), length = N + 1)
    return faces, (faces[1:end-1] .+ faces[2:end]) ./ 2
end

"""
$(TypedMethodSignatures(defaults = true))

The matrix whose eigenvalues are the frequencies ``σ`` of the normal modes of `flow` with zonal
wavenumber `m`. Rows and columns are ordered as ``\\hat{u}`` (cell centres), ``\\hat{v}``
(interior faces) and ``\\hat{η}`` (cell centres). The keyword arguments are those of
[`normal_modes`](@ref).
"""
function stability_matrix(flow::BalancedZonalFlow, m; latitude = (-90, 90), Δφ = 0.25,
                          relaxation_rate = 0, depth_relaxation_rate = relaxation_rate)
    first(flow.latitude) ≤ latitude[1] < latitude[2] ≤ last(flow.latitude) ||
        throw(ArgumentError("latitude = $latitude is not an increasing band within the flow's latitudes"))
    a, Ω, g = flow.radius, flow.rotation_rate, flow.gravitational_acceleration
    φᶠ, φᶜ = latitude_grid(latitude, Δφ)
    N = length(φᶜ)
    δ = deg2rad(step(φᶠ))
    cᶠ, cᶜ = cosd.(φᶠ), cosd.(φᶜ)
    u = zonal_velocity.(Ref(flow), φᶜ)
    h = layer_depth.(Ref(flow), φᶜ)

    A = zeros(3N - 1, 3N - 1)
    iu(j) = j
    iv(j) = N + j - 1 # interior faces, j = 2, …, N
    iη(j) = 2N - 1 + j

    for j in 1:N
        A[iu(j), iu(j)] = A[iη(j), iη(j)] = m * u[j] / (a * cᶜ[j])
        A[iu(j), iη(j)] = m * g / (a * cᶜ[j])
        A[iη(j), iu(j)] = m * h[j] / (a * cᶜ[j])
    end

    for j in 2:N
        # Absolute vorticity, advecting velocity and depth at the face between cells j-1 and j
        Q = 2Ω * sind(φᶠ[j]) - (u[j] * cᶜ[j] - u[j-1] * cᶜ[j-1]) / (a * cᶠ[j] * δ)
        uᶠ = (u[j-1] + u[j]) / 2
        hᶠ = (h[j-1] + h[j]) / 2
        A[iv(j), iv(j)] = m * uᶠ / (a * cᶠ[j])
        for (k, s) in ((j - 1, -1), (j, 1))
            F = 2Ω * sind(φᶜ[k]) + 2u[k] * tand(φᶜ[k]) / a
            A[iu(k), iv(j)] = -Q * cᶠ[j] / 2cᶜ[k]
            A[iv(j), iu(k)] = -F / 2
            A[iv(j), iη(k)] = -s * g / (a * δ)
            A[iη(k), iv(j)] = -s * hᶠ * cᶠ[j] / (a * cᶜ[k] * δ)
        end
    end

    iszero(relaxation_rate) && iszero(depth_relaxation_rate) && return A
    return A - im * Diagonal([fill(relaxation_rate, 2N - 1); fill(depth_relaxation_rate, N)])
end

"""
A normal mode ``(u, i v, η)(φ) \\, e^{i(mλ - σt)}``. `latitude` holds the cell centres (degrees), where
`u`, `η` and the zonal-mean energy density `energy` are given; `v` is at the cell faces.
See [`normal_modes`](@ref).
"""
struct NormalMode{T}
    wavenumber :: Int
    frequency :: ComplexF64
    latitude :: Vector{Float64}
    u :: Vector{T}
    v :: Vector{T}
    η :: Vector{T}
    energy :: Vector{Float64}
end

"""
$(TYPEDSIGNATURES)

Growth rate ``\\mathrm{Im} \\, σ`` of a mode (s⁻¹).
"""
growth_rate(mode::NormalMode) = imag(mode.frequency)

"""
$(TYPEDSIGNATURES)

Angular velocity ``\\mathrm{Re} \\, σ / m`` at which the pattern of a mode rotates eastward (rad s⁻¹).
"""
angular_velocity(mode::NormalMode) = real(mode.frequency) / mode.wavenumber

"""
$(TYPEDSIGNATURES)

Latitude (degrees) of the centroid of a mode's energy. It tells which jet the mode belongs to.
"""
function energy_latitude(mode::NormalMode)
    weight = mode.energy .* cosd.(mode.latitude)
    return sum(weight .* mode.latitude) / sum(weight)
end

Base.show(io::IO, mode::NormalMode) =
    print(io, "NormalMode m = $(mode.wavenumber), growth rate $(growth_rate(mode)) s⁻¹, centred at $(energy_latitude(mode))°")

"""
$(TypedMethodSignatures(defaults = true))

The `count` fastest-growing [`NormalMode`](@ref)s of `flow` with zonal wavenumber `m` (at least
1), fastest first.

- `latitude`: the band to solve in, in degrees. There is no flow through
  an end that is not a pole, so the ends must be far from the jet of interest. The cost grows as
  the cube of the number of cells.
- `Δφ`: the grid spacing in degrees. Modes with thin critical layers need a fine
  grid: halve it to check.
- `relaxation_rate`: rate (s⁻¹) at which ``u`` and ``v`` relax to the basic state.
- `depth_relaxation_rate`: rate (s⁻¹) at which the layer depth relaxes to the basic state. When it
  equals `relaxation_rate`, relaxation lowers every growth rate by exactly that rate. Use `0` to
  relax the velocities only.

Several jets can be unstable at the same `m`; use [`energy_latitude`](@ref) to choose among them.
Modes whose growth rate falls as `Δφ` shrinks belong to the discretised continuous spectrum
and are not instabilities of the flow.
"""
function normal_modes(flow::BalancedZonalFlow, m::Integer; latitude = (-90, 90), Δφ = 0.25, relaxation_rate = 0,
                      depth_relaxation_rate = relaxation_rate, count = 12)
    m ≥ 1 || throw(ArgumentError("the zonal wavenumber must be at least 1; got $m"))
    _, φᶜ = latitude_grid(latitude, Δφ)
    N = length(φᶜ)
    h = layer_depth.(Ref(flow), φᶜ)
    σ, X = eigen!(stability_matrix(flow, m; latitude, Δφ, relaxation_rate, depth_relaxation_rate))
    fastest = partialsortperm(imag.(σ), 1:min(count, length(σ)), rev = true)

    return map(fastest) do n
        u = X[1:N, n]
        v = [0; X[N+1:2N-1, n]; 0]
        η = X[2N:3N-1, n]
        v² = (abs2.(v[1:end-1]) .+ abs2.(v[2:end])) ./ 2
        energy = @. (h * (abs2(u) + v²) + flow.gravitational_acceleration * abs2(η)) / 4
        NormalMode(Int(m), ComplexF64(σ[n]), collect(φᶜ), u, v, η, energy)
    end
end

end # module
