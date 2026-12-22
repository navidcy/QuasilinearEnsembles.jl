using Random
using Oceananigans.Architectures: architecture, on_architecture
using Oceananigans.Fields: Field
using Oceananigans.Grids: λnode, φnode
using Oceananigans.MultiRegion: MultiRegionGrids
using Oceananigans.Operators: δxᶜᶠᶜ, δyᶠᶜᶜ, Δxᶜᶠᶜ, Δyᶠᶜᶜ
using Oceananigans.AbstractOperations: KernelFunctionOperation, Average
using Oceananigans.BoundaryConditions: fill_halo_regions!

#####
##### Fully normalised associated Legendre functions
#####

"""
    normalized_legendre(ℓmax, μ)

Return the matrix `P` whose entry `P[ℓ+1, m+1]` is ``\\bar{P}_ℓ^m(μ)`` for
``0 ≤ m ≤ ℓ ≤ ℓ_{\\max}``, normalised so that ``Y_ℓ^m(λ, μ) = \\bar{P}_ℓ^m(μ) e^{imλ}`` is
orthonormal on the unit sphere. Uses the standard stable recurrences, without the
Condon–Shortley phase.
"""
function normalized_legendre(ℓmax, μ)
    P = zeros(ℓmax + 1, ℓmax + 1)
    s = sqrt(max(0, 1 - μ^2))
    P[1, 1] = sqrt(1 / 4π)
    for m in 1:ℓmax
        P[m+1, m+1] = sqrt((2m + 1) / 2m) * s * P[m, m]
    end
    for m in 0:ℓmax-1
        P[m+2, m+1] = sqrt(2m + 3) * μ * P[m+1, m+1]
    end
    for m in 0:ℓmax, ℓ in m+2:ℓmax
        a = sqrt((4ℓ^2 - 1) / (ℓ^2 - m^2))
        b = sqrt(((ℓ - 1)^2 - m^2) / (4(ℓ - 1)^2 - 1))
        P[ℓ+1, m+1] = a * (μ * P[ℓ, m+1] - b * P[ℓ-1, m+1])
    end
    return P
end

"""
    real_spherical_harmonic_basis(λ, φ, ℓs)

Values of the real spherical harmonics with degrees in `ℓs` (all orders ``m``) at points
with longitude `λ` and latitude `φ` (degrees). Returns a matrix of size
`(length(λ), number_of_modes)`. For ``m > 0`` the cosine and sine harmonics carry a factor
``\\sqrt{2}``, so the basis is orthonormal on the unit sphere.
"""
function real_spherical_harmonic_basis(λ, φ, ℓs)
    ℓmax = maximum(ℓs)
    modes = [(ℓ, m, c) for ℓ in ℓs for m in 0:ℓ for c in (m == 0 ? (:cos,) : (:cos, :sin))]
    B = zeros(length(λ), length(modes))
    for p in eachindex(λ)
        P = normalized_legendre(ℓmax, sind(φ[p]))
        for (n, (ℓ, m, c)) in enumerate(modes)
            trig = m == 0 ? 1.0 : (c === :cos ? √2 * cosd(m * λ[p]) : √2 * sind(m * λ[p]))
            B[p, n] = P[ℓ+1, m+1] * trig
        end
    end
    return B, modes
end

#####
##### Ring forcing
#####

"""
    RingForcing(grid; forcing_wavenumber, width = 1, energy_injection_rate,
                envelope = nothing, rng = Random.default_rng())

White-in-time, non-divergent stochastic forcing of the horizontal velocity. The forcing is
``\\boldsymbol{f} = \\hat{\\boldsymbol{z}} × ∇ψ_f``. The streamfunction ``ψ_f`` is a random
combination of the real spherical harmonics with degrees ``ℓ_f - δℓ ≤ ℓ ≤ ℓ_f + δℓ``, where
``ℓ_f`` is `forcing_wavenumber` and ``δℓ`` is `width`, with independent unit Gaussian
coefficients. That makes it statistically isotropic and homogeneous on the sphere, and
diagonal in ``(ℓ, m)``, as in the S3T formulation.

On grids that do not cover the sphere (for example a polar cap), pass an
`envelope(λ, φ)` that vanishes at the boundaries. It multiplies ``ψ_f``.

Each realisation is rescaled so that ``\\tfrac{1}{2}⟨|\\boldsymbol{f}|^2⟩`` equals
`energy_injection_rate` exactly, where ``⟨⋅⟩`` is the area average.
[`apply_stochastic_forcing!`](@ref) adds ``\\sqrt{Δt} \\, \\boldsymbol{f}`` to the
velocities after a time step (Euler–Maruyama), so the expected energy injected per unit time
is `energy_injection_rate`.

The basis is evaluated once at every streamfunction node and stored, so the memory cost is
(number of nodes) × (number of modes). This suits tests and moderate resolutions.
"""
struct RingForcing{G, B, P, U, V, R, FT}
    grid :: G
    bases :: B    # one basis matrix per region
    ψ :: P
    fu :: U
    fv :: V
    energy_injection_rate :: FT
    number_of_modes :: Int
    rng :: R
end

regions(grid) = grid isa MultiRegionGrids ? [getregion(grid, r) for r in 1:number_of_regions(grid)] : [grid]
regions(f::AbstractField) = f.grid isa MultiRegionGrids ? [getregion(f, r) for r in 1:number_of_regions(f.grid)] : [f]

@inline forcing_u(i, j, k, grid, ψ) = - δyᶠᶜᶜ(i, j, k, grid, ψ) / Δyᶠᶜᶜ(i, j, k, grid)
@inline forcing_v(i, j, k, grid, ψ) = + δxᶜᶠᶜ(i, j, k, grid, ψ) / Δxᶜᶠᶜ(i, j, k, grid)

# Longitude and latitude of every node of a (Face, Face, Center) field, halos included,
# laid out like `parent(ψ)`.
function streamfunction_nodes(ψ)
    grid = ψ.grid
    is, js = axes(ψ.data, 1), axes(ψ.data, 2)
    Λ = [λnode(i, j, 1, grid, Face(), Face(), Center()) for i in is, j in js]
    Φ = [φnode(i, j, 1, grid, Face(), Face(), Center()) for i in is, j in js]
    return copyto!(zeros(size(Λ)), Λ), copyto!(zeros(size(Φ)), Φ)
end

function RingForcing(grid; forcing_wavenumber, width = 1, energy_injection_rate,
                     envelope = nothing, rng = Random.default_rng())

    ℓs = max(1, forcing_wavenumber - width):(forcing_wavenumber + width)
    arch = architecture(grid)

    ψ  = Field{Face, Face, Center}(grid)

    bases = map(regions(ψ)) do ψr
        Λ, Φ = streamfunction_nodes(ψr)
        B, modes = real_spherical_harmonic_basis(vec(Λ), vec(Φ), ℓs)
        if !isnothing(envelope)
            B .*= envelope.(vec(Λ), vec(Φ))
        end
        on_architecture(arch, B)
    end

    number_of_modes = size(first(bases), 2)

    fu = Field(KernelFunctionOperation{Face, Center, Center}(forcing_u, grid, ψ))
    fv = Field(KernelFunctionOperation{Center, Face, Center}(forcing_v, grid, ψ))

    FT = eltype(grid)
    return RingForcing(grid, bases, ψ, fu, fv, convert(FT, energy_injection_rate), number_of_modes, rng)
end

Base.summary(f::RingForcing) = "RingForcing with $(f.number_of_modes) modes, ε = $(f.energy_injection_rate)"
Base.show(io::IO, f::RingForcing) = print(io, summary(f))

"""
    kinetic_energy(u, v)

Area-averaged kinetic energy per unit mass, ``\\tfrac{1}{2}(⟨u^2⟩ + ⟨v^2⟩)``, with ``⟨⋅⟩`` the
area average.
"""
function kinetic_energy(u, v)
    U² = Field(Average(u * u)); compute!(U²)
    V² = Field(Average(v * v)); compute!(V²)
    return (first_value(U²) + first_value(V²)) / 2
end

first_value(f) = f.grid isa MultiRegionGrids ? first(Array(interior(getregion(f, 1)))) : first(Array(interior(f)))

"""
    draw!(forcing::RingForcing)

Draw a new realisation of the forcing into `forcing.fu` and `forcing.fv`, normalised so
that ``\\tfrac{1}{2}⟨|\\boldsymbol{f}|^2⟩`` equals `energy_injection_rate`.
"""
function draw!(forcing::RingForcing)
    arch = architecture(forcing.grid)
    a = on_architecture(arch, randn(forcing.rng, forcing.number_of_modes))

    for (ψr, B) in zip(regions(forcing.ψ), forcing.bases)
        data = parent(ψr)
        Nx, Ny, Nz = size(data)
        column = reshape(B * a, Nx, Ny)
        for k in 1:Nz
            copyto!(view(data, :, :, k), column)
        end
    end

    # `fu` and `fv` are computed from `ψ`, so normalise by rescaling `ψ` itself.
    compute!(forcing.fu)
    compute!(forcing.fv)
    E = kinetic_energy(forcing.fu, forcing.fv)
    scale_data!(forcing.ψ, sqrt(forcing.energy_injection_rate / E))
    compute!(forcing.fu)
    compute!(forcing.fv)
    fill_halo_regions!((forcing.fu, forcing.fv))
    return forcing
end

scale_data!(f::AbstractField, α) = (parent(f) .*= α; f)
function scale_data!(f::MultiRegionField, α)
    for r in 1:number_of_regions(f.grid)
        parent(getregion(f, r)) .*= α
    end
    return f
end

axpy_data!(a::AbstractField, α, b::AbstractField) = (parent(a) .+= α .* parent(b); a)
function axpy_data!(a::MultiRegionField, α, b::MultiRegionField)
    for r in 1:number_of_regions(a.grid)
        parent(getregion(a, r)) .+= α .* parent(getregion(b, r))
    end
    return a
end

"""
    apply_stochastic_forcing!(model, forcing, Δt)

Draw a new forcing realisation and add ``\\sqrt{Δt} \\, \\boldsymbol{f}`` to the model's
horizontal velocities (an Euler–Maruyama increment). Call it once per time step, after
`time_step!`.
"""
function apply_stochastic_forcing!(model, forcing, Δt)
    draw!(forcing)
    axpy_data!(model.velocities.u, sqrt(Δt), forcing.fu)
    axpy_data!(model.velocities.v, sqrt(Δt), forcing.fv)
    fill_halo_regions!((model.velocities.u, model.velocities.v))
    return model
end
