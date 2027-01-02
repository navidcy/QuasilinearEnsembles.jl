# # Which forcing and damping give jets as strong and as close together as Saturn's?
#
# A fast two-layer quasi-geostrophic model on a doubly periodic β-plane at 45°, 80,000 km (79° of latitude) wide, for
# choosing the settings of `saturn_emergent_jets.jl`. It has no equator and no spherical geometry. A run of 2,000 days
# with 128² points takes about three minutes on one core.
#
#     ∂t qᵢ + J(ψᵢ, qᵢ) + βᵢ ∂x ψᵢ = stirring (upper layer) - damping
#     q₁ = ∇²ψ₁ + F₁ (ψ₂ - ψ₁),  q₂ = ∇²ψ₂ + F₂ (ψ₁ - ψ₂),  F₁ = 1/L_d²,  F₂ = RATIO / L_d²
#
# The stirring is an isotropic ring of wavenumbers, white in time. It pushes the relative vorticity of the upper layer, and the
# flow then adjusts to balance, so somewhat less than EPS stays in the eddies.
#
# ```
# NAME=slope EPS=1e-4 UNI=1000 LD=1000 BETAH=1.44e-11 julia --project=experiments/saturn_emergent_jets experiments/saturn_emergent_jets/two_layer_beta_plane.jl
# ```
#
# | variable | default | meaning |
# |---|---|---|
# | `NAME`  |        | name of the run and of its output file |
# | `N`     | `128`  | grid points in each direction |
# | `LD`    | `1360` | deformation radius of the upper layer (km); 1,000 km at 74° is 1,360 km at 45° |
# | `RATIO` | `1`    | thickness of the upper layer over that of the lower |
# | `EPS`   | `1e-4` | energy injected per unit mass of the upper layer (W kg⁻¹) |
# | `WL`    | `6100` | wavelength of the stirring (km) |
# | `UNI`   | `Inf`  | damping time of the potential vorticity of both layers (days) |
# | `EDDY`  | `Inf`  | further damping of everything but the zonal mean (days) |
# | `DEEP`  | `Inf`  | drag on the lower layer's winds (days) |
# | `THERM` | `Inf`  | relaxation of the interface (days) |
# | `BETAH` | `0`    | extra β of the lower layer, from a deep layer that thins poleward (m⁻¹ s⁻¹) |
# | `DAYS`  | `2000` | length of the run |
# | `SEED`  | `1`    | seed of the stirring |

using FFTW, JLD2, LinearAlgebra, Printf, Random, Statistics

FFTW.set_num_threads(1)

option(name, default) = parse(Float64, get(ENV, name, string(default)))

const day = 86400.0
const a, Ω = 58232e3, 2π / 38362.4
const β = 2Ω * cosd(45) / a
const βʰ = option("BETAH", 0)
const L = 8.0e7
const N = Int(option("N", 128))
const name = get(ENV, "NAME", "two_layer_beta_plane")
const ε = option("EPS", 1e-4)
const stirring_wavenumber = 2π / (option("WL", 6100) * 1e3)
const F₁ = 1 / (option("LD", 1360) * 1e3)^2
const F₂ = F₁ * option("RATIO", 1)
rate(name) = 1 / (option(name, Inf) * day)
const μ, μᵉ, r, μᵀ = rate("UNI"), rate("EDDY"), rate("DEEP"), rate("THERM")
const stop_time = option("DAYS", 2000) * day

const k = rfftfreq(N, N / L) .* 2π
const l = fftfreq(N, N / L)' .* 2π
const K² = @. k^2 + l^2
const k_max = maximum(k)
const smoothing = @. exp(-36 * (max(sqrt(K²) / k_max - 0.65, 0) / 0.35)^4) # removes the smallest scales, once per step
const determinant = @. (K² + F₁) * (K² + F₂) - F₁ * F₂
determinant[1, 1] = 1

spectral() = zeros(ComplexF64, size(K²))
const forward, backward = plan_rfft(zeros(N, N)), plan_irfft(spectral(), N)
const ψ₁, ψ₂, scratch = spectral(), spectral(), spectral()
const u, v, q = zeros(N, N), zeros(N, N), zeros(N, N)

function invert!(q₁, q₂)
    @. ψ₁ = -((K² + F₂) * q₁ + F₁ * q₂) / determinant
    @. ψ₂ = -(F₂ * q₁ + (K² + F₁) * q₂) / determinant
    ψ₁[1, 1] = ψ₂[1, 1] = 0
    return nothing
end

function advection!(dq, ψ, q̂, β)
    @. scratch = -im * l * ψ
    mul!(u, backward, scratch)
    @. scratch = im * k * ψ
    mul!(v, backward, scratch)
    copyto!(scratch, q̂)
    mul!(q, backward, scratch)
    @. u *= q
    @. v *= q
    mul!(scratch, forward, u)
    @. dq = -im * k * scratch
    mul!(scratch, forward, v)
    @. dq -= im * l * scratch + β * im * k * ψ
    return nothing
end

function tendencies!(dq₁, dq₂, q₁, q₂)
    invert!(q₁, q₂)
    advection!(dq₁, ψ₁, q₁, β)
    advection!(dq₂, ψ₂, q₂, β + βʰ)
    @. dq₁ -= (μ + μᵉ * (k > 0)) * q₁ + μᵀ * F₁ * (ψ₂ - ψ₁)
    @. dq₂ -= (μ + μᵉ * (k > 0)) * q₂ - r * K² * ψ₂ + μᵀ * F₂ * (ψ₁ - ψ₂)
    return nothing
end

# The amplitude of the stirring is set from the mean energy of 200 random kicks.

const rng = Xoshiro(Int(option("SEED", 1)))
const ring = @. abs(sqrt(K²) - stirring_wavenumber) ≤ 0.75 * 2π / L
const noise = zeros(N, N)

function kick_energy()
    ψ = -(forward * randn(rng, N, N)) .* ring ./ ifelse.(K² .== 0, 1, K²)
    return (mean(abs2, irfft(im .* k .* ψ, N)) + mean(abs2, irfft(im .* l .* ψ, N))) / 2
end

const amplitude = sqrt(ε / mean(kick_energy() for _ in 1:200))

function kick!(q₁, Δt)
    randn!(rng, noise)
    mul!(scratch, forward, noise)
    @. q₁ += scratch * ring * amplitude * sqrt(Δt)
    return nothing
end

winds(ψ) = (irfft(-im .* l .* ψ, N), irfft(im .* k .* ψ, N))

function simulate()
    q₁, q₂, s₁, s₂ = (spectral() for _ in 1:4)
    G = [(spectral(), spectral()) for _ in 1:4]
    time, next, u_max = 0.0, 0.0, 20.0
    records = []

    while time < stop_time
        Δt = min(0.6 * L / N / (u_max + 40), 3000.0)
        tendencies!(G[1]..., q₁, q₂)
        for (j, c) in ((2, 0.5), (3, 0.5), (4, 1.0))
            @. s₁ = q₁ + c * Δt * G[j-1][1]
            @. s₂ = q₂ + c * Δt * G[j-1][2]
            tendencies!(G[j]..., s₁, s₂)
        end
        @. q₁ = (q₁ + Δt / 6 * (G[1][1] + 2 * G[2][1] + 2 * G[3][1] + G[4][1])) * smoothing
        @. q₂ = (q₂ + Δt / 6 * (G[1][2] + 2 * G[2][2] + 2 * G[3][2] + G[4][2])) * smoothing
        kick!(q₁, Δt)
        time += Δt

        if time ≥ next
            invert!(q₁, q₂)
            (u₁, v₁), (u₂, v₂) = winds(ψ₁), winds(ψ₂)
            u_max = sqrt(maximum(@. u₁^2 + v₁^2))
            isfinite(u_max) || error("$name blew up at day $(time / day)")
            U₁, U₂ = vec(mean(u₁, dims = 1)), vec(mean(u₂, dims = 1))
            push!(records, (; t = time / day, U₁, U₂, e₁ = mean(abs2, u₁ .- U₁') + mean(abs2, v₁), e₂ = mean(abs2, u₂ .- U₂') + mean(abs2, v₂)))
            next += 10day
        end
    end
    return records
end

# An eastward jet is a maximum of the smoothed wind that stands out from its surroundings by 0.3 standard deviations.

function eastward_jets(U)
    smooth = irfft(rfft(U) .* exp.(-(rfftfreq(N, N / L) .* 2π .* 5e5) .^ 2), N)
    at(i) = smooth[mod1(i, N)]
    function drop(i, step)
        lowest, n = at(i), 0
        while n < N && at(i + n * step) ≤ at(i)
            lowest = min(lowest, at(i + n * step))
            n += 1
        end
        return at(i) - lowest
    end
    return [i for i in 1:N if at(i) ≥ at(i - 1) && at(i) > at(i + 1) && min(drop(i, 1), drop(i, -1)) > 0.3 * std(smooth)]
end

function report(records)
    t = [record.t for record in records]
    column(name) = reduce(hcat, getproperty(record, name) for record in records)
    U₁, U₂, e₁, e₂ = column(:U₁), column(:U₂), column(:e₁), column(:e₂)
    jldsave("$name.jld2"; t, U₁, U₂, e₁, e₂)

    last_quarter, before = t .> 0.75t[end], 0.5t[end] .< t .≤ 0.75t[end]
    rms(U, window) = sqrt(mean(abs2, U[:, window]))
    U = vec(mean(U₁[:, last_quarter], dims = 2))
    jets = eastward_jets(U)
    gradient = β .- (circshift(U, -1) .- 2 .* U .+ circshift(U, 1)) ./ (L / N)^2
    @printf("%-12s jets %2d spacing %.1f deg | eastward %.0f m/s westward %.0f | jet rms %.1f lower %.1f | eddies %.1f lower %.1f | prev quarter jet rms %.1f | min(beta-Uyy)/beta %.2f, frac<0 %.2f\n",
            name, length(jets), rad2deg(L / max(length(jets), 1) / a), isempty(jets) ? 0 : mean(U[jets]), minimum(U), rms(U₁, last_quarter), rms(U₂, last_quarter),
            sqrt(mean(e₁[last_quarter])), sqrt(mean(e₂[last_quarter])), rms(U₁, before), minimum(gradient) / β, mean(gradient .< 0))
    return nothing
end

report(simulate())
