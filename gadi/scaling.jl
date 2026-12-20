# Cost of one EnsembleQLModel time step on a GPU, as the ensemble size N and the resolution grow.
#
#     julia --project=gadi gadi/scaling.jl [panel_Nφ ...]
#
# Saturn-like setup on a YinYangGrid: the coherent flow is projected with RotationalAverage(6),
# as for the hexagon, and the members are forced in a band centred at 76°N. The numbers are for
# timing only: the physical parameters of the hexagon runs are still to be chosen.
using CUDA, Oceananigans, QuasilinearEnsembles, Random, Printf

const arch = CUDA.functional() ? GPU() : CPU()
const saturn_radius = 5.8232e7               # mean radius (m)
const saturn_Ω = 2π / (10 * 3600 + 33 * 60 + 38)  # rotation period 10 h 33 min 38 s
const wave_speed = 200.0                     # √(g H) of the single layer (m/s), a placeholder

resolutions = isempty(ARGS) ? [64, 128, 256] : parse.(Int, ARGS)
ensemble_sizes = [1, 4, 16, 64]

band(λ, φ) = exp(-((φ - 76) / 6)^2)

function step_time(Nφ, N; steps = 20)
    grid = YinYangGrid(arch; size = (3Nφ, Nφ, 1), z = (-1, 0), radius = saturn_radius)
    forcing = RingForcing(grid; forcing_wavenumber = 40, width = 2, envelope = band,
                          energy_injection_rate = 1e-5, rng = Xoshiro(1))
    model = EnsembleQLModel(grid; ensemble_size = N, projection = RotationalAverage(6),
                            stochastic_forcing = forcing,
                            free_surface = ExplicitFreeSurface(gravitational_acceleration = wave_speed^2),
                            coriolis = HydrostaticSphericalCoriolis(rotation_rate = saturn_Ω),
                            buoyancy = nothing, tracers = ())
    Δx = saturn_radius * (π / 2) / Nφ
    Δt = 0.2 * Δx / wave_speed

    for _ in 1:3                              # compile and warm up
        time_step!(model, Δt)
    end
    CUDA.synchronize()
    elapsed = @elapsed begin
        for _ in 1:steps
            time_step!(model, Δt)
        end
        CUDA.synchronize()
    end
    return elapsed / steps, Δt
end

@printf("%8s %6s %14s %14s %10s\n", "panel Nφ", "N", "s per step", "s per member", "Δt (s)")
for Nφ in resolutions, N in ensemble_sizes
    try
        t, Δt = step_time(Nφ, N)
        @printf("%8d %6d %14.4e %14.4e %10.1f\n", Nφ, N, t, t / N, Δt)
    catch err
        @printf("%8d %6d  failed: %s\n", Nφ, N, sprint(showerror, err)[1:min(end, 200)])
        err isa CUDA.OutOfGPUMemoryError || rethrow()
    end
    flush(stdout)
    GC.gc(true); CUDA.reclaim()
end
