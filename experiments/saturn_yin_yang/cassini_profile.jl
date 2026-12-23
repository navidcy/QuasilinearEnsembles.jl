# The observed Cassini ISS zonal wind profile, as used by saturn.jl (see the comments there),
# and the conversion from planetographic to planetocentric latitude. Included by saturn.jl and
# make_targets.jl.

planetocentric(φ_graphic) = atand((54364 / 60268)^2 * tand(φ_graphic))

const cassini = let rows = [parse.(Float64, split(line, ',')) for line in eachline(joinpath(@__DIR__, "data", "contzonal.csv"))]
    (φ = getindex.(rows, 1), u = getindex.(rows, 3))
end

function smoothed_cassini(φ; width = 0.5)
    w = @. exp(-((cassini.φ - φ) / width)^2 / 2)
    return sum(w .* cassini.u) / sum(w)
end

smoothstep(x) = (x = clamp(x, 0, 1); x^2 * (3 - 2x))

function cassini_wind(φ)
    φ_last = maximum(cassini.φ) # 82.9°N
    w = smoothstep((φ - (φ_last - 1.4)) / 1.4) # 0 south of 81.5°N, 1 at 82.9°N
    u = (1 - w) * smoothed_cassini(min(φ, φ_last)) + w * smoothed_cassini(-φ)
    return u * smoothstep(90 - abs(φ)) # zero at the poles
end
