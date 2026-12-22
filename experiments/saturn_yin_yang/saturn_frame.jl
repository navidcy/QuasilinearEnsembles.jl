# # Saturn's frame and the grid's frame
#
# Saturn's rotation axis may be tilted away from the axis of the Yin-Yang grid (the axis of its
# Yin panel), so that a grid imprint can be told apart from the physics: if a pattern turns with
# the grid when the axis is tilted, it was the grid. Saturn's north pole sits at colatitude
# `tilt` and longitude `lon` (degrees) in the grid's frame. With `tilt = 0` Saturn's frame is
# the grid's frame and nothing is rotated.
#
# Included by saturn.jl, analyze.jl and animate.jl.

"""
    saturn_rotation(tilt, lon)

The rotation matrix, as a tuple of its rows, from Cartesian coordinates in the grid's frame to
Saturn's frame, whose north pole lies at colatitude `tilt` and longitude `lon` (degrees) in the
grid's frame. Its third row is Saturn's pole in the grid's frame. `nothing` for no tilt.
"""
function saturn_rotation(tilt, lon)
    tilt == 0 && return nothing
    st, ct, sl, cl = sind(tilt), cosd(tilt), sind(lon), cosd(lon)
    return (ct * cl, ct * sl, -st,
            -sl,     cl,       0.0,
            st * cl, st * sl,  ct)
end

"""
    saturn_coordinates(λ, φ, R)

Saturn's longitude and latitude (degrees) of the point at longitude `λ` and latitude `φ` in the
grid's frame, and the angle α (radians) from the grid's eastward direction to Saturn's
eastward direction there, counterclockwise. A wind U toward Saturn's east has grid components
(U cos α, U sin α).
"""
@inline saturn_coordinates(λ, φ, ::Nothing) = (λ, φ, zero(φ))

@inline function saturn_coordinates(λ, φ, R)
    sλ, cλ, sφ, cφ = sind(λ), cosd(λ), sind(φ), cosd(φ)
    x, y, z = cφ * cλ, cφ * sλ, sφ
    xs = R[1] * x + R[2] * y + R[3] * z
    ys = R[4] * x + R[5] * y + R[6] * z
    zs = R[7] * x + R[8] * y + R[9] * z
    λs = atand(ys, xs)
    φs = asind(clamp(zs, -one(zs), one(zs)))

    # Saturn's east is along p̂ × r̂, with p̂ Saturn's pole; it vanishes at Saturn's poles, where atan(0, 0) = 0
    px, py, pz = R[7], R[8], R[9]
    ex, ey, ez = py * z - pz * y, pz * x - px * z, px * y - py * x
    cα = - sλ * ex + cλ * ey
    sα = - sφ * cλ * ex - sφ * sλ * ey + cφ * ez
    return λs, φs, atan(sα, cα)
end

"""
    grid_coordinates(λs, φs, R)

The grid's longitude and latitude (degrees) of the point at Saturn longitude `λs` and latitude `φs`.
"""
grid_coordinates(λs, φs, ::Nothing) = (λs, φs)

function grid_coordinates(λs, φs, R)
    xs, ys, zs = cosd(φs) * cosd(λs), cosd(φs) * sind(λs), sind(φs)
    x = R[1] * xs + R[4] * ys + R[7] * zs # Rᵀ
    y = R[2] * xs + R[5] * ys + R[8] * zs
    z = R[3] * xs + R[6] * ys + R[9] * zs
    return atand(y, x), asind(clamp(z, -1, 1))
end

"""
    SaturnResampler(λ, φ, R)

Bilinear resampling of output on the regular latitude-longitude grid (cell centres `λ`, `φ`, in
the grid's frame) onto the same nodes in Saturn's frame. Call it on a scalar field, or on the
pair (u, v) of eastward and northward velocity to get Saturn's eastward and northward velocity.
With no tilt it returns its arguments.
"""
struct SaturnResampler{R}
    rotation :: R
    i₁ :: Matrix{Int}
    i₂ :: Matrix{Int}
    j₁ :: Matrix{Int}
    j₂ :: Matrix{Int}
    wλ :: Matrix{Float64}
    wφ :: Matrix{Float64}
    cosα :: Matrix{Float64}
    sinα :: Matrix{Float64}
end

function SaturnResampler(λ, φ, R)
    Nλ, Nφ = length(λ), length(φ)
    Δλ, Δφ = λ[2] - λ[1], φ[2] - φ[1]
    i₁, i₂, j₁, j₂ = (zeros(Int, Nλ, Nφ) for _ in 1:4)
    wλ, wφ, cosα, sinα = (zeros(Nλ, Nφ) for _ in 1:4)
    isnothing(R) && return SaturnResampler(R, i₁, i₂, j₁, j₂, wλ, wφ, cosα, sinα)
    for j in 1:Nφ, i in 1:Nλ
        λg, φg = grid_coordinates(λ[i], φ[j], R)
        α = saturn_coordinates(λg, φg, R)[3]
        x = mod(λg - λ[1], 360) / Δλ
        y = clamp((φg - φ[1]) / Δφ, 0, Nφ - 1)
        i₁[i, j] = floor(Int, x) + 1
        i₂[i, j] = mod(i₁[i, j], Nλ) + 1
        j₁[i, j] = min(floor(Int, y) + 1, Nφ - 1)
        j₂[i, j] = j₁[i, j] + 1
        wλ[i, j] = x - (i₁[i, j] - 1)
        wφ[i, j] = y - (j₁[i, j] - 1)
        cosα[i, j], sinα[i, j] = cos(α), sin(α)
    end
    return SaturnResampler(R, i₁, i₂, j₁, j₂, wλ, wφ, cosα, sinα)
end

function (s::SaturnResampler)(c::AbstractMatrix)
    isnothing(s.rotation) && return c
    return [(1 - s.wφ[n]) * ((1 - s.wλ[n]) * c[s.i₁[n], s.j₁[n]] + s.wλ[n] * c[s.i₂[n], s.j₁[n]]) +
                  s.wφ[n]  * ((1 - s.wλ[n]) * c[s.i₁[n], s.j₂[n]] + s.wλ[n] * c[s.i₂[n], s.j₂[n]])
            for n in CartesianIndices(s.wλ)]
end

function (s::SaturnResampler)(u::AbstractMatrix, v::AbstractMatrix)
    isnothing(s.rotation) && return u, v
    ũ, ṽ = s(u), s(v)
    return ũ .* s.cosα .+ ṽ .* s.sinα, .- ũ .* s.sinα .+ ṽ .* s.cosα
end

# The tilt of a run, saved in its output file by saturn.jl; runs from before the option have none.
saturn_tilt(file) = haskey(file, "saturn_tilt") ? (file["saturn_tilt"], file["saturn_tilt_longitude"]) : (0.0, 0.0)
