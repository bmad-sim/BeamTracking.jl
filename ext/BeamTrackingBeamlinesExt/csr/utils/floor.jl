# Planar floor coordinates: survey, patches, centroid offset. Floor
# positions are NamedTuples (; r, theta, s): position r, orientation
# angle theta and the reference s they belong to. Floor
# conventions (Bmad): r = (X, Y, Z). In the horizontal plane, an
# orientation angle θ has direction of motion ẑ = (sin θ, 0, cos
# θ) and local x-axis x̂ = (cos θ, 0, -sin θ). A bend with g > 0
# curves towards -x̂ and θ decreases by g*L.

"""
    x_axis(theta)

Local horizontal x-axis `(cos θ, 0, -sin θ)` of a floor orientation
`theta` (Bmad convention).

# Arguments
- `theta`: orientation angle [rad], e.g. `f.theta` of a floor
  position or `e.theta_chord` of a `CSRElementInfo`.

# Returns
- `SVector` of 3 components `(X, Y, Z)`.
"""
x_axis(theta) = SVector(cos(theta), 0.0, -sin(theta))

"""
    z_axis(theta)

Direction of motion `(sin θ, 0, cos θ)` of a floor orientation
`theta` (Bmad convention).

# Arguments
- `theta`: orientation angle [rad], e.g. `f.theta` of a floor
  position or `e.theta_chord` of a `CSRElementInfo`.

# Returns
- `SVector` of 3 components `(X, Y, Z)`.
"""
z_axis(theta) = SVector(sin(theta), 0.0, cos(theta))

"""
    advance_floor(f, L, g) -> (; r, theta, s)

Reference floor position after an element of length `L` and reference
curvature `g`, entered at `f` (`s` advances by `L`).

# Arguments
- `f`: reference floor position `(; r, theta, s)` at the entrance
  (e.g. `e.ref_floor0`, or the previous exit in `planar_survey`).
- `L`: element length [m].
- `g`: reference curvature [1/m] (0 for straight elements); the
  orientation angle decreases by `g * L`.

# Returns
- floor position at the exit.
"""
function advance_floor(f::NamedTuple, L, g)
  angle = g * L
  if Beamlines.scalarize(angle) == 0
    # Angle 0 (g = 0 or L = 0): the general form divides by g. The
    # expansion about angle 0 gives the exact values there.
    dx = -L * angle / 2
    dz = L * (1 - angle^2 / 6)
  else
    dx = -2 * sin(angle / 2)^2 / g   # (cos(angle) - 1) / g
    dz = sin(angle) / g
  end
  return (; r = f.r + dx * x_axis(f.theta) + dz * z_axis(f.theta),
          theta = f.theta - angle, s = f.s + L)
end

"""
    advance_floor_patch(f, dr, ez, L) -> (; r, theta, s)

Reference floor position after a patch of length `L` entered at `f`
(`s` advances by `L`). `dr` is the exit origin and `ez` the exit z
axis, both in the entrance coordinates `(x, y, z)`. Projected on the
horizontal plane (the `y` parts are dropped, as for all CSR geometry).

# Arguments
- `f`: reference floor position `(; r, theta, s)` at the patch
  entrance (e.g. from `planar_survey` or `advance_floor`).
- `dr`: exit origin [m], indexable `(x, y, z)` (user input).
- `ez`: exit z axis, indexable `(x, y, z)` (user input); only its
  direction in the `x`-`z` plane is used.
- `L`: patch (element) length [m].

# Returns
- floor position at the patch exit, e.g. for the `ref_exit`
  argument of `CSRGeometry`.
"""
function advance_floor_patch(f::NamedTuple, dr, ez, L)
  r = f.r + dr[1] * x_axis(f.theta) + dr[3] * z_axis(f.theta)
  return (; r, theta = f.theta + atan(ez[1], ez[3]), s = f.s + L)
end

"""
    planar_survey(L, g;
                  start = (; r = SVector(0.0, 0.0, 0.0), theta = 0.0,
                           s = 0.0)) -> Vector

Reference floor positions at the exit of each element, for elements of
length `L[i]` and reference curvature `g[i]` (zero for straight
elements). Horizontal plane only.

`L`, `g` and `start` may hold ForwardDiff `Dual` or GTPSA TPS
numbers: they are scalarized (`Beamlines.scalarize`), and the floor
positions hold real numbers.

# Arguments
- `L`: element lengths [m], a vector (user input).
- `g`: reference curvatures [1/m], a vector of the same length as
  `L` (error otherwise).
- `start`: reference floor position `(; r, theta, s)` at the start
  of the lattice (`r` an `SVector{3}`).

# Returns
- vector of floor positions `(; r, theta, s)` of length `length(L)`,
  number type promoted from `L`, `g` and `start`; usable as
  `ref_exit` in `CSRGeometry` (whose `(L, g, centroid)` method calls
  this).
"""
function planar_survey(L::AbstractVector, g::AbstractVector;
                       start::NamedTuple = (; r = SVector(0.0, 0.0, 0.0),
                                            theta = 0.0, s = 0.0))
  L = scalar_array(L)
  g = scalar_array(g)
  start = map(Beamlines.scalarize, start)
  length(L) == length(g) ||
      error("planar_survey: L and g must have the same length")
  T = float(promote_type(eltype(L), eltype(g), eltype(start.r),
                         typeof(start.theta), typeof(start.s)))
  floors = Vector{NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}}(
    undef, length(L))
  f = start
  for i in eachindex(L)
    f = advance_floor(f, L[i], g[i])
    floors[i] = f
  end
  return floors
end

"""
    centroid_floor(ref, x, px, pz) -> (; r, theta, s)

Floor position of a centroid with horizontal offset `x` and momentum
`px`, `pz` relative to the reference floor position `ref` (the
vertical coordinate is dropped, as in Bmad).

# Arguments
- `ref`: reference floor position `(; r, theta, s)`.
- `x`: horizontal offset [m] along `x_axis(ref.theta)`.
- `px`, `pz`: Bmad phase-space momenta; the orientation angle is
  `ref.theta + asin(px / (1 + pz))` (plus `1e-14` in the
  denominator, as Bmad). `CSRGeometry` passes columns 1, 2 and 6 of
  its `centroid` matrix as `x`, `px`, `pz`.

# Returns
- floor position with `Y = 0` and the `s` of `ref`.
"""
function centroid_floor(ref::NamedTuple, x, px, pz)
  r = ref.r + x * x_axis(ref.theta)
  # The 1e-14 follows Bmad (avoids 0/0 at the beginning of an e_gun).
  return (; r = SVector(r[1], 0.0, r[3]),
          theta = ref.theta + asin(px / (1 + 1e-14 + pz)), s = ref.s)
end
