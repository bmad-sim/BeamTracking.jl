# Centroid geometry for a beamline and the per-kick constants (Bmad
# csr_ele_info_struct, csr_struct).

"""
    CSRGeometry(L, g, centroid;
                ref_start = (; r = SVector(0.0, 0.0, 0.0), theta = 0.0,
                             s = 0.0),
                bmad_compat = false)

Build the centroid geometry for elements of length `L[i]` and
reference curvature `g[i]`.

`centroid` is an `(n+1) × 6` matrix of centroid phase-space
coordinates `[x px y py z pz]`: row 1 at the start of the lattice, row
`i+1` at the exit of element `i` (Bmad's `centroid(0:n)`).

`L`, `g`, `centroid` and `ref_start` may hold ForwardDiff `Dual` or
GTPSA TPS numbers: they are scalarized (`Beamlines.scalarize`), and
the geometry holds real numbers.

# Arguments
- `L`: element (reference) lengths [m], one per element (user
  input).
- `g`: reference curvatures [1/m] (0 for straight elements), same
  length as `L`.
- `centroid`: `(n+1) × 6` centroid matrix (above); only the `x`,
  `px` and `pz` columns are used.
- `ref_start`: reference floor position `(; r, theta, s)` at the
  start of the lattice (`r` an `SVector{3}`); the reference exits are
  `planar_survey(L, g; start = ref_start)`.
- `bmad_compat`: stored as `geom.bmad_compat`, which selects the
  Bmad forms of the geometry-dependent steps (e.g. `dL_s` by
  `path_excess`, `s_ref_to_s_chord`; see `CSRSettings`). Must equal
  `params.bmad_compat` in `csr_binned_kick`.

# Returns
- `CSRGeometry{T}`, `T` promoted from all arguments (as a float).
"""
function CSRGeometry(L::AbstractVector, g::AbstractVector,
                     centroid::AbstractMatrix;
                     ref_start::NamedTuple = (; r = SVector(0.0, 0.0, 0.0), theta = 0.0, s = 0.0),
                     bmad_compat::Bool = false)
  L = scalar_array(L)
  g = scalar_array(g)
  ref_start = map(Beamlines.scalarize, ref_start)
  return CSRGeometry(L, g, planar_survey(L, g; start = ref_start),
                     centroid; ref_start, bmad_compat)
end

"""
    CSRGeometry(L, g, ref_exit, centroid;
                ref_start = (; r = SVector(0.0, 0.0, 0.0), theta = 0.0,
                             s = 0.0),
                bmad_compat = false)

As above, with the reference floor positions `ref_exit[i]` at the exit
of each element given (e.g. for lattices with patches; see
`advance_floor`, `advance_floor_patch`). Errors if `L`, `g` and
`ref_exit` differ in length, `centroid` is not `(n+1) × 6`, or the
centroid direction in an element is inconsistent (along the chord
at one end, against it at the other).

# Arguments
- `L`, `g`, `centroid`, `ref_start`, `bmad_compat`: as above.
- `ref_exit`: vector of reference floor positions `(; r, theta, s)`
  at the exit of each element, from `planar_survey`, `advance_floor`
  or `advance_floor_patch` (scalarized as `L`).

# Returns
- `CSRGeometry{T}`, `T` promoted from all arguments (as a float).
"""
function CSRGeometry(L::AbstractVector, g::AbstractVector,
                     ref_exit::AbstractVector{<:NamedTuple},
                     centroid::AbstractMatrix;
                     ref_start::NamedTuple = (; r = SVector(0.0, 0.0, 0.0), theta = 0.0, s = 0.0),
                     bmad_compat::Bool = false)
  L = scalar_array(L)
  g = scalar_array(g)
  ref_exit = map(f -> map(Beamlines.scalarize, f), ref_exit)
  centroid = scalar_array(centroid)
  ref_start = map(Beamlines.scalarize, ref_start)
  n = length(L)
  length(g) == n && length(ref_exit) == n ||
      error(
          "CSRGeometry: L, g and ref_exit must have the same length")
  size(centroid) == (n + 1, 6) || error("CSRGeometry: centroid must be an (n+1) × 6 matrix with n = length(L)")
  T = float(promote_type(eltype(L), eltype(g),
                         mapreduce(f -> promote_type(eltype(f.r),
                                                     typeof(f.theta),
                                                     typeof(f.s)),
                                   promote_type, ref_exit; init = Float64),
                         eltype(centroid), eltype(ref_start.r),
                         typeof(ref_start.theta), typeof(ref_start.s)))

  # let: the closure captures the scalarized centroid (no Core.Box)
  cfloor = let centroid = centroid
    (ref, row) -> centroid_floor(ref, centroid[row, 1],
                                 centroid[row, 2], centroid[row, 6])
  end
  start = cfloor(ref_start, 1)

  ele = Vector{CSRElementInfo{T}}(undef, n)
  for i in 1:n
    ref_floor0 = i == 1 ? ref_start : ref_exit[i-1]
    ref_floor1 = ref_exit[i]
    floor0 = i == 1 ? start : ele[i-1].floor1
    floor1 = cfloor(ref_floor1, i + 1)

    dr = floor1.r - floor0.r
    theta_chord = atan(dr[1], dr[3])
    L_chord = sqrt(dr[1]^2 + dr[3]^2)
    spline = zero(SVector{4,T})
    dL_s = zero(T)

    # Bmad's threshold for a zero-length chord
    if abs(L_chord) >= 1e-8
      # An element with a negative step (e.g. off-center beam in a
      # patch with only an x-pitch) can have floor%theta and
      # theta_chord 180° apart. Restrict theta0 and theta1 to [-π/2,
      # π/2).
      theta0 = modulo2(floor0.theta - theta_chord, pi / 2)
      theta1 = modulo2(floor1.theta - theta_chord, pi / 2)
      parallel0 = abs(modulo2(floor0.theta - theta_chord, pi)) <
          pi / 2
      parallel1 = abs(modulo2(floor1.theta - theta_chord, pi)) <
          pi / 2
      parallel0 == parallel1 || error(
        "CSRGeometry: inconsistent centroid direction in element $i")
      parallel0 || (L_chord = -L_chord)
      spline = chord_spline(L_chord, theta0, theta1)
      dL_s = path_excess(0.0, L_chord, spline; bmad_compat)
    end

    ele[i] = CSRElementInfo{T}(L[i], g[i], ref_floor0, ref_floor1,
                               floor0, floor1, theta_chord, L_chord,
                               spline, dL_s)
  end
  return CSRGeometry(start, ele, bmad_compat)
end

"""
    CSRGeometry(start, ele, bmad_compat)

`CSRGeometry` from its centroid start, element information and mode,
with the segment sums `csr_segments(ele)`.

# Arguments
- `start`: centroid floor position `(; r, theta, s)` at the start of
  the lattice.
- `ele`: `Vector{CSRElementInfo{T}}`, one entry per element.
- `bmad_compat`: as in the `CSRGeometry(L, g, ...)` constructors.

# Returns
- `CSRGeometry{T,S}`.
"""
function CSRGeometry(start::NamedTuple, ele::Vector{CSRElementInfo{T}},
                     bmad_compat::Bool) where {T}
  seg = csr_segments(ele)
  return CSRGeometry{T,eltype(seg.theta_ref)}(start, ele, bmad_compat,
                                              seg)
end

"""
    CSR_SEGMENT_PHI

Largest chord angle [rad] from a segment's reference angle within a
`CSRSegments` segment (0.05). It sets only the rounding error of
`middle_excess`'s sums (~eps (α² + φ²) L, α and φ the angles of the
source-kick line and of the chords from the reference) and the number
of segments: ESR, 4891 elements, 117 segments.
"""
const CSR_SEGMENT_PHI = 0.05

"""
    csr_segments(ele; phi = CSR_SEGMENT_PHI) -> CSRSegments

Segment sums of the elements `ele` (see `CSRSegments`). The slope
integral `dL` is `path_excess(0.0, L_chord, spline)`, as in
`chord_excess` (equal to `dL_s` for a `Float64` geometry).

# Arguments
- `ele`: `Vector{CSRElementInfo{T}}` (`geom.ele`).
- `phi`: largest chord angle [rad] from a segment's reference angle.

# Returns
- `CSRSegments{S}`, `S = float(promote_type(Float64, T))`.
"""
function csr_segments(ele::Vector{CSRElementInfo{T}};
                      phi = CSR_SEGMENT_PHI) where {T}
  S = float(promote_type(Float64, T))
  n = length(ele)
  seg = Vector{Int}(undef, n)
  start = Int[]
  theta_ref = S[]
  phi_max = S[]
  sums = Vector{NTuple{6,S}}(undef, n)
  n_back = zeros(Int, n + 1)
  acc = ntuple(_ -> zero(S), 6)
  for i in 1:n
    e = ele[i]
    L = e.L_chord
    # A zero-length chord (a marker) adds nothing; its angle
    # (atan(0, 0)) is arbitrary, so it does not start a segment.
    if isempty(start) || (!iszero(L) &&
        abs(modulo2(e.theta_chord - theta_ref[end], pi / 2)) > phi)
      push!(start, i)
      push!(theta_ref, iszero(L) ? zero(S) : e.theta_chord)
      push!(phi_max, zero(S))
      acc = ntuple(_ -> zero(S), 6)
    end
    seg[i] = length(start)
    if !iszero(L)
      p = modulo2(e.theta_chord - theta_ref[end], pi / 2)
      phi_max[end] = max(phi_max[end], abs(p))
      sh, ch = sincos(p / 2)
      C = 2sh^2
      sp = 2sh * ch
      dx = spline_val(e.spline, L) - spline_val(e.spline, 0.0)
      acc = acc .+ (path_excess(0.0, L, e.spline), L, L * C, L * sp,
                    dx * (1 - C), dx * sp)
    end
    sums[i] = acc
    n_back[i+1] = n_back[i] + (L < 0)
  end
  return CSRSegments{S}(seg, start, theta_ref, phi_max, sums, n_back)
end

"""
    csr_kick_point(geom, ix_ele_kick, s_kick, gamma; y_source = 0.0,
                   kick_factor = 1.0)

Kick-point information that is the same for all source lags (part of
Bmad's `csr_struct`): the kick point at reference position `s_kick`
from the entrance of element `ix_ele_kick` (chord coordinate from
`s_ref_to_s_chord`, floor position on the centroid spline), for a
reference particle with Lorentz factor `gamma`. `y_source` is the
height of the source particle (image charges; 0 in free space),
`kick_factor` multiplies every kick computed with this point (half
steps, image sign and weight). Errors unless `gamma > 1` (NaN fails).

# Arguments
- `geom`: centroid geometry, from `CSRGeometry`.
- `ix_ele_kick`: index into `geom.ele` of the kick's element.
- `s_kick`: reference position [m] of the kick point from the
  entrance of element `ix_ele_kick`.
- `gamma`: Lorentz factor of the reference particle (`> 1`).
- `y_source`: source height [m]; `csr_binned_kick` passes
  `ns * params.beam_chamber_height` for image layer `ns`.
- `kick_factor`: kick multiplier (above).

`geom`, `s_kick`, `gamma`, `y_source` and `kick_factor` may hold
ForwardDiff `Dual` or GTPSA TPS numbers: they are scalarized
(`Beamlines.scalarize`), and the kick point holds real numbers.

# Returns
- named tuple `(; ix_ele_kick, s_kick, s_chord_kick, floor_k, gamma,
  gamma2, beta, y_source, kick_factor)`: the element index (`Int`),
  `s_kick`, the kick point along the centroid chord [m], its floor
  position `(; r, theta, s)` (`s` from the lattice start), `γ`, `γ²`,
  `β = √(1 - 1/γ²)`, `y_source` and `kick_factor`; the numbers in
  the float type `T` promoted from the arguments.
"""
function csr_kick_point(geom::CSRGeometry, ix_ele_kick, s_kick, gamma;
                        y_source = 0.0, kick_factor = 1.0)
  geom = Beamlines.scalarize(geom)
  s_kick = Beamlines.scalarize(s_kick)
  gamma = Beamlines.scalarize(gamma)
  y_source = Beamlines.scalarize(y_source)
  kick_factor = Beamlines.scalarize(kick_factor)
  gamma > 1 || error("csr_kick_point: gamma must be > 1 (got $gamma)")
  e = geom.ele[ix_ele_kick]
  s_chord_kick = s_ref_to_s_chord(s_kick, e; geom.bmad_compat)
  r = chord_point(e, s_chord_kick, 0.0)
  theta = e.theta_chord + spline_d1(e.spline, s_chord_kick)
  s_floor = e.ref_floor0.s + s_kick
  beta = sqrt(1 - 1 / gamma^2)
  T = float(promote_type(typeof(s_kick), typeof(s_chord_kick),
                         eltype(r), typeof(theta), typeof(s_floor),
                         typeof(gamma), typeof(gamma^2), typeof(beta),
                         typeof(y_source), typeof(kick_factor)))
  return (; ix_ele_kick = Int(ix_ele_kick), s_kick = T(s_kick),
          s_chord_kick = T(s_chord_kick),
          floor_k = (; r = SVector{3,T}(r), theta = T(theta),
                     s = T(s_floor)),
          gamma = T(gamma), gamma2 = T(gamma^2), beta = T(beta),
          y_source = T(y_source), kick_factor = T(kick_factor))
end

"""
    csr_kick1(T; ix_ele_source = 0, dz_particles = 0)
    csr_kick1(geom, kp; ix_ele_source = kp.ix_ele_kick,
              dz_particles = 0)

Zeroed kick quantities for one source-to-kick separation (Bmad
`csr_kick1_struct`), in number type `T` (`csr_kick1(geom, kp)`:
promoted from the geometry and the kick point), with the source
search's start element `ix_ele_source` and the lag `dz_particles`. A
named tuple of bits types for bits `T`; the source-point functions
return updated copies `convert(typeof(k), merge(k, (; ...)))`, which
keep the field types.

# Fields
- `I_csr`: kick integral (Bmad `I_csr`).
- `I_int_csr`: kick integral integrated over the bin.
- `L_vec`: source-to-kick vector [m] in floor coordinates.
- `L`: distance [m] between the source and kick points.
- `dL`: `Ls - L` [m], `Ls` the centroid path length from source
  to kick (negative for a source ahead of the kick point).
- `dz_particles`: lag [m], kicked minus source particle position
  at constant time.
- `s_chord_source`: source point along the source element chord
  [m].
- `theta_L`: angle [rad] of `L_vec`.
- `theta_sl`: angle [rad] between the source velocity and `L_vec`.
- `theta_lk`: angle [rad] between `L_vec` and the kicked particle
  velocity.
- `ix_ele_source`: source element (0 = upstream of the lattice,
  `length(geom.ele) + 1` = downstream, `source_s`).
- `floor_s`: floor position `(; r, theta, s)` of the source point
  (`s` its reference s, `source_s`).
"""
function csr_kick1(::Type{T}; ix_ele_source::Integer = 0,
                   dz_particles = zero(T)) where {T}
  z = zero(T)
  return (; I_csr = z, I_int_csr = z, L_vec = SVector(z, z, z), L = z,
          dL = z, dz_particles = T(dz_particles), s_chord_source = z,
          theta_L = z, theta_sl = z, theta_lk = z,
          ix_ele_source = Int(ix_ele_source),
          floor_s = (; r = SVector(z, z, z), theta = z, s = z))
end

csr_kick1(geom::CSRGeometry{T}, kp; ix_ele_source::Integer = kp.ix_ele_kick,
          dz_particles = 0) where {T} =
  csr_kick1(promote_type(T, typeof(kp.gamma)); ix_ele_source,
            dz_particles)

"""
    Beamlines.scalarize(e::CSRElementInfo),
    Beamlines.scalarize(geom::CSRGeometry)

Copy with every number scalarized (`Beamlines.scalarize`: the value
of a ForwardDiff `Dual`, the scalar part of a GTPSA TPS); `geom`
itself (no copy) for an `AbstractFloat` number type. Used for
entry-point scalarization: `csr_kick_point` and `csr_binned_kick`
apply it to `geom`. The `CSRElementInfo` method
serves the `CSRGeometry` one. Floor positions (NamedTuples) are
scalarized field by field (`map(Beamlines.scalarize, f)`).

# Arguments
- `e`: a `CSRElementInfo` (e.g. `geom.ele[i]`).
- `geom`: a `CSRGeometry`, from `CSRGeometry`.

# Returns
- an object of the same struct type with real numbers.
"""
Beamlines.scalarize(e::CSRElementInfo) =
  CSRElementInfo(Beamlines.scalarize(e.L),
                 Beamlines.scalarize(e.g),
                 map(Beamlines.scalarize, e.ref_floor0),
                 map(Beamlines.scalarize, e.ref_floor1),
                 map(Beamlines.scalarize, e.floor0),
                 map(Beamlines.scalarize, e.floor1),
                 Beamlines.scalarize(e.theta_chord),
                 Beamlines.scalarize(e.L_chord),
                 Beamlines.scalarize.(e.spline),
                 Beamlines.scalarize(e.dL_s))
Beamlines.scalarize(geom::CSRGeometry{<:AbstractFloat}) = geom
Beamlines.scalarize(geom::CSRGeometry) =
  CSRGeometry(map(Beamlines.scalarize, geom.start),
              map(Beamlines.scalarize, geom.ele),
              geom.bmad_compat)

"""
    scalar_array(x)

Entry-point scalarization of an array of numbers: `x` itself (no
copy) for elements of an `AbstractFloat` type, else
`Beamlines.scalarize(x)` (a new array of the scalarized elements).

# Arguments
- `x`: array of numbers (e.g. `z`, `q`, `L`, `centroid`).

# Returns
- an array of real numbers.
"""
scalar_array(x::AbstractArray{<:AbstractFloat}) = x
scalar_array(x::AbstractArray) = Beamlines.scalarize(x)
