# CSR through a Beamline: setup once per track!(bunch, bl; csr) or
# prepare(bunch, bl; csr) call (reference survey, centroid orbit,
# geometry, charges), and which slices are kicked. Ported from CSR.jl's
# CSRBeamTrackingExt (effect.jl).

"""
    csr_ref_curvature(bp, ix)

Reference curvature [1/m] in the horizontal plane of element `ix`
(`g_ref`, sign from `tilt_ref ∈ {0, π}`), scalarized. Bends out of
the horizontal plane are not supported by the planar geometry
(error).

# Arguments
- `bp`: the element's `BendParams` (evaluated), or `nothing`.
- `ix`: element index, for the error message.
"""
function csr_ref_curvature(bp, ix)
  isactive(bp) || return 0.0
  g = Beamlines.scalarize(float(bp.g_ref))
  g == 0 && return 0.0
  tilt = Beamlines.scalarize(bp.tilt_ref)
  abs(sin(tilt)) < 1e-12 || error("CSRSettings: element $ix bends " *
    "out of the horizontal plane (tilt_ref = $(bp.tilt_ref))")
  return g * sign(cos(tilt))
end

"""
    csr_ref_exit(f, L, g, pp)

Reference floor position `(; r, theta, s)` at the exit of an element
entered at `f`.

# Arguments
- `f`: floor position at the entrance.
- `L`: element length [m].
- `g`: reference curvature [1/m] (`csr_ref_curvature`).
- `pp`: the element's `PatchParams` (evaluated), or `nothing`.
"""
function csr_ref_exit(f::NamedTuple, L, g, pp)
  isactive(pp) || return advance_floor(f, L, g)
  rot = Beamlines.scalarize.((pp.dx_rot, pp.dy_rot, pp.dz_rot))
  ez = BeamTracking.quat_rotate((0, 0, 1), rot_quaternion(rot...))
  dr = Beamlines.scalarize.((pp.dx, pp.dy, pp.dz))
  return advance_floor_patch(f, dr, ez, L)
end

"""
    macro_weights(bunch)

Real particles per macroparticle as a vector (`weight = nothing`
means 1).
"""
function macro_weights(bunch)
  wt = bunch.coords.weight
  N = size(bunch.coords.v, 1)
  isnothing(wt) && return ones(N)
  wt isa Number && return fill(float(wt), N)
  return collect(float.(wt))
end

"""
    bunch_centroid(bunch, w, alive)

Charge-weighted mean of the live particles' coordinates.

# Arguments
- `bunch`: the `Bunch`.
- `w`: weights (`macro_weights`).
- `alive`: live-particle mask.
"""
function bunch_centroid(bunch, w, alive)
  v = bunch.coords.v
  wa = w .* alive
  Beamlines.scalarize(sum(wa)) > 0 ||
    error("CSRSettings: no live particles")
  return vec(sum(v .* wa; dims = 1)) ./ sum(wa)
end

"""
    centroid_bunch(bunch, c0)

Single-particle bunch at `c0` for the centroid orbit, with the
species, reference and weight type of `bunch` (weight 1).
"""
function centroid_bunch(bunch, c0)
  wt = bunch.coords.weight
  w1 = isnothing(wt) ? nothing : wt isa Number ? one(wt) :
       fill!(similar(wt, 1), one(eltype(wt)))
  return Bunch(reshape(c0, 1, 6), nothing, w1;
               species = bunch.species,
               p_over_q_ref = bunch.p_over_q_ref,
               t_ref = bunch.t_ref)
end

"""
    csr_setup(settings, bunch, bl; kwargs...) -> NamedTuple

Reference survey of `bl.line` (with patches), centroid orbit (one
particle tracked element by element without CSR, with the keywords
`kwargs` of the tracking call), `CSRGeometry` and macroparticle
charges. Called once per `track!(bunch, bl; csr)` or
`prepare(bunch, bl; csr)` call, after the reference is resolved.
Empties `settings.record`. Errors if the centroid particle is lost.

# Arguments
- `settings`: the `CSRSettings` of the call.
- `bunch`: the `Bunch` tracked (or prepared for).
- `bl`: the `Beamline`.
- `kwargs`: keywords of the tracking call, passed on to the
  centroid's `track!` (decision 40).

# Returns
- `(; settings, geom, q, first_bend, replay_ix)`: the settings, the
  `CSRGeometry`, the charges [C] per macroparticle, the index of the
  first bending element (`length(bl.line) + 1` if none) and, with
  `settings.replay`, a `Dict` from `(ix, k)` to the index of that
  kick in `settings.replay` (`nothing` otherwise).
"""
function csr_setup(settings::CSRSettings, bunch::Bunch, bl::Beamline;
                   kwargs...)
  line = bl.line
  context = bl.context
  n = length(line)
  isnothing(settings.record) || empty!(settings.record)

  # Reference geometry
  L = Vector{Float64}(undef, n)
  g = Vector{Float64}(undef, n)
  f = (; r = SVector(0.0, 0.0, 0.0), theta = 0.0, s = 0.0)
  ref_exit = Vector{typeof(f)}(undef, n)
  for (i, ele) in enumerate(line)
    L[i] = Beamlines.scalarize(
      float(deval(ele.UniversalParams, context).L))
    pp = deval(ele.PatchParams, context)
    g[i] = isactive(pp) ? 0.0 :
           csr_ref_curvature(deval(ele.BendParams, context), i)
    f = csr_ref_exit(f, L[i], g[i], pp)
    ref_exit[i] = f
  end
  first_bend = something(findfirst(!iszero, g), n + 1)

  # Centroid orbit (no CSR)
  w = macro_weights(bunch)
  alive = bunch.coords.state .== BeamTracking.STATE_ALIVE
  cs = settings.centroid_start
  c0 = isnothing(cs) ? bunch_centroid(bunch, w, alive) :
       collect(float.(cs))
  Tc = promote_type(eltype(bunch.coords.v), eltype(c0))
  eltype(c0) == Tc || (c0 = convert(Vector{Tc}, c0))
  cb = centroid_bunch(bunch, c0)
  centroid = Matrix{Float64}(undef, n + 1, 6)
  centroid[1, :] = Beamlines.scalarize.(c0)
  for (i, ele) in enumerate(line)
    track!(cb, ele; context, notify = false, kwargs...)
    cb.coords.state[1] == BeamTracking.STATE_ALIVE ||
      error("CSRSettings: centroid orbit lost in element $i")
    centroid[i+1, :] = Beamlines.scalarize.(cb.coords.v[1, :])
  end
  geom = CSRGeometry(L, g, ref_exit, centroid;
                     bmad_compat = settings.bmad_compat)
  q = Beamlines.scalarize.(w) .*
      abs(chargeof(bunch.species; C = true))
  rp = settings.replay
  replay_ix = isnothing(rp) ? nothing :
    Dict{Tuple{Int,Int},Int}((p.ix, p.k) => i
                             for (i, p) in reverse(collect(
                               enumerate(rp))))
  return (; settings, geom, q, first_bend, replay_ix)
end

"""
    csr_kicked(st, ele, tm, ix, k, n_slices, L_slice) -> Bool

Whether slice `k` of element `ix` gets a CSR kick (decision 36):
nonzero length, a bend or after the first bend of the line, not
tracked with `SaganCavity`, `settings.on(ele)` and, for a replay, a
recorded kick there (an error if it was recorded with another number
of slices).

# Arguments
- `st`: from `csr_setup`.
- `ele`: the `LatElement`.
- `tm`: its tracking method.
- `ix`, `k`, `n_slices`: element index, slice number, number of
  slices.
- `L_slice`: slice length [m].
"""
function csr_kicked(st, ele, tm, ix, k, n_slices, L_slice)
  Beamlines.scalarize(L_slice) > 0 || return false
  ix >= st.first_bend || return false
  tm isa SaganCavity && return false
  st.settings.on(ele)::Bool || return false
  isnothing(st.replay_ix) && return true
  i = get(st.replay_ix, (ix, k), 0)
  i == 0 && return false
  m = st.settings.replay[i].n_slices
  m == n_slices || error("CSRSettings: element $ix has $n_slices " *
    "slice(s), but $m when the kicks were recorded")
  return true
end
