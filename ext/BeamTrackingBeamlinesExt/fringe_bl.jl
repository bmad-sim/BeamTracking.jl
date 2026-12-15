# Fringe field models of the ends of an element (Beamlines' fringe_in, fringe_out; an end that
# fringe_at does not include has none). For the model of an end, edge(model, tm, kc, bunch, ele,
# ecase, Val(sgn)) pushes its kernels at the entrance (sgn = 1) or the exit (sgn = -1) of the
# element (of its first or last slice), around the body (universal!). ecase: see edge_case.
# A method for a model and a tracking method can replace the general one of the model.

@inline edge(::Nothing, tm, kc, bunch, ele, ecase, sgn) = kc

# The hard-edge limit of the fringe of the field of the element: the multipole field
# (BMultipoleParams, fringe!) and the electric dipole (EMultipoleParams, Exact only:
# electric_edge!), in the body frame. None for a zero length element. A field map (EMFieldParams) or
# a four-potential (FourPotentialParams) is a field of its own, with its ends included
@inline function edge(model::HardEdge, tm, kc, bunch, ele, ecase, ::Val{sgn}) where {sgn}
  ele.universalparams.L == 0 && return kc
  # The end for fringe!: a value where both ends have the same parts (on CPUs, no face, no dipole),
  # else a type (see fringe!)
  same_parts = get_backend(bunch.coords.v) isa KernelAbstractions.CPU &&
               isnothing(ele.bendparams) && !dipole_edges(ecase)
  end_ = same_parts ? sgn : Val{sgn}()
  if !isnothing(ele.bmultipoleparams)
    args = (hard_edge_params(model, ele, bunch, ecase, Val{sgn}())..., end_)
    kc = push(kc, make_kernel_call(BeamTracking.fringe!, args))
  end
  if !isnothing(ele.emultipoleparams) && !isnothing(bunch.coords.q)
    tilde_m, _, _ = drift_params(ele)
    kE, w, w_inv = electric_dipole(ele)
    args = (gyromagnetic_anomaly(bunch.species), tilde_m, kE, w, w_inv, Val{sgn}())
    kc = push(kc, make_kernel_call(BeamTracking.electric_edge!, args))
  end
  return kc
end

# Which multipoles of bm have edges of their own, Val((solenoid, dipole, skew dipole)): the
# solenoid (order 0) and the dipole (order 1) if bm has them, and the skew part of the dipole if
# it is not exactly zero in the body frame: -Kn0 sin(tilt0) + Ks0 cos(tilt0) of the stored values,
# which the normalization and the length only scale (as no_skew_dipole decides; an exactly zero
# stored Ks0 and tilt0 also decide it for a time dependent strength, whose comparisons are false).
# From the parameters alone, before the function barrier (_track!), so that the types of the
# arguments of fringe! (nothing where there is none) are known after it: decided after it, the
# types of each edge and of the chain after it were built at run time (1.3 instead of 0.6 us per
# magnet to build its kernels). nothing for zero length, where there are no edges
function edge_case(bm, L)
  mm = bm.order
  (L == 0 || isempty(mm)) && return nothing
  j = findfirst(==(1), mm)
  isnothing(j) && return Val((first(mm) == 0, false, false))
  n = getfield(bm, :n)[j]
  s = getfield(bm, :s)[j]
  tilt = getfield(bm, :tilt)[j]
  skew = !((exactly_zero(s) && exactly_zero(tilt)) || exactly_zero(-n*sin(tilt) + s*cos(tilt)))
  return Val((first(mm) == 0, true, skew))
end

# Whether a magnet has dipole edges (normal or skew; ecase from edge_case)
dipole_edges(::Val{S}) where {S} = S[2] || S[3]
dipole_edges(::Nothing) = false

# Arguments of fringe! (kernels/fringe.jl) for the HardEdge model of one end: the face angle e of
# that end and (sin(e), cos(e)) (nothing without BendParams), the strengths in the body frame
# (rolled by tilt_ref: see alignment), Ksol, Kn0, Ks0 nothing where edge_case says there is none,
# and the model's cylindrical_dipole and max_bmultipole
@inline function hard_edge_params(model::HardEdge, ele, bunch, ::Val{S}, ::Val{sgn}) where {S, sgn}
  tilde_m, _, beta_0 = drift_params(ele)
  a = gyromagnetic_anomaly(bunch.species)
  mm = ele.bmultipoleparams.order
  kn, ks = strengths(ele)
  j1 = 0
  for j in 1:length(mm)
    if mm[j] == 1
      j1 = j
    end
  end
  Ksol = S[1] ? kn[1] : nothing
  Kn0 = S[2] ? kn[j1] : nothing
  Ks0 = S[3] ? ks[j1] : nothing
  bp = ele.bendparams
  if isnothing(bp)
    e = nothing
    sc = nothing
  else
    edge_int = sgn == 1 ? bp.edge1_int : bp.edge2_int
    edge_int == 0 || error("Fringe fields with edge integrals (edge1_int, edge2_int) are not " *
      "implemented yet. Set them to 0, or leave that end out of fringe_at")
    e = sgn == 1 ? bp.e1 : bp.e2
    sc = (sin(e), cos(e))
  end
  return (a, tilde_m, beta_0, e, sc, Ksol, Kn0, Ks0, mm, kn, ks, model.cylindrical_dipole,
          model.max_bmultipole)
end
