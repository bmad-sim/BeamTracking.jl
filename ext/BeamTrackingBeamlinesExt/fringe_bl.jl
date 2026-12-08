# Fringe field models of the ends of an element (Beamlines' fringe_in, fringe_out; an end that
# fringe_at does not include has none). For the model of an end, edge(model, tm, kc, bunch, ele,
# shape, Val(sgn)) pushes its kernels at the entrance (sgn = 1) or the exit (sgn = -1) of the
# element (of its first or last slice), around the body (universal!). shape: see edge_shape.
# A method for a model and a tracking method can replace the general one of the model.

@inline edge(::Nothing, tm, kc, bunch, ele, shape, sgn) = kc

# The hard-edge limit of the fringe of the field of the element: the multipole field
# (BMultipoleParams, fringe!) and the electric dipole (EMultipoleParams, Exact only:
# electric_edge!), in the body frame. None for a zero length element. A field map (EMFieldParams) or
# a four-potential (FourPotentialParams) is a field of its own, with its ends included
@inline function edge(model::HardEdge, tm, kc, bunch, ele, shape, ::Val{sgn}) where {sgn}
  ele.universalparams.L == 0 && return kc
  if !isnothing(ele.bmultipoleparams)
    args = (hard_edge_params(model, ele, bunch, shape, Val{sgn}())..., Val{sgn}())
    kc = push(kc, make_kernel_call(BeamTracking.fringe!, args))
  end
  if !isnothing(ele.emultipoleparams) && !isnothing(bunch.coords.q)
    tilde_m, _, _ = drift_params(bunch.species, ele.ref.p_over_q_ref)
    kE, w, w_inv = electric_dipole(ele)
    args = (gyromagnetic_anomaly(bunch.species), tilde_m, kE, w, w_inv, Val{sgn}())
    kc = push(kc, make_kernel_call(BeamTracking.electric_edge!, args))
  end
  return kc
end

# Which of Ksol, Kn0, Ks0 (hard_edge_params) are numbers, not nothing, depends on the orders and
# the values of the multipoles. Decided after the barrier (universal!), the types of the arguments
# of each edge kernel, and of the kernel chain after it, would be built at run time (1.3 instead of
# 0.6 us per magnet to build its kernels). edge_shape decides it before the barrier (unpack_bl.jl)
# as Val((Ksol, Kn0, Ks0 are numbers, normalization)), with the same get_strengths call as
# hard_edge_params (the reference momentum p of the body), and shaped checks that they agree.
# normalization (:all, :none, :mixed: all_normalized) makes the branch of get_strengths static.
# nothing: decided after the barrier
function edge_shape(bm, L, p, field_scale)
  # No edges for zero length (edge), where get_strengths would divide by L (a Taylor series by
  # zero aborts GTPSA)
  L == 0 && return nothing
  mm = bm.order
  isempty(mm) && return nothing
  nm = getfield(bm, :normalized)
  nrm = all(nm) ? :all : !any(nm) ? :none : :mixed
  j = findfirst(==(1), mm)
  isnothing(j) && return Val((first(mm) == 0, false, false, nrm))
  _, ks = get_strengths(bm, L, p, field_scale, Val(nrm))
  return Val((first(mm) == 0, true, has_skew_dipole(bm, ks, j), nrm))
end

normalization(::Nothing) = nothing
normalization(::Val{S}) where {S} = Val(S[4])

has_skew_dipole(bm, ks, j) = !(exactly_zero(ks[j]) || (exactly_zero(getfield(bm, :s)[j]) &&
                                                       exactly_zero(getfield(bm, :tilt)[j])))

@inline shaped(::Nothing, Ksol, Kn0, Ks0) = (Ksol, Kn0, Ks0)
@inline shaped(::Val{S}, Ksol, Kn0, Ks0) where {S} =
  (S[1] ? something(Ksol) : Ksol::Nothing, S[2] ? something(Kn0) : Kn0::Nothing,
   S[3] ? something(Ks0) : Ks0::Nothing)

# Arguments of fringe! (kernels/fringe.jl) for the HardEdge model of one end: the face angle of
# that end (nothing without BendParams), the strengths in the body frame (rolled by tilt_ref: see
# alignment), Kn0, Ks0 nothing if the magnet has no (skew) dipole, and the model's alpha and
# max_multipole
@inline function hard_edge_params(model::HardEdge, ele, bunch, shape, ::Val{sgn}) where {sgn}
  tilde_m, _, beta_0 = drift_params(bunch.species, ele.ref.p_over_q_ref)
  a = gyromagnetic_anomaly(bunch.species)
  bm = ele.bmultipoleparams
  mm = bm.order
  kn, ks = get_strengths(bm, ele.universalparams.L, ele.ref.p_over_q_ref, ele.ref.field_scale,
                         normalization(shape))
  Ksol = first(mm) == 0 ? kn[1] : nothing
  Kn0::Union{Nothing,eltype(kn)} = nothing
  Ks0::Union{Nothing,eltype(ks)} = nothing
  for j in 1:length(mm)
    if mm[j] == 1
      Kn0 = kn[j]
      # No edge of a skew dipole the magnet does not have (as no_skew_dipole decides)
      if has_skew_dipole(bm, ks, j)
        Ks0 = ks[j]
      end
    end
  end
  Ksol, Kn0, Ks0 = shaped(shape, Ksol, Kn0, Ks0)
  bp = ele.bendparams
  if isnothing(bp)
    e = nothing
  else
    edge_int = sgn == 1 ? bp.edge1_int : bp.edge2_int
    edge_int == 0 || error("Fringe fields with edge integrals (edge1_int, edge2_int) are not " *
      "implemented yet. Set them to 0, or leave that end out of fringe_at")
    e = sgn == 1 ? bp.e1 : bp.e2
  end
  return (a, tilde_m, beta_0, e, Ksol, Kn0, Ks0, mm, kn, ks, model.alpha, model.max_multipole)
end
