Base.promote_rule(::Type{DefExpr{T}}, ::Type{<:TimeDependentParam}) where {T} = DefExpr{TimeDependentParam}
Base.promote_rule(::Type{DefExpr{T}}, ::Type{BatchParam}) where {T} = DefExpr{promote_type(BatchParam, T)}
Beamlines.DefExpr{T}(a::TimeDependentParam) where {T} = DefExpr{T}(()->convert(T,a))
Beamlines.DefExpr{BatchParam}(a::BatchParam) = DefExpr{BatchParam}(()->a)

"""
    TrackReference

The references a `track!` call tracks against, resolved once by `resolve_reference!`:

- `species_ref`: species the Beamline fields and RF settings are designed for
- `p_over_q_ref`: reference p_over_q_ref the Bunch is tracked with in every element (Number or 
  TimeDependentParam). This is the Beamline p_over_q_ref times `field_scale` (same magnetic rigidity 
  magnitude, sign of the Bunch charge), or the Bunch's own if the Beamline has none set.
- `field_scale`: Beamline p_over_q_ref over the tracking `p_over_q_ref`: +1, or -1 if the Bunch 
  species has the opposite charge sign of `species_ref`
"""
struct TrackReference{P}
  species_ref::Species
  p_over_q_ref::P
  field_scale::Int
end

"""
    resolve_reference!(bunch::Bunch, species_ref, p_over_q_ref, notify::Bool=true) -> TrackReference

Resolves the reference species and energy between the Bunch and the Beamline. `species_ref` and 
`p_over_q_ref` are the Beamline's, or `nothing`/`GetError` if not set. If one of the Bunch or 
Beamline does not have a species or energy set, it is inherited from the other. If both have 
a reference energy set but they differ, the Bunch is ramped to the Beamline reference energy when 
entering the first element. If both have a species set but they differ, the fields of the Beamline 
are held fixed and the Bunch is tracked with the same magnitude of p_over_q_ref (magnetic rigidity) 
as the Beamline.
"""
function resolve_reference!(bunch::Bunch, species_ref, p_over_q_ref, notify::Bool=true)
  unset(x) = isnothing(x) || x isa Beamlines.GetError

  # Species
  if isnullspecies(bunch.species)
    unset(species_ref) && error("Neither the Bunch nor the Beamline has a species set")
    notify && println("Setting bunch.species = $species_ref (reference species from the Beamline)")
    setfield!(bunch, :species, species_ref)
  elseif unset(species_ref)
    species_ref = bunch.species
  elseif species_ref != bunch.species
    unset(p_over_q_ref) && error("The Bunch species ($(bunch.species)) differs from the Beamline reference species ($species_ref), but the Beamline has no reference energy set, so its normalized fields have no physical value")
    notify && println("Tracking $(bunch.species) through a Beamline with reference species $species_ref: the fields of the Beamline are held fixed")
  end
  field_scale = sign(chargeof(bunch.species)) == sign(chargeof(species_ref)) ? 1 : -1

  # Energy
  if unset(p_over_q_ref)
    isnan(bunch.p_over_q_ref) && error("Neither the Bunch nor the Beamline has a reference energy set")
    p_over_q_ref = bunch.p_over_q_ref
  else
    # Same magnetic rigidity magnitude as the Beamline, with the sign of the Bunch charge
    p_over_q_ref = field_scale == 1 ? p_over_q_ref : -p_over_q_ref
    if isnan(bunch.p_over_q_ref)
      t_ref = bunch.t_ref
      p0 = p_over_q_ref isa TimeDependentParam ? p_over_q_ref(t_ref) : p_over_q_ref
      notify && println("Setting bunch.p_over_q_ref = $p0 (reference p_over_q_ref from the Beamline at t_ref = $t_ref)")
      setfield!(bunch, :p_over_q_ref, typeof(bunch.p_over_q_ref)(p0))
    end
  end
  sign(bunch.p_over_q_ref) == sign(chargeof(bunch.species)) || error("bunch.p_over_q_ref = $(bunch.p_over_q_ref) has the wrong sign for species $(bunch.species)")
  # If both are set but differ, the Bunch is ramped to p_over_q_ref when entering the first element

  return TrackReference(species_ref, p_over_q_ref, field_scale)
end

#---------------------------------------------------------------------------------------------------

get_n_multipoles(::BMultipoleParams{T,N}) where {T,N} = N
get_n_multipoles(::EMultipoleParams{T,N}) where {T,N} = N

make_static(a::StaticArray) = SVector(a)
make_static(a::SizedArray) = SVector(a)
make_static(a) = a

#---------------------------------------------------------------------------------------------------

# Zero with all its derivatives, for decisions that skip work (a rotation, a coupled solution):
# a knob at zero is not zero. == has this meaning for numbers, ForwardDiff Duals (which compare
# their partials too), TimeDependentParams (zero only if constant) and PreParameters (never, so
# the stored values decide then); a TPS of GTPSA v1 compares only its value with ==, isequal
# compares every coefficient. (If GTPSA's == compares the coefficients too, as planned for v2,
# the TPS method is no longer needed and stays correct)
exactly_zero(x) = x == 0
exactly_zero(x::TPS) = isequal(x, 0)

# True if the dipole (first entry of bm) has no skew component in the bend frame. ks[1] == 0 
# is false for a time dependent ks[1], which it is (even if zero) whenever Kn0 is, so check the 
# stored values then
no_skew_dipole(bm, ks) = exactly_zero(ks[1]) ||
  (exactly_zero(getfield(bm, :s)[1]) && exactly_zero(getfield(bm, :tilt)[1]))

"""
    get_strengths(bm, L, p_over_q_ref, field_scale) -> Kn, Ks
Get non-integrated magnetic multipole strength arrays. Also see get_integrated_strengths.

`p_over_q_ref` is the tracking (Bunch) reference. Unnormalized strengths are divided by it, and
normalized strengths are multiplied by `field_scale` (see `TrackReference`), so that the physical 
fields are the same for any tracked species.

(Kn' + im*Ks') = (Kn + im*Ks)*exp(-im*order*tilt)

# Rotation:
Kn' = Kn*cos(order*tilt) + Ks*sin(order*tilt)
Ks' = Kn*-sin(order*tilt) + Ks*cos(order*tilt)

This works for both BMultipole and BMultipoleParams. Branchless bc SIMD -> basically 
no loss in computing both but benefit of branchless.
"""
@inline function get_strengths(bm, L, p_over_q_ref, field_scale)
  bmn = getfield(bm, :n)
  bms = getfield(bm, :s)
  bmtilt = getfield(bm, :tilt)
  # A PreParameter reference momentum (prepared tracking with a time dependent reference energy)
  # does not enter T: the strengths stay numbers, and only those divided by it are PreParameters
  ptype = p_over_q_ref isa PreParameter ? typeof(L) : typeof(p_over_q_ref)
  if isconcretetype(eltype(bmn))
    T = promote_type(eltype(bmn),
                    typeof(L), ptype
    )
  else
    if bmn isa AbstractArray
      T = promote_type(reduce(promote_type, typeof.(bmn)), 
                      reduce(promote_type, typeof.(bms)),
                      reduce(promote_type, typeof.(bmtilt)),
                      typeof(L), ptype
      )
    else
      T = promote_type(typeof(bmn), 
                      typeof(bms),
                      typeof(bmtilt),
                      typeof(L), ptype
      )
    end
  end
  n = T.(make_static(bmn))
  s = T.(make_static(bms))
  tilt = T.(make_static(bmtilt))
  order = getfield(bm, :order)
  normalized = getfield(bm, :normalized)
  integrated = getfield(bm, :integrated)
  uniform = T <: TimeDependentParam || p_over_q_ref isa PreParameter
  np = @. n*cos(order*tilt) + s*sin(order*tilt)
  sp = @. -n*sin(order*tilt) + s*cos(order*tilt)
  # With TimeDependentParams the two sides of an ifelse have different types, so the broadcast would 
  # build its element type at runtime (slow, especially on Julia >= 1.11). When all orders agree, 
  # do the same operations without the ifelse (uniform constant-folds for numbers)
  if uniform && all(normalized)
    np = @. np*field_scale
    sp = @. sp*field_scale
  elseif uniform && !any(normalized)
    np = @. np/p_over_q_ref
    sp = @. sp/p_over_q_ref
  else
    np = @. ifelse(!normalized, np/p_over_q_ref, np*field_scale)
    sp = @. ifelse(!normalized, sp/p_over_q_ref, sp*field_scale)
  end
  if uniform && all(integrated)
    np = @. np/L
    sp = @. sp/L
  elseif !(uniform && !any(integrated))
    np = @. ifelse(integrated, np/L, np)
    sp = @. ifelse(integrated, sp/L, sp)
  end
  return np, sp
end

@inline function get_integrated_strengths(bm, L, p_over_q_ref, field_scale)
  bmn = getfield(bm, :n)
  bms = getfield(bm, :s)
  bmtilt = getfield(bm, :tilt)
  # A PreParameter reference momentum (prepared tracking with a time dependent reference energy)
  # does not enter T: the strengths stay numbers, and only those divided by it are PreParameters
  ptype = p_over_q_ref isa PreParameter ? typeof(L) : typeof(p_over_q_ref)
  if isconcretetype(eltype(bmn))
    T = promote_type(eltype(bmn),
                    typeof(L), ptype
    )
  else
    if bmn isa AbstractArray
      T = promote_type(reduce(promote_type, typeof.(bmn)), 
                      reduce(promote_type, typeof.(bms)),
                      reduce(promote_type, typeof.(bmtilt)),
                      typeof(L), ptype
      )
    else
      T = promote_type(typeof(bmn), 
                      typeof(bms),
                      typeof(bmtilt),
                      typeof(L), ptype
      )
    end
  end
  n = T.(make_static(bmn))
  s = T.(make_static(bms))
  tilt = T.(make_static(bmtilt))
  order = getfield(bm, :order)
  normalized = getfield(bm, :normalized)
  integrated = getfield(bm, :integrated)
  uniform = T <: TimeDependentParam || p_over_q_ref isa PreParameter
  np = @. n*cos(order*tilt) + s*sin(order*tilt)
  sp = @. -n*sin(order*tilt) + s*cos(order*tilt)
  # With TimeDependentParams the two sides of an ifelse have different types, so the broadcast would 
  # build its element type at runtime (slow, especially on Julia >= 1.11). When all orders agree, 
  # do the same operations without the ifelse (uniform constant-folds for numbers)
  if uniform && all(normalized)
    np = @. np*field_scale
    sp = @. sp*field_scale
  elseif uniform && !any(normalized)
    np = @. np/p_over_q_ref
    sp = @. sp/p_over_q_ref
  else
    np = @. ifelse(!normalized, np/p_over_q_ref, np*field_scale)
    sp = @. ifelse(!normalized, sp/p_over_q_ref, sp*field_scale)
  end
  if uniform && !any(integrated)
    np = @. np*L
    sp = @. sp*L
  elseif !(uniform && all(integrated))
    np = @. ifelse(!integrated, np*L, np)
    sp = @. ifelse(!integrated, sp*L, sp)
  end
  return np, sp
end

@inline function get_e_strengths(em, L)
  emn = getfield(em, :n)
  ems = getfield(em, :s)
  emtilt = getfield(em, :etilt)
  if isconcretetype(eltype(emn))
    T = promote_type(eltype(emn),
                    typeof(L)
    )
  else
    if emn isa AbstractArray
      T = promote_type(reduce(promote_type, typeof.(emn)), 
                      reduce(promote_type, typeof.(ems)),
                      reduce(promote_type, typeof.(emtilt)),
                      typeof(L)
      )
    else
      T = promote_type(typeof(emn), 
                      typeof(ems),
                      typeof(emtilt),
                      typeof(L)
      )
    end
  end
  n = T.(make_static(emn))
  s = T.(make_static(ems))
  tilt = T.(make_static(emtilt))
  order = getfield(em, :order)
  integrated = getfield(em, :integrated)
  np = @. n*cos(order*tilt) + s*sin(order*tilt)
  sp = @. -n*sin(order*tilt) + s*cos(order*tilt)
  # With TimeDependentParams the two sides of an ifelse have different types, so the broadcast would 
  # build its element type at runtime (slow, especially on Julia >= 1.11). When all orders agree, 
  # do the same operations without the ifelse (T <: TimeDependentParam constant-folds for numbers)
  if T <: TimeDependentParam && all(integrated)
    np = @. np/L
    sp = @. sp/L
  elseif !(T <: TimeDependentParam && !any(integrated))
    np = @. ifelse(integrated, np/L, np)
    sp = @. ifelse(integrated, sp/L, sp)
  end
  return np, sp
end

#---------------------------------------------------------------------------------------------------

function rf_omega_calc(rfparams, beamlineparams, ref)
  if rfparams.rate_meaning == RateMeaning.Harmon
    circumference = beamlineparams.beamline.line[end].s_downstream
    v = R_to_v(ref.species_ref, ref.field_scale*ref.p_over_q_ref) # Beamline p_over_q_ref
    return 2*pi*rfparams.rate*v/circumference
  else
    return 2*pi*rfparams.rate
  end
end

#---------------------------------------------------------------------------------------------------

function rf_phi0_calc(rfparams, species)
  dphi = chargeof(species) > 0 ? 0 : pi

  if rfparams.zero_phase == PhaseRef.BelowTransition
    return rfparams.phi0 - pi/2 + dphi
  elseif rfparams.zero_phase == PhaseRef.AboveTransition
    return rfparams.phi0 + pi/2 + dphi
  elseif rfparams.zero_phase == PhaseRef.Accelerating
    return rfparams.phi0 + dphi
  else
    error("RF parameter zero_phase value not set correctly.")
  end
end

#---------------------------------------------------------------------------------------------------
"""
    rf_step_calc(n_cells, L_active, rf_omega, L) -> n_cells_out, L_active_out

For an element of length `L`, calculate the number of RF cells (kicks) `n_cells_out` and the active length 
`L_active_out` given the input number of cells `n_cells` and the active length length `L_active`.

If `L_active` is negative, `L_active_out` is set to the element length `L`.
If `n_cells` is negative, `n_cells_out` is set so that the cell length is near half a wavelength.
If `L_active` is zero, `n_cells_out` is set to zero.
"""
function rf_step_calc(n_cells, L_active, rf_omega, L)  
  L_active < 0 ? L_act = L : L_act = L_active

  if n_cells < 0
    return round(rf_omega * L_act / (pi * C_LIGHT)), L_act
  elseif L_active == 0
    return 0, L_active
  else
    return n_cells, L_act
  end
end

#---------------------------------------------------------------------------------------------------

function drift_params(species::Species, p_over_q_ref)
  beta_gamma_0 = R_to_beta_gamma(species, p_over_q_ref)
  tilde_m = 1/beta_gamma_0
  gamsqr_0 = @FastGTPSA 1+beta_gamma_0*beta_gamma_0
  beta_0 = @FastGTPSA beta_gamma_0/sqrt(gamsqr_0)
  return tilde_m, gamsqr_0, beta_0
end

# Arguments of the magnetic edge fringe! (kernels/fringe.jl) of the element (or of its slice: its
# first slice has the entrance, its last the exit), or nothing if no end of it has a fringe field
# model. Every tracking method takes its edges from here, so the edges do not depend on the method
# or on BendParams (but on the face angles e1, e2 in them). Kn0, Ks0 (nothing if the magnet has no
# dipole), mm, kn, ks are the strengths in the frame of the body, which w rotates into
@inline function magnetic_edge_params(ele, a, tilde_m, beta_0, w, w_inv, Ksol, Kn0, Ks0, mm, kn, ks)
  fin = ele.universalparams.fringe_in
  fout = ele.universalparams.fringe_out
  isnothing(fin) && isnothing(fout) && return nothing
  bp = ele.bendparams
  if isnothing(bp)
    e1 = nothing
    e2 = nothing
  else
    bp.edge1_int == 0 && bp.edge2_int == 0 || error("Fringe fields with edge integrals (edge1_int, edge2_int) are not implemented yet. Set them to 0, or fringe_in and fringe_out to nothing")
    e1 = bp.e1
    e2 = bp.e2
  end
  alpha_in = isnothing(fin) ? 0.0 : fin.alpha
  alpha_out = isnothing(fout) ? 0.0 : fout.alpha
  nmax_in = isnothing(fin) ? 0 : fin.max_multipole
  nmax_out = isnothing(fout) ? 0 : fout.max_multipole
  return (a, tilde_m, beta_0, w, w_inv, e1, e2, Ksol, Kn0, Ks0, mm, kn, ks,
          alpha_in, alpha_out, nmax_in, nmax_out)
end

# The frame of the body of a straight element with BendParams (g_ref = 0) is rotated by tilt_ref:
# its edges are tracked in it (w, w_inv; nothing without BendParams), its body in the frame of the
# element with the strengths kn, ks of the body frame rotated by tilt_ref (as get_strengths rotates
# the strengths of a multipole by its tilt)
@inline function straight_body_frame(bp, mm, kn, ks)
  isnothing(bp) && return nothing, nothing, kn, ks
  tilt = bp.tilt_ref
  w = exactly_zero(tilt) ? nothing : rot_quaternion(0, 0, -tilt)
  w_inv = exactly_zero(tilt) ? nothing : inv_rot_quaternion(0, 0, -tilt)
  kn_body = @. kn*cos(mm*tilt) + ks*sin(mm*tilt)
  ks_body = @. -kn*sin(mm*tilt) + ks*cos(mm*tilt)
  return w, w_inv, kn_body, ks_body
end
