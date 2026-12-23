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
    unset(p_over_q_ref) && error(lazy"The Bunch species ($(bunch.species)) differs from the Beamline reference species ($species_ref), but the Beamline has no reference energy set, so its normalized fields have no physical value")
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
  sign(bunch.p_over_q_ref) == sign(chargeof(bunch.species)) || error(lazy"bunch.p_over_q_ref = $(bunch.p_over_q_ref) has the wrong sign for species $(bunch.species)")
  # If both are set but differ, the Bunch is ramped to p_over_q_ref when entering the first element

  return TrackReference(species_ref, p_over_q_ref, field_scale)
end

#---------------------------------------------------------------------------------------------------

get_n_multipoles(::BMultipoleParams{T,N}) where {T,N} = N
get_n_multipoles(::EMultipoleParams{T,N}) where {T,N} = N

make_static(a::StaticArray) = SVector(a)
make_static(a::SizedArray) = SVector(a)
make_static(a) = a

# The strengths v as Ts. If these are TPSs, a number becomes one of the TPSA of the first TPS in refs: its type
# alone does not know that
@inline as_strengths(::Type{T}, v, refs...) where {T} = T.(make_static(v))
as_strengths(::Type{T}, v, refs...) where {T<:AbstractTPS} = T.(TPSAInterface.like.(make_static(v), first_tps(refs...)))
first_tps(x::AbstractTPS, refs...) = x
first_tps(x, refs...) = first_tps(refs...)
function first_tps(x::AbstractArray, refs...)
  i = findfirst(y -> y isa AbstractTPS, x)
  return isnothing(i) ? first_tps(refs...) : x[i]
end

#---------------------------------------------------------------------------------------------------

# Zero with all its derivatives, for decisions that skip work (a rotation, a coupled solution):
# a knob at zero is not zero. == has this meaning for numbers, ForwardDiff Duals (which compare
# their partials too), TimeDependentParams (zero only if constant) and PreParameters (never, so
# the stored values decide then); a TPS of GTPSA v1 compares only its value with ==, isequal
# compares every coefficient. (If GTPSA's == compares the coefficients too, as planned for v2,
# the TPS method is no longer needed and stays correct)
exactly_zero(x) = x == 0
exactly_zero(x::AbstractTPS) = isequal(x, 0)

# Whether the body frame of an element is rolled against its branch frame without misalignment:
# a bend with tilt_ref (PALS). The roll is part of the branch <-> body transform (alignment)
rolled_body(bendparams) = !isnothing(bendparams) && !exactly_zero(bendparams.tilt_ref)

# True if the dipole (first entry of bm) has no skew component in the bend frame. ks[1] == 0 
# is false for a time dependent ks[1], which it is (even if zero) whenever Kn0 is, so check the 
# stored values then
no_skew_dipole(bm, ks) = exactly_zero(ks[1]) ||
  (exactly_zero(getfield(bm, :s)[1]) && exactly_zero(getfield(bm, :tilt)[1]))

"""
    get_strengths(bm, L, p_over_q_ref, field_scale, nrm=nothing) -> Kn, Ks
Get non-integrated magnetic multipole strength arrays. Also see get_integrated_strengths.
`nrm`: `nothing`, or which strengths are normalized, decided before the function barrier
(`Val(:all)`, `Val(:none)`, `Val(:mixed)`; see `normalization`).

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
# Not inlined: it runs once per element (slice) on the host, and its broadcasts of static arrays,
# inlined into universal! of every element shape, were 36% of the line tables of its stored code
@noinline function get_strengths(bm, L, p_over_q_ref, field_scale, nrm=nothing)
  bmn = getfield(bm, :n)
  bms = getfield(bm, :s)
  bmtilt = getfield(bm, :tilt)
  # A PreParameter reference momentum (prepared tracking with a time dependent reference energy)
  # does not enter T: the strengths stay numbers, and only those divided by it are PreParameters.
  # Nor does a TimeDependentParam one (per-particle ramp): only those divided by it are time
  # dependent (as TimeDependentParams, the nested closures of the rotation took long to build into
  # the types of the kernels at run time)
  ptype = p_over_q_ref isa PreParameter || p_over_q_ref isa TimeDependentParam ? typeof(L) :
          typeof(p_over_q_ref)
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
  n = as_strengths(T, bmn, bmn, bms, bmtilt, L, p_over_q_ref)
  s = as_strengths(T, bms, bmn, bms, bmtilt, L, p_over_q_ref)
  tilt = as_strengths(T, bmtilt, bmn, bms, bmtilt, L, p_over_q_ref)
  order = getfield(bm, :order)
  normalized = getfield(bm, :normalized)
  integrated = getfield(bm, :integrated)
  uniform = T <: TimeDependentParam || p_over_q_ref isa PreParameter ||
            p_over_q_ref isa TimeDependentParam
  np = @. n*cos(order*tilt) + s*sin(order*tilt)
  sp = @. -n*sin(order*tilt) + s*cos(order*tilt)
  # With TimeDependentParams the two sides of an ifelse have different types, so the broadcast would 
  # build its element type at runtime (slow, especially on Julia >= 1.11). When all orders agree, 
  # do the same operations without the ifelse (uniform constant-folds for numbers)
  if uniform && all_normalized(nrm, normalized)
    np = @. np*field_scale
    sp = @. sp*field_scale
  elseif uniform && none_normalized(nrm, normalized)
    np = @. np/p_over_q_ref
    sp = @. sp/p_over_q_ref
  elseif p_over_q_ref isa TimeDependentParam
    # Both kinds with a time dependent reference: all time dependent (constant for the normalized
    # ones), so that the kernels get one kind of number
    np = @. ifelse(!normalized, np/p_over_q_ref, TimeDependentParam(np*field_scale))
    sp = @. ifelse(!normalized, sp/p_over_q_ref, TimeDependentParam(sp*field_scale))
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

# Whether all (none) of the strengths are normalized: from the values, or decided before the
# barrier as Val(:all), Val(:none) or Val(:mixed) (normalization), which makes the branch of
# get_strengths static (with a time dependent reference its branches have different types)
all_normalized(::Nothing, normalized) = all(normalized)
all_normalized(::Val{S}, normalized) where {S} = S === :all
none_normalized(::Nothing, normalized) = !any(normalized)
none_normalized(::Val{S}, normalized) where {S} = S === :none

# Which strengths of bm are normalized, for get_strengths: decided before the function barrier
# (_track!) with a time dependent reference energy, where it decides the types of the strengths
# (nothing otherwise), and kept in the LoweredElement
function normalization(bm)
  nm = getfield(bm, :normalized)
  return Val(all(nm) ? :all : !any(nm) ? :none : :mixed)
end

# The strengths of the multipoles of the element (get_strengths), in its body frame, for the body
# and the edges alike: those computed in universal! for a magnet with edges
@inline strengths(ele) = isnothing(ele.strengths) ?
  get_strengths(ele.bmultipoleparams, ele.universalparams.L, ele.ref.p_over_q_ref,
                ele.ref.field_scale, ele.normalization) : ele.strengths

# Not inlined (as get_strengths)
@noinline function get_integrated_strengths(bm, L, p_over_q_ref, field_scale)
  bmn = getfield(bm, :n)
  bms = getfield(bm, :s)
  bmtilt = getfield(bm, :tilt)
  # A PreParameter reference momentum (prepared tracking with a time dependent reference energy)
  # does not enter T: the strengths stay numbers, and only those divided by it are PreParameters.
  # Nor does a TimeDependentParam one (per-particle ramp): only those divided by it are time
  # dependent (as TimeDependentParams, the nested closures of the rotation took long to build into
  # the types of the kernels at run time)
  ptype = p_over_q_ref isa PreParameter || p_over_q_ref isa TimeDependentParam ? typeof(L) :
          typeof(p_over_q_ref)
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
  n = as_strengths(T, bmn, bmn, bms, bmtilt, L, p_over_q_ref)
  s = as_strengths(T, bms, bmn, bms, bmtilt, L, p_over_q_ref)
  tilt = as_strengths(T, bmtilt, bmn, bms, bmtilt, L, p_over_q_ref)
  order = getfield(bm, :order)
  normalized = getfield(bm, :normalized)
  integrated = getfield(bm, :integrated)
  uniform = T <: TimeDependentParam || p_over_q_ref isa PreParameter ||
            p_over_q_ref isa TimeDependentParam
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
  elseif p_over_q_ref isa TimeDependentParam
    # Both kinds with a time dependent reference: all time dependent (constant for the normalized
    # ones), so that the kernels get one kind of number
    np = @. ifelse(!normalized, np/p_over_q_ref, TimeDependentParam(np*field_scale))
    sp = @. ifelse(!normalized, sp/p_over_q_ref, TimeDependentParam(sp*field_scale))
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
  n = as_strengths(T, emn, emn, ems, emtilt, L)
  s = as_strengths(T, ems, emn, ems, emtilt, L)
  tilt = as_strengths(T, emtilt, emn, ems, emtilt, L)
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
  # (a Float64: an Irrational can't be added to the SIMD.Vec times of a time dependent phi0)
  dphi = chargeof(species) > 0 ? 0 : Float64(pi)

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

# Of the Bunch species at the reference of the body of a LoweredElement (computed in universal!)
drift_params(ele) = ele.drift

function drift_params(species::Species, p_over_q_ref)
  beta_gamma_0 = R_to_beta_gamma(species, p_over_q_ref)
  tilde_m = 1/beta_gamma_0
  gamsqr_0 = @FastTPSA 1+beta_gamma_0*beta_gamma_0
  beta_0 = @FastTPSA beta_gamma_0/sqrt(gamsqr_0)
  return tilde_m, gamsqr_0, beta_0
end

# The order 2 integrator takes steps of ds_step: the quantities of the exact bend that depend only
# on its step (BeamTracking.exact_bend_constants, the last of bkb_multipole!'s params) are computed
# once here for every particle, in the coordinates' type as the kernel would. Other integrators
# (substeps of other lengths), and parameters evaluated per particle or at the call (BatchParam,
# TimeDependentParam, PreParameter), keep nothing: the kernel computes them per particle. Not
# inlined: its code would be stored again in universal! of every bend. Its result is not inferred
# (push is called dynamically anyway): inferring push for these calls in universal! stored ~2000
# more code instances in the SciBmad image on Julia 1.13 (+2.0-2.9 MB)
with_bend_constants(kcall, bunch) = kcall
@noinline function with_bend_constants(
  kcall::BeamTracking.KernelCall{typeof(BeamTracking.order_two_integrator!),
                                 <:Tuple{typeof(BeamTracking.bkb_multipole!),Vararg}},
  bunch
)
  ker, params, photon_params, ds_step, n_steps, opt_scheme, L = kcall.args
  radiation_params, tilde_m, beta_0, a, g, w, w_inv, k0, mm, kn, ks = params  # (the last: nothing)
  g isa Number && ds_step isa Number || return kcall
  T = eltype(bunch.coords.v)
  gT = BeamTracking.num_lower(T, g)
  ds_stepT = BeamTracking.num_lower(T, ds_step)
  bc = BeamTracking.exact_bend_constants(gT*ds_stepT, gT, ds_stepT)
  args = (ker, (radiation_params, tilde_m, beta_0, a, g, w, w_inv, k0, mm, kn, ks, bc),
          photon_params, ds_step, n_steps, opt_scheme, L)
  return Base.inferencebarrier(BeamTracking.KernelCall(kcall.kernel, args))
end
