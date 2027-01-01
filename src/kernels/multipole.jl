"""
    multipole_kick!(i, coords, ms, knl, ksl, excluding)

Track a beam of particles through a thin-lens multipole
having integrated normal and skew strengths listed in the
coefficient vectors knl and ksl respectively. The vector ms
lists the orders of the corresponding entries in knl and ksl.

The algorithm used in this function takes advantage of the
complex representation of the vector potential Az,
  - ``-Re{ sum_m (b_m + i a_m) (x + i y)^m / m! }``,
and uses a Horner-like scheme (see Shachinger and Talman
[SSC-52]) to compute the transverse kicks induced by a pure
multipole magnet. This method supposedly has good numerical
properties, though I've not seen a proof of that claim.

## Arguments
 - ms:          vector of m values for non-zero multipole coefficients
 - knl:         vector of normal integrated multipole strengths
 - ksl:         vector of skew integrated multipole strengths
 - excluding:   Multipole order to exclude. Set non-positive to not exclude anything.

 NB: Here the j-th component of knl (ksl) denotes the normal (skew) component of the multipole 
   strength of order ms[j] (after scaling by the reference Bρ).
   For example, if ms[j] = 3, then knl[j] denotes the normal integrated sextupole strength scaled by Bρo.
   Moreover, and this is essential, the multipole coefficients must appear in ascending order.
"""
@makekernel function multipole_kick!(i, coords::Coords, ms, knl, ksl, excluding)
  v = coords.v
  alive = (coords.state[i] == STATE_ALIVE)
  bx, by = normalized_field(ms, knl, ksl, v[i,XI], v[i,YI], excluding)
  # (the new momenta into the TPSs of the field, see exact_drift!)
  @FastTPSA! by = v[i,PXI] - vifelse_zero(alive, by)
  v[i,PXI] = by
  @FastTPSA! bx = v[i,PYI] + vifelse_zero(alive, bx)
  v[i,PYI] = bx
end # function multipole_kick!()


# === THIS BLOCK WAS PARTIALLY WRITTEN BY CLAUDE ===
# Generated function to unroll the ms, knl, ksl SArrays/tuples
# this is needed for type stability if the knl, ksl arrays are 
# NOT NTuples NOR SArrays, and have different eltypes. Also
# small performance benefit for unrolling and using for loops.
# The first argument tells if one of the others is a TPS (is_tps): the generator runs in the world of its definition, which
# does not have the methods (nor the promotion rules) of a TPSA package loaded after BeamTracking
normalized_field(ms, knl, ksl, x, y, excluding) =
  normalized_field(TPSAInterface.any_tps(x, y, Tuple(knl)..., Tuple(ksl)...), ms, knl, ksl, x, y, excluding)
@generated function normalized_field(::TPSTrait, ms, knl, ksl, x, y, excluding) where {TPSTrait}
    # Compute the promoted type at compile time
  N = length(ms) # ms will always be StaticArray - Int array of the indicies
  # If anything is a SIMD Vec, make output be that
  simd = nothing
  _process_arg(_t) = (_t <: SIMD.Vec ? (simd = length(_t); eltype(_t)) : _t)
  knltype = knl <: NTuple || knl <: SArray ? _process_arg(eltype(knl)) : promote_type(ntuple(i -> _process_arg(fieldtype(knl, i)), N)...)
  ksltype = ksl <: NTuple || ksl <: SArray ? _process_arg(eltype(ksl)) : promote_type(ntuple(i -> _process_arg(fieldtype(ksl, i)), N)...)
  T = promote_type(_process_arg(x), _process_arg(y), knltype, ksltype)
  R = float_type(T)
  if !isnothing(simd)
    @assert T <: SIMD.ScalarTypes "Something went really wrong! Submit an issue please"
    T = SIMD.Vec{simd, T}
  end
  # With a TPS the type is promoted in the body (here promote_type gave Real, see above)
  argtypes = (x, y, (knl <: NTuple || knl <: SArray ? (eltype(knl),) : fieldtypes(knl))...,
              (ksl <: NTuple || ksl <: SArray ? (eltype(ksl),) : fieldtypes(ksl))...)
  istps = TPSTrait === IsTPS
  istps && (T = :(promote_type($(argtypes...))))
  quote
    add = (ms[$N] != excluding && ms[$N] > 0)
    $(if istps
        # Get output type in a GTPSA-friendly way
        # Needed bc if dynamic descriptor resolution then don't know which 
        # Only by, bx and t are made: the steps below write into them (and so may the caller)
        quote
          by::$T = @FastTPSA vifelse_zero(add, knl[$N])*one(first(knl))*one(first(ksl))*one(x)*one(y)
          bx::$T = @FastTPSA vifelse_zero(add, ksl[$N])*one(first(knl))*one(first(ksl))*one(x)*one(y)
        end
      else
        quote
          on = one($T)
          by::$T = vifelse_zero(add, knl[$N] * on)
          bx::$T = vifelse_zero(add, ksl[$N] * on)
        end
      end
    )
    t = zero(by)
    # Each run of steps from one coefficient to the next multiplies by z (and f by m) and divides
    # by f = (ms[j+1]-1)!/(ms[j]-1)! once at its end, before the coefficient is added (the final
    # steps by (ms[1]-1)!, unless 1; with order 0, ms[1] == 0, the first run carries its
    # f = (ms[2]-1)! to that final division): one division instead of one per step
    f = one($R)

    $([quote
        curknl = $(istps ? :(knl[$j]) : :(knl[$j] * on))
        curksl = $(istps ? :(ksl[$j]) : :(ksl[$j] * on))
        for m in ms[$(j+1)]-1:-1:max(ms[$j], 1)
          @FastTPSA! t  = by * x - bx * y
          @FastTPSA! bx = by * y + bx * x
          by, t = t, by
          f *= m
          if m == ms[$j]
            @FastTPSA! bx /= f
            @FastTPSA! by /= f
            f = one($R)
            @FastTPSA! by += vifelse_zero(ms[$j] != excluding, curknl)
            @FastTPSA! bx += vifelse_zero(ms[$j] != excluding, curksl)
          end
        end
    end for j in N-1:-1:1]...)


    # final recurrence from ms[1] down to 1
    for m in ms[1]-1:-1:1
      @FastTPSA! t  = by * x - bx * y
      @FastTPSA! bx = by * y + bx * x
      by, t = t, by
      f *= m
    end
    if f != one($R)
      @FastTPSA! bx /= f
      @FastTPSA! by /= f
    end

    return bx, by
  end
end
# === END CLAUDE ===