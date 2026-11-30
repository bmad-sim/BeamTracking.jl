@inline function fringe_body_fringe(tm::BendKick, kc, bunch, ele)
  L = ele.universalparams.L
  p_over_q_ref = ele.ref.p_over_q_ref
  isnothing(ele.emultipoleparams) || error("BendKick is not compatible with elements containing EMultipoleParams. For an electric dipole, try Exact instead")
  isnothing(ele.mapparams) || error("BendKick is not compatible with elements containing MapParams. Try Exact instead")
  isnothing(ele.patchparams) || error("BendKick is not compatible with elements containing PatchParams. Try Exact instead")
  isnothing(ele.fourpotentialparams) || error("BendKick is not compatible with elements containing FourPotentialParams. Try Implicit instead")
  isnothing(ele.rfparams) || error("BendKick is not compatible with elements containing RFParams")
  isnothing(ele.emfieldparams) || error("BendKick is not compatible with elements containing EMFieldParams. Try RK4 instead")
  L != 0 || error("BendKick is not compatible with zero length elements. Try Exact instead")

  tilde_m, gamsqr_0, beta_0 = drift_params(bunch.species, p_over_q_ref)

  if isnothing(ele.bendparams) && isnothing(ele.bmultipoleparams)
    # Pure drift, use order 2 (exact solution)
    tm_new = @set tm.order = 2
    params = (beta_0, gamsqr_0, tilde_m)
    return push(kc, integration_launcher(BeamTracking.exact_drift!, params, nothing, nothing, tm_new, ele.universalparams))
  end

  a = gyromagnetic_anomaly(bunch.species)

  if isnothing(ele.bmultipoleparams)
    # Pure bend, use order 2 (exact solution)
    tm_new = @set tm.order = 2
    g = ele.bendparams.g_ref
    ntilt = -ele.bendparams.tilt_ref
    w = exactly_zero(ntilt) ? nothing : rot_quaternion(0, 0, ntilt)
    w_inv = exactly_zero(ntilt) ? nothing : inv_rot_quaternion(0, 0, ntilt)
    params = (nothing, tilde_m, beta_0, a, g, w, w_inv, 0, SA[0], SA[0], SA[0])
    return push(kc, integration_launcher(BeamTracking.bkb_multipole!, params, nothing, nothing, tm_new, ele.universalparams))
  end

  mm = ele.bmultipoleparams.order
  kn, ks = get_strengths(ele.bmultipoleparams, L, p_over_q_ref, ele.ref.field_scale)
  first(mm) != 0 || error("BendKick is not compatible with elements with a solenoid field. Try SolenoidKick instead")
  has_dipole = first(mm) == 1

  q = chargeof(bunch.species)
  mc2 = massof(bunch.species)
  E_ref = mc2/tilde_m/beta_0
  radiation_params = ele.universalparams.rad_damping ? (q, mc2, E_ref) : nothing
  fluctuations = isprimitivetype(eltype(bunch.coords.v)) && ele.universalparams.rad_fluctuations
  # Pure bend, use order 2 (exact solution). Not with radiation, which is applied in the
  # integrator steps, so the order sets how accurately it is integrated
  tm_new = (has_dipole && length(mm) == 1 && isnothing(radiation_params) && !fluctuations) ? (@set tm.order = 2) : tm

  if isnothing(ele.bendparams)
    # Straight magnet fringe field model. A normal dipole (of either sign) is tracked as it is:
    # exact_bend! takes any sign of Kn0. A skew one in the frame of its field ("tilt_ref" from
    # Kn0, Ks0), which is not exact for every angle (sin(π) ≠ 0 would couple the planes of a
    # negative normal dipole) and not analytic at zero field (sqrt, atan2)
    kn0 = has_dipole ? kn[1] : zero(kn[1]) # normal/skew strengths for straight magnet fringe calc
    ks0 = has_dipole ? ks[1] : zero(ks[1])
    Kn1::Union{Nothing,eltype(kn)} = nothing
    Ks1::Union{Nothing,eltype(ks)} = nothing
    Kn2::Union{Nothing,eltype(kn)} = nothing
    Ks2::Union{Nothing,eltype(ks)} = nothing
    for j in 1:length(mm)
      if mm[j] == 2
        Kn1 = kn[j]
        Ks1 = ks[j]
      elseif mm[j] == 3
        Kn2 = kn[j]
        Ks2 = ks[j]
      end
    end
    edge_params = (a, tilde_m, nothing, kn0, ks0, Kn1, Ks1, Kn2, Ks2)
    photon_params = fluctuations ? (get_backend(bunch.coords.v), q, mc2, E_ref, 0, nothing, nothing, mm, kn, ks) : nothing
    if !has_dipole || no_skew_dipole(ele.bmultipoleparams, ks)
      params = (radiation_params, tilde_m, beta_0, a, 0, nothing, nothing, kn0, mm, kn, ks)
      return push(kc, integration_launcher(BeamTracking.bkb_multipole!, params, photon_params, edge_params, tm_new, ele.universalparams))
    else
      Kn0 = sqrt(kn[1]^2 + ks[1]^2) # In body frame dipole strength
      tilt0 = atan2(ks[1], kn[1])
      w = exactly_zero(tilt0) ? nothing : rot_quaternion(0, 0, tilt0)
      w_inv = exactly_zero(tilt0) ? nothing : inv_rot_quaternion(0, 0, tilt0)
      # Strengths in the dipole frame (rotated by w), rotated as get_strengths does for a tilt
      knr = @. kn*cos(mm*tilt0) + ks*sin(mm*tilt0)
      ksr = @. -kn*sin(mm*tilt0) + ks*cos(mm*tilt0)
      params = (radiation_params, tilde_m, beta_0, a, 0, w, w_inv, Kn0, mm, knr, ksr)
      return push(kc, integration_launcher(BeamTracking.bkb_multipole!, params, photon_params, edge_params, tm_new, ele.universalparams))
    end
  else
    g = ele.bendparams.g_ref
    ntilt = -ele.bendparams.tilt_ref
    !has_dipole || no_skew_dipole(ele.bmultipoleparams, ks) || error("BendKick is not currently compatible in an element with both BendParams and a skew dipole multipole")
    has_dipole && length(mm) == 1 || @warn "Straight multipoles are being used in a curved reference system. Maxwell's equations in free space are not satisfied." maxlog=1
    Kn0 = has_dipole ? kn[1] : zero(kn[1])
    w = exactly_zero(ntilt) ? nothing : rot_quaternion(0, 0, ntilt)
    w_inv = exactly_zero(ntilt) ? nothing : inv_rot_quaternion(0, 0, ntilt)
    edge_params = (a, tilde_m, beta_0, Kn0, w, w_inv, ele.bendparams.e1, ele.bendparams.e2)
    params = (radiation_params, tilde_m, beta_0, a, g, w, w_inv, Kn0, mm, kn, ks)
    photon_params = fluctuations ? (get_backend(bunch.coords.v), q, mc2, E_ref, g, w, w_inv, mm, kn, ks) : nothing
    return push(kc, integration_launcher(BeamTracking.bkb_multipole!, params, photon_params, edge_params, tm_new, ele.universalparams))
  end
end