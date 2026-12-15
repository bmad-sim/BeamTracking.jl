@inline function body(tm::BendKick, kc, bunch, ele)
  L = ele.universalparams.L
  isnothing(ele.emultipoleparams) || error("BendKick is not compatible with elements containing EMultipoleParams. For an electric dipole, try Exact instead")
  isnothing(ele.mapparams) || error("BendKick is not compatible with elements containing MapParams. Try Exact instead")
  isnothing(ele.patchparams) || error("BendKick is not compatible with elements containing PatchParams. Try Exact instead")
  isnothing(ele.fourpotentialparams) || error("BendKick is not compatible with elements containing FourPotentialParams. Try Implicit instead")
  isnothing(ele.rfparams) || error("BendKick is not compatible with elements containing RFParams")
  isnothing(ele.emfieldparams) || error("BendKick is not compatible with elements containing EMFieldParams. Try RK4 instead")
  L != 0 || error("BendKick is not compatible with zero length elements. Try Exact instead")

  tilde_m, gamsqr_0, beta_0 = drift_params(ele)

  if isnothing(ele.bendparams) && isnothing(ele.bmultipoleparams)
    # Pure drift, use order 2 (exact solution)
    tm_new = @set tm.order = 2
    params = (beta_0, gamsqr_0, tilde_m)
    return push(kc, integration_launcher(BeamTracking.exact_drift!, params, nothing, tm_new, ele.universalparams))
  end

  a = gyromagnetic_anomaly(bunch.species)

  if isnothing(ele.bmultipoleparams)
    # Pure bend, use order 2 (exact solution)
    tm_new = @set tm.order = 2
    # In the body frame (rolled by tilt_ref: see alignment)
    g = ele.bendparams.g_ref
    params = (nothing, tilde_m, beta_0, a, g, nothing, nothing, 0, SA[0], SA[0], SA[0], nothing)
    kcall = integration_launcher(BeamTracking.bkb_multipole!, params, nothing, tm_new,
                                 ele.universalparams)
    return push(kc, with_bend_constants(kcall, bunch))
  end

  mm = ele.bmultipoleparams.order
  kn, ks = strengths(ele)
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
    # Straight magnet. A normal dipole (of either sign) is tracked as it is: exact_bend! takes any
    # sign of Kn0. A skew one in the frame of its field ("tilt_ref" from Kn0, Ks0), which is not
    # exact for every angle (sin(π) ≠ 0 would couple the planes of a negative normal dipole) and
    # not analytic at zero field (sqrt, atan2)
    kn0 = has_dipole ? kn[1] : zero(kn[1])
    photon_params = fluctuations ? (get_backend(bunch.coords.v), q, mc2, E_ref, 0, nothing, nothing, mm, kn, ks) : nothing
    if !has_dipole || no_skew_dipole(ele.bmultipoleparams, ks)
      params = (radiation_params, tilde_m, beta_0, a, 0, nothing, nothing, kn0, mm, kn, ks, nothing)
      kcall = integration_launcher(BeamTracking.bkb_multipole!, params, photon_params, tm_new,
                                   ele.universalparams)
      return push(kc, with_bend_constants(kcall, bunch))
    else
      Kn0 = sqrt(kn[1]^2 + ks[1]^2) # In body frame dipole strength
      tilt0 = atan2(ks[1], kn[1])
      w = exactly_zero(tilt0) ? nothing : rot_quaternion(0, 0, tilt0)
      w_inv = exactly_zero(tilt0) ? nothing : inv_rot_quaternion(0, 0, tilt0)
      # Strengths in the dipole frame (rotated by w), rotated as get_strengths does for a tilt
      knr = @. kn*cos(mm*tilt0) + ks*sin(mm*tilt0)
      ksr = @. -kn*sin(mm*tilt0) + ks*cos(mm*tilt0)
      params = (radiation_params, tilde_m, beta_0, a, 0, w, w_inv, Kn0, mm, knr, ksr, nothing)
      kcall = integration_launcher(BeamTracking.bkb_multipole!, params, photon_params, tm_new,
                                   ele.universalparams)
      return push(kc, with_bend_constants(kcall, bunch))
    end
  else
    # In the body frame (rolled by tilt_ref: see alignment), in which the strengths are given
    g = ele.bendparams.g_ref
    !has_dipole || no_skew_dipole(ele.bmultipoleparams, ks) || error("BendKick is not currently compatible in an element with both BendParams and a skew dipole multipole")
    has_dipole && length(mm) == 1 || @warn "Straight multipoles are being used in a curved reference system. Maxwell's equations in free space are not satisfied." maxlog=1
    Kn0 = has_dipole ? kn[1] : zero(kn[1])
    params = (radiation_params, tilde_m, beta_0, a, g, nothing, nothing, Kn0, mm, kn, ks, nothing)
    photon_params = fluctuations ? (get_backend(bunch.coords.v), q, mc2, E_ref, g, nothing, nothing, mm, kn, ks) : nothing
    kcall = integration_launcher(BeamTracking.bkb_multipole!, params, photon_params, tm_new,
                                 ele.universalparams)
    return push(kc, with_bend_constants(kcall, bunch))
  end
end