@inline function body(tm::SolenoidKick, kc, bunch, ele)
  L = ele.universalparams.L
  p_over_q_ref = ele.ref.p_over_q_ref
  isnothing(ele.emultipoleparams) || error("SolenoidKick is not compatible with elements containing EMultipoleParams. For an electric dipole, try Exact instead")
  isnothing(ele.bendparams) || error("SolenoidKick is not compatible with elements containing BendParams. Try BendKick instead")
  isnothing(ele.mapparams) || error("SolenoidKick is not compatible with elements containing MapParams. Try Exact instead")
  isnothing(ele.patchparams) || error("SolenoidKick is not compatible with elements containing PatchParams. Try Exact instead")
  isnothing(ele.fourpotentialparams) || error("SolenoidKick is not compatible with elements containing FourPotentialParams. Try Implicit instead")
  isnothing(ele.emfieldparams) || error("SolenoidKick is not compatible with elements containing EMFieldParams. Try RK4 instead")
  L != 0 || error("SolenoidKick is not compatible with zero length elements. Try Exact instead")

  tilde_m, gamsqr_0, beta_0 = drift_params(ele)

  if isnothing(ele.bmultipoleparams) && isnothing(ele.rfparams)
    # Pure drift, use order 2 (exact solution)
    tm_new = @set tm.order = 2
    params = (beta_0, gamsqr_0, tilde_m)
    return push(kc, integration_launcher(BeamTracking.exact_drift!, params, nothing, tm_new, ele.universalparams))
  end

  q = chargeof(bunch.species)
  mc2 = massof(bunch.species)
  a = gyromagnetic_anomaly(bunch.species)
  E_ref = mc2/tilde_m/beta_0
  radiation_params = ele.universalparams.rad_damping ? (q, mc2, E_ref) : nothing

  if !isnothing(ele.rfparams)
    omega = rf_omega_calc(ele.rfparams, ele.beamlineparams, ele.ref)
    # The kick is sin(phi0 + omega*dt) = cos(rf_phi0_calc + omega*dt), dt the arrival time after
    # the reference particle, as in SaganCavity (-3pi/2 = pi/2 mod 2pi makes phi0 exactly 0 for
    # AboveTransition, rfparams.phi0 = 0 and a negative species_ref, e.g. ESR, whose results so
    # stayed bitwise; the other zero crossings give -pi or -2pi). Its sine and cosine are computed
    # here, in Float64 also for Float32 coordinates, unless phi0 is time dependent (cavity_kick!)
    phi0 = rf_phi0_calc(ele.rfparams, ele.ref.species_ref) - 3pi/2
    sin_phi0, cos_phi0 = sin(phi0), cos(phi0)
    # RF phase is locked to the reference species: slip is the extra time per length the Bunch 
    # reference particle takes over the reference species particle (0 if same species)
    slip = 1/R_to_v(bunch.species, p_over_q_ref) - 1/R_to_v(ele.ref.species_ref, ele.ref.field_scale*p_over_q_ref)
    E0_normalized = ele.rfparams.voltage/L/p_over_q_ref
  end

  if isnothing(ele.bmultipoleparams)
    # Cavity with no BMultipoles
    params = (radiation_params, beta_0, gamsqr_0, tilde_m, a, omega, sin_phi0, cos_phi0, slip,
              E0_normalized, nothing, SA[], SA[], SA[])
    return push(kc, integration_launcher(BeamTracking.cavity!, params, nothing, tm, ele.universalparams))
  end

  mm = ele.bmultipoleparams.order
  kn, ks = strengths(ele)
  Ksol = first(mm) == 0 ? kn[1] : nothing
  photon_params = isprimitivetype(eltype(bunch.coords.v)) && ele.universalparams.rad_fluctuations ? (get_backend(bunch.coords.v), q, mc2, E_ref, 0, nothing, nothing, mm, kn, ks) : nothing
  
  if isnothing(ele.rfparams)
    # Just BMultipoles (not a cavity)
    if isnothing(Ksol)
      # sks_multipole! takes the first multipole to be the solenoid: prepend a zero solenoid component
      # (time dependent or prepared strengths are of a type a zero is not: then they become a tuple)
      if eltype(kn) <: Union{TimeDependentParam,PreParameter}
        params = (radiation_params, beta_0, gamsqr_0, tilde_m, a, 0, pushfirst(mm, 0), (0, Tuple(kn)...), (0, Tuple(ks)...))
      else
        params = (radiation_params, beta_0, gamsqr_0, tilde_m, a, zero(kn[1]), pushfirst(mm, 0), pushfirst(kn, zero(kn[1])), pushfirst(ks, zero(ks[1])))
      end
      return push(kc, integration_launcher(BeamTracking.sks_multipole!, params, photon_params, tm, ele.universalparams))
    else
      # Pure solenoid, use order 2 (exact solution). Not with radiation, which is applied in the
      # integrator steps, so the order sets how accurately it is integrated
      tm_new = (length(mm) == 1 && isnothing(radiation_params) && isnothing(photon_params)) ? (@set tm.order = 2) : tm
      params = (radiation_params, beta_0, gamsqr_0, tilde_m, a, Ksol, mm, kn, ks)
      return push(kc, integration_launcher(BeamTracking.sks_multipole!, params, photon_params, tm_new, ele.universalparams))
    end
  else
    # Cavity with BMultipoles
    if isnothing(Ksol)
      params = (radiation_params, beta_0, gamsqr_0, tilde_m, a, omega, sin_phi0, cos_phi0, slip,
                E0_normalized, nothing, mm, kn, ks)
    else
      params = (radiation_params, beta_0, gamsqr_0, tilde_m, a, omega, sin_phi0, cos_phi0, slip,
                E0_normalized, Ksol, mm, kn, ks)
    end
    return push(kc, integration_launcher(BeamTracking.cavity!, params, photon_params, tm, ele.universalparams))
  end
end