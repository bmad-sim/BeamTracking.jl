# Ksol: the solenoid strength, or nothing for a drift. sin_phi0, cos_phi0: sine and cosine of the
# RF phase at the arrival of the reference species particle (see cavity_kick!)
@inline function cavity!(i, coords::Coords, s, radiation_params, beta_0, gamsqr_0, tilde_m, a,
                         omega, sin_phi0, cos_phi0, slip, E0_normalized, Ksol, mm, kn, ks, L)
  @inbounds begin @FastGTPSA begin
    sol = !isnothing(Ksol)
    multipoles = (length(mm) > 0)
    if sol
      exact_solenoid!(i, coords, Ksol, beta_0, gamsqr_0, tilde_m, a, L / 2)
    else
      exact_drift!(i, coords, s, beta_0, gamsqr_0, tilde_m, L / 2)
    end

    if !isnothing(radiation_params) && multipoles
      q, mc2, E_ref = radiation_params
      deterministic_radiation_multipole!(i, coords, q, mc2, E_ref, 0, mm, kn, ks, L / 2)
    end

    if multipoles
      # (map: a batched length is a SIMD Vec, which can't be broadcast with a tuple)
      knl = map(k -> k*L/2, kn)
      ksl = map(k -> k*L/2, ks)
      multipole_kick!(i, coords, mm, knl, ksl, -1)
    end

    # Arrival time of the Bunch reference particle after the reference species particle at the kick
    t_ref_s = (s + L / 2)*slip

    if isnothing(coords.q)
      cavity_kick!(i, coords, beta_0, tilde_m, omega, sin_phi0, cos_phi0, t_ref_s, E0_normalized, L)
    else
      cavity_kick!(i, coords, beta_0, tilde_m, omega, sin_phi0, cos_phi0, t_ref_s, E0_normalized,
                   L / 2)
      rotate_spin_cavity!(i, coords, a, beta_0, tilde_m, omega, sin_phi0, cos_phi0, t_ref_s,
                          E0_normalized, mm, kn, ks, L)
      cavity_kick!(i, coords, beta_0, tilde_m, omega, sin_phi0, cos_phi0, t_ref_s, E0_normalized,
                   L / 2)
    end

    if multipoles
      multipole_kick!(i, coords, mm, knl, ksl, -1)
    end

    if !isnothing(radiation_params) && multipoles
      deterministic_radiation_multipole!(i, coords, q, mc2, E_ref, 0, mm, kn, ks, L / 2)
    end

    if sol
      exact_solenoid!(i, coords, Ksol, beta_0, gamsqr_0, tilde_m, a, L / 2)
    else
      exact_drift!(i, coords, s, beta_0, gamsqr_0, tilde_m, L / 2)
    end
  end end
  return nothing
end


"""
Converts the longitudinal coordinates from (z, pz) to (τ, pτ) where
τ = c(t_ref - t) and pτ = (E - E_ref)/pc_ref. Making this well-conditioned is
nontrivial and this implementation still may not be optimal.
"""
@makekernel fastgtpsa=true function bmad_to_mad!(i, coords::Coords, beta_0, tilde_m, phi)
  v = coords.v
  pz = v[i,PZI]
  
  rel_p = 1 + pz
  y = beta_0*(2*pz + pz*pz)
  good = (scalar(beta_0*y) > -1)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  y_1 = one(y)
  x = 1 + beta_0*y

  ptau = y/(1 + sqrt(vifelse(good, x, y_1))) + phi
  beta = rel_p/sqrt(rel_p*rel_p + tilde_m*tilde_m)
  tau = v[i,ZI]/beta

  v[i,ZI]  = vifelse(alive, tau, v[i,ZI])
  v[i,PZI] = vifelse(alive, ptau, v[i,PZI])
end


"""
Converts the longitudinal coordinates from (τ, pτ) to (z, pz) where
τ = c(t_ref - t) and pτ = (E - E_ref)/pc_ref. Making this well-conditioned is
nontrivial and this implementation still may not be optimal.
"""
@makekernel fastgtpsa=true function mad_to_bmad!(i, coords::Coords, beta_0, tilde_m, phi)
  v = coords.v
  ptau = v[i,PZI]

  y = ptau*2/beta_0 + ptau*ptau - phi*2/beta_0 + phi*phi - 2*ptau*phi
  good = (scalar(y) > -1)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  y_1 = one(y)
  x = 1 + y

  pz = y/(1 + sqrt(vifelse(good, x, y_1)))
  rel_p = 1 + pz
  beta = rel_p/sqrt(rel_p*rel_p + tilde_m*tilde_m)
  z = v[i,ZI]*beta

  v[i,ZI]  = vifelse(alive, z, v[i,ZI])
  v[i,PZI] = vifelse(alive, pz, v[i,PZI])
end


# The RF phase is phi0 + omega*t, t the arrival time after the reference species particle (t_ref
# that of the Bunch reference particle). sin_phi0 and cos_phi0 are computed when the chain is built
# (in Float64), the kernel adds omega*t (small except with another species) by the angle sum
# formulas: in Float32, sincos(omega*(phi0/omega + t)) had an absolute error of about eps32*|phi0|
# (at a zero crossing with phi0 = 2pi, 65 times the rms rounding error of the kick). A time
# dependent phi0 is evaluated per particle in the type of the coordinates, so in Float32 its sine
# and cosine keep that error
@makekernel fastgtpsa=true function cavity_kick!(i, coords::Coords, beta_0, tilde_m, omega,
                                                  sin_phi0, cos_phi0, t_ref, E0_normalized, L)
  v = coords.v
  alive = (coords.state[i] == STATE_ALIVE)
  bmad_to_mad!(i, coords, beta_0, tilde_m, 0)

  t = t_ref - v[i,ZI]/c_light(eltype(coords.v))
  sin_t, cos_t = sincos(omega*t)
  s = sin_phi0*cos_t + cos_phi0*sin_t
  c = cos_phi0*cos_t - sin_phi0*sin_t
  r2 = v[i,XI]*v[i,XI] + v[i,YI]*v[i,YI]
  denom = omega*tilde_m*tilde_m/(c_light(eltype(coords.v))*c_light(eltype(coords.v)))
  coeff = L*E0_normalized*denom/2*c

  new_px = v[i,PXI] + coeff*v[i,XI]
  new_py = v[i,PYI] + coeff*v[i,YI]
  new_pz = v[i,PZI] + L*E0_normalized/c_light(eltype(coords.v))*(1 + omega*r2*denom/4)*s

  v[i,PXI] = vifelse(alive, new_px, v[i,PXI])
  v[i,PYI] = vifelse(alive, new_py, v[i,PYI])
  v[i,PZI] = vifelse(alive, new_pz, v[i,PZI])
  mad_to_bmad!(i, coords, beta_0, tilde_m, 0)
end


"""
Returns the integrated spin-precession vector for an RF cavity, possibly with
multipoles.
"""
function omega_cavity(i, coords::Coords, a, beta_0, tilde_m, omega, sin_phi0, cos_phi0, t_ref,
                      E0_normalized, mm, kn, ks, L)
  @FastGTPSA begin @inbounds begin
    v = coords.v

    beta_gamma = (1 + v[i,PZI])/tilde_m
    gamma = sqrt(1 + beta_gamma*beta_gamma)
    beta = beta_gamma/gamma
    vel = beta*c_light(eltype(coords.v))
    t = t_ref - v[i,ZI]/vel
    sin_t, cos_t = sincos(omega*t)
    s = sin_phi0*cos_t + cos_phi0*sin_t
    c = cos_phi0*cos_t - sin_phi0*sin_t
    r2 = v[i,XI]*v[i,XI] + v[i,YI]*v[i,YI]
    denom = omega*tilde_m*tilde_m/(c_light(eltype(coords.v))*c_light(eltype(coords.v)))
    coeff = E0_normalized*omega/(2*c_light(eltype(coords.v)))*c

    ex = coeff/beta_0*v[i,XI]
    ey = coeff/beta_0*v[i,YI]
    ez = E0_normalized*(1 + omega*r2*denom/4)*s
    e_vec = (ex, ey, ez)
    bx = -coeff/c_light(eltype(coords.v))*v[i,YI]
    by =  coeff/c_light(eltype(coords.v))*v[i,XI]
    bz = zero(bx)
    b_vec = (bx, by, bz)
    if length(mm) > 0 && mm[1] == 0
      ax = -v[i,YI] * kn[1] / 2
      ay =  v[i,XI] * kn[1] / 2
    else
      ax = bz
      ay = bz
    end

    ox, oy, oz = omega_field(i, coords, a, 0, tilde_m, ax, ay, e_vec, b_vec, Val{false}(), L)
    if length(mm) > 0
      ox1, oy1, oz1 = omega_multipole(i, coords, a, 0, tilde_m, mm, kn, ks, 0, L)
      omega = (ox + ox1, oy + oy1, oz + oz1)
    else
      omega = (ox, oy, oz)
    end
  end end
  return omega
end


"""
Rotates particle i's quaternion in a cavity.
"""
@makekernel fastgtpsa=true function rotate_spin_cavity!(i, coords::Coords, a, beta_0, tilde_m,
                                                         omega, sin_phi0, cos_phi0, t_ref,
                                                         E0_normalized, mm, kn, ks, L)
  q2 = coords.q
  alive = (coords.state[i] == STATE_ALIVE)
  q1 = expq(omega_cavity(i, coords, a, beta_0, tilde_m, omega, sin_phi0, cos_phi0, t_ref,
                         E0_normalized, mm, kn, ks, L), alive)
  q3 = quat_mul(q1, q2[i,Q0], q2[i,QX], q2[i,QY], q2[i,QZ])
  q2[i,Q0], q2[i,QX], q2[i,QY], q2[i,QZ] = q3
end