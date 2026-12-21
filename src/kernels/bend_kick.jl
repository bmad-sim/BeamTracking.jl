"""
bkb_multipole!()

This integrator uses Bend-Kick-Bend to track a beam through
a curved, finite-length multipole magnet. The method is
accurate through second order in the step size. The vectors
kn and ks contain the normal and skew multipole strengths,
starting with the quadrupole component.

Arguments
—————————
- 'tilde_m'  -- mc2/p0c
- 'beta_0'   -- p0c/E0
- 'theta'    -- 'g' * 'L'
- 'g'        -- curvature
- 'w'        -- rotation matrix into curvature/field plane
- 'w_inv'    -- rotation matrix out of curvature/field plane
- 'k0'       -- dipole strength
- 'mm'       -- order of multipoles
- 'kn'       -- normal multipole strengths 
- 'ks'       -- skew multipole strengths 
- 'bc'       -- `exact_bend_constants(g*L, g, L)` computed once per element, or nothing
- 'L'        -- length
"""
@makekernel fasttpsa=true function bkb_multipole!(i, coords::Coords, s, radiation_params, tilde_m,
                                                   beta_0, a, g, w, w_inv, k0, mm, kn, ks, bc, L)
  other_multipoles = (length(mm) > 1)
  # (map: a batched length is a SIMD Vec, which can't be broadcast with a tuple)
  knl = map(k -> k*L/2, kn)
  ksl = map(k -> k*L/2, ks)

  rel_p = 1 + coords.v[i,PZI]
  px = coords.v[i,PXI]
  py = coords.v[i,PYI]
  P_s2 = rel_p*rel_p - px*px - py*py
  good_momenta = (cmpval(P_s2) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])

  if !isnothing(w)
    rotation!(i, coords, w, 0)
  end

  if !isnothing(coords.q) && other_multipoles
    rotate_spin!(i, coords, a, g, tilde_m, mm, kn, ks, 1, L / 2)
  end

  if !isnothing(radiation_params)
    q, mc2, E_ref = radiation_params
    deterministic_radiation_multipole!(i, coords, q, mc2, E_ref, g, mm, kn, ks, L / 2)
  end

  if other_multipoles
    multipole_kick!(i, coords, mm, knl, ksl, 1)
  end

  theta = g*L
  exact_bend!(i, coords, theta, g, k0, tilde_m, beta_0, a, L,
              isnothing(bc) ? @inline(exact_bend_constants(theta, g, L)) : bc)

  if other_multipoles
    multipole_kick!(i, coords, mm, knl, ksl, 1)
  end

  if !isnothing(radiation_params)
    deterministic_radiation_multipole!(i, coords, q, mc2, E_ref, g, mm, kn, ks, L / 2)
  end

  if !isnothing(coords.q) && other_multipoles
    rotate_spin!(i, coords, a, g, tilde_m, mm, kn, ks, 1, L / 2)
  end

  if !isnothing(w_inv)
    rotation!(i, coords, w_inv, 0)
  end
end 

"""
    exact_bend_constants(theta, g, L)

The quantities of `exact_bend!` that depend only on the step (`theta = g*L`), the same for every
particle: computed once per element by the Beamlines extension (with the order 2 integrator and
parameters that are numbers), in the coordinates' type, so that they are the same as those
computed by each particle. Where each particle computes them it is inlined at the call (out of
line, the call returning them through memory made an order 4 bend ~10% slower on the CPU).
"""
function exact_bend_constants(theta, g, L)
  @FastTPSA begin
    sinc_theta = sincu(theta)
    cosc_theta = one_cos_norm(theta)
    sin_theta = theta*sinc_theta
    cos_theta = 1 - theta*theta*cosc_theta
    sgn = sign(cmpval(L))
    Ls = L*sinc_theta
    alpha0 = Ls*(2*sin_theta - g*Ls)
    xi0 = L*L*g*cosc_theta
    one_sinc_half_theta = one_sincu(theta/2)
    chord0 = sgn*L*(1 - one_sinc_half_theta)
    sin_t4, cos_t4 = sincos_s(theta/4)
  end
  return sinc_theta, sin_theta, cos_theta, sgn, Ls, alpha0, xi0, one_sinc_half_theta, chord0,
         sin_t4, cos_t4
end

"""
    exact_bend!(i, coords::Coords, theta, g, Kn0, tilde_m, beta_0, a, L[, bc])

Tracks a particle through a sector bend via exact tracking.

#Arguments
- 'theta'    -- 'g' * 'L'
- 'g'        -- curvature
- 'Kn0'      -- normalized dipole field
- 'tilde_m'  -- mc2/p0c
- 'beta_0'   -- p0c/E0
- 'a'        -- anomalous gyromagnetic ratio
- 'L'        -- length
- 'bc'       -- `exact_bend_constants(theta, g, L)`
"""
@makekernel fasttpsa=true function exact_bend!(i, coords::Coords, theta, g, Kn0, tilde_m, beta_0,
                                                a, L, bc=@inline(exact_bend_constants(theta, g, L)))
  v = coords.v
  px_0 = v[i,PXI]
  py_0 = v[i,PYI]
  rel_p = 1 + v[i,PZI]
  rel_p2 = rel_p*rel_p

  pt2 = rel_p2 - v[i,PYI]*v[i,PYI]
  good_momenta = (cmpval(pt2) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  pt2_1 = one(pt2)
  pt = sqrt(vifelse(good_momenta, pt2, pt2_1))
  # Divisions are the most costly arithmetic: 1/pt, 1/gp_safe once each. Not in arg, xi1, dxi1 and
  # by sinc_thetap: the rounding of 1/pt (of the same pt in every bend) would add up in px, that of
  # 1/((nasty_sqrt + cplus)*(1 + cos_theta)) (about 1/4 in every bend) in x, that of 1/sinc_thetap
  # (about the same in identical bends) in y (Float32 ESR, 2 turns: rms errors of px and x +23%,
  # +35%; a ring of 100 identical bends, 300 turns: y, py +5-8%)
  inv_pt = inv(pt)

  arg = v[i,PXI] / pt
  abs_arg = abs(arg)
  arg_1 = one(arg)
  arg_0 = zero(arg)
  good_arg = (cmpval(abs_arg) < cmpval(arg_1))
  coords.state[i] = vifelse(!good_arg & alive, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)

  arg_s = vifelse(good_arg, arg, arg_0)
  asin_arg = asin_s(arg_s)
  phi1 = theta + asin_arg
  gp = Kn0*inv_pt
  h = 1 + g*v[i,XI] 
  splus, cplus = sincos_s(phi1)
  sinc_theta, sin_theta, cos_theta, sgn, Ls, alpha0, xi0, one_sinc_half_theta, chord0, sin_t4,
    cos_t4 = bc
  alpha_helper = h*L*sinc_theta
  alpha = alpha_helper*(2*splus - gp*alpha_helper)

  cond = cplus*cplus + gp*alpha
  good_cond = (cmpval(cond) > 0)
  coords.state[i] = vifelse(!good_cond & alive, STATE_LOST, coords.state[i]) # particle does not intersect the exit face
  alive = (coords.state[i] == STATE_ALIVE)
  cond_1 = one(cond)
  nasty_sqrt = sqrt(vifelse(good_cond, cond, cond_1))

  gp_0 = zero(gp)
  abs_gp = abs(gp)
  good_gp = (cmpval(abs_gp) > cmpval(gp_0))
  gp_1 = one(gp)
  gp_safe = vifelse(good_gp, gp, gp_1)
  inv_gp = inv(gp_safe)
  pos_cplus = (cmpval(cplus) > 0)
  xi1 = alpha/(nasty_sqrt + cplus)
  xi2 = (nasty_sqrt - cplus)*inv_gp
  xi = vifelse(!good_gp | pos_cplus, xi1, xi2)

  # x = x*cos_theta - xi0 + xi and px = pt*sin(phi1 - thetap) without the cancellations of size
  # L*theta and theta, with the reference particle's xi0 = L^2*g*cosc_theta, alpha0 and cond0 = 1:
  # sin(phi1) - sin_theta and cos(phi1) - cos_theta from sin(asin_arg) = arg and 1 - cos(asin_arg)
  # = arg^2/(1 + sqrt(1 - arg^2)), gp - g = (Kn0 - g + g*(1 - pt))/pt, and with these alpha -
  # alpha0, cond - 1, xi1 - xi0 and xi2 - xi0 (1 - cos_theta = g*xi0)
  one_cos_asin = arg_s*arg_s/(1 + sqrt(1 - arg_s*arg_s))
  dsplus = cos_theta*arg_s - sin_theta*one_cos_asin
  dcplus = -sin_theta*arg_s - cos_theta*one_cos_asin
  dgp = (Kn0 - g + g*(py_0*py_0 - v[i,PZI]*(2 + v[i,PZI]))/(1 + pt))*inv_pt
  dalpha = 2*Ls*(dsplus + g*v[i,XI]*splus) - Ls*Ls*(dgp*h*h + g*g*v[i,XI]*(1 + h))
  dcond = dcplus*(cplus + cos_theta) + dgp*alpha + g*dalpha
  dsqrt = dcond/(nasty_sqrt + 1)
  dxi1 = (dalpha*(1 + cos_theta) - alpha0*(dsqrt + dcplus))/((nasty_sqrt + cplus)*(1 + cos_theta))
  dxi2 = (dsqrt - dcplus - dgp*xi0)*inv_gp
  dxi = vifelse(!good_gp | pos_cplus, dxi1, dxi2)

  # phi1 - thetap = 2*sgn*(atan2(xi, negative_Lcv) - atan2(xi0, sgn*Ls)) - asin_arg, where
  # sgn*atan2(xi0, sgn*Ls) = theta/2, with the difference of the two angles as one atan2. At
  # L = 0 both of its arguments are zeros, the second +0 also for L = -0 (atan2(±0, -0) = ±pi):
  # dphi = -asin_arg
  negative_Lcv = sgn*(Ls + v[i,XI]*sin_theta)
  dphi = 2*atan2_s(Ls*dxi - v[i,XI]*sin_theta*xi0,
                   vifelse(cmpval(sgn) == 0, zero(Ls), Ls*(Ls + v[i,XI]*sin_theta) + xi*xi0)) - asin_arg
  thetap = phi1 - dphi
  chord = sqrt(negative_Lcv*negative_Lcv + xi*xi)
  one_sinc_thetap = one_sincu(thetap/2)
  sinc_thetap = 1 - one_sinc_thetap

  # z = z - rel_p*Lp/pt + L*rel_p/b0E (b0E = beta_0*E/P0c, beta/beta_0 = rel_p/b0E) without the
  # cancellation of its two terms of size L, which loses ~eps*L (ESR: 2e-6 m per bend in Float32):
  # with the chord |L|*sincu(theta/2) and xi0 = L^2*g*cosc_theta of the reference curve,
  # Lp - L = (sgn*(chord - chord0) + L*(sincu(theta/2) - sincu(thetap/2)))/sincu(thetap/2), and
  # b0E^2 - pt^2 = py^2 - pz*(2 + pz)/gamma_0^2, 1/gamma_0^2 = tilde_m^2*beta_0^2.
  # At L = 0 chord, chord0 and the numerator of dchord are 0, and 1 - sgn*sgn = 1
  dchord = (v[i,XI]*sin_theta*(2*Ls + v[i,XI]*sin_theta) + dxi*(xi + xi0))/
           (chord + chord0 + (1 - sgn*sgn))
  # sincu(a) - sincu(b), a = theta/2, b = thetap/2 = a + d, without the cancellation of its terms
  # of size a^2 (strong bends): d/b*(sincu(a) - cos(c)*sincu(d/2)), c = a + d/2, with sincu =
  # 1 - one_sincu, cos(c) = 1 - 2*sin(c/2)^2 and sin(c/2) = sin(theta/4 + d/4). For |d| >= |b|
  # (d/b large, |a| <= 2|d|) the difference itself
  d = (asin_arg - dphi)/2
  b = thetap/2
  good_b = (abs(cmpval(d)) < abs(cmpval(b)))
  sin_d4, cos_d4 = sincos_s(d/4)
  sin_c2 = sin_t4*cos_d4 + cos_t4*sin_d4
  one_sinc_d2 = one_sincu(d/2)
  dsinc = d/vifelse(good_b, b, one(b))*(one_sinc_d2 - one_sinc_half_theta +
          2*(1 - one_sinc_d2)*sin_c2*sin_c2)
  dsinc = vifelse(good_b, dsinc, one_sinc_thetap - one_sinc_half_theta)
  dLp = (sgn*dchord + L*dsinc)/sinc_thetap
  # The path length Lp = sgn*chord/sinc_thetap as L + dLp: the quotient is off by a few ulps of L
  # on the reference curve, the same in identical bends, whose spin rotations (by Lp*Kn0/pt times
  # 1 + a*gamma relative to the frame) add it up (ESR Float32: 1e-5 rad per turn, 352 arc bends)
  Lp = L + dLp
  b0E = beta_0*sqrt(rel_p2 + tilde_m*tilde_m)
  b0E2_pt2 = py_0*py_0 - v[i,PZI]*(2 + v[i,PZI])*tilde_m*tilde_m*beta_0*beta_0

  new_x = v[i,XI]*cos_theta + dxi
  new_px = vifelse(cmpval(sgn) == 0, px_0, pt*sin_s(dphi))  # (L = 0: dphi = -asin_arg from atan2(0, 0))
  new_y = v[i,YI] + v[i,PYI]*Lp*inv_pt
  new_z = v[i,ZI] - rel_p*(dLp + L*b0E2_pt2/(b0E*(b0E + pt)))*inv_pt
  v[i,XI]  = vifelse(alive, new_x,  v[i,XI])
  v[i,PXI] = vifelse(alive, new_px, v[i,PXI])
  v[i,YI]  = vifelse(alive, new_y,  v[i,YI])
  v[i,ZI]  = vifelse(alive, new_z,  v[i,ZI])

  if !isnothing(coords.q) && !isnothing(a)
    q = coords.q

    ps2 = pt2 - px_0*px_0
    good_momenta = (cmpval(ps2) > 0)
    alive_at_start = (coords.state[i] == STATE_ALIVE)
    coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    ps2_1 = one(ps2)
    ps = sqrt(vifelse(good_momenta, ps2, ps2_1))

    beta_gamma = rel_p/tilde_m
    beta_gamma2 = beta_gamma*beta_gamma
    gamma_minus_1 = beta_gamma2/(1 + sqrt(1 + beta_gamma2))
    gamma = gamma_minus_1 + 1
    vt_over_rel_p = Lp*inv_pt
    factor = vt_over_rel_p*Kn0
    coeff = a*factor*gamma_minus_1*py_0/rel_p2

    o1 = coeff*px_0
    o2 = coeff*py_0 - a*gamma*factor
    o3 = coeff*ps
    q1 = expq((o1, o2, o3), alive)

    theta_0 = zero(theta - factor)
    angle = vifelse(alive, (theta - factor)/2, theta_0)
    s, c = sincos_s(angle)
    q2 = (c, theta_0, s, theta_0)
    q3 = quat_mul(q2, q1)
    q4 = quat_mul(q3, q[i,Q0], q[i,QX], q[i,QY], q[i,QZ])
    q[i,Q0], q[i,QX], q[i,QY], q[i,QZ] = q4
  end
end


@makekernel function exact_bend_with_rotation!(i, coords::Coords, e1, e2, theta, a, g, Kn0, w, w_inv, tilde_m, beta_0, L)
  if !isnothing(w)
    rotation!(i, coords, w, 0)
  end
  exact_bend!(i, coords, theta, g, Kn0, tilde_m, beta_0, a, L)
  if !isnothing(w_inv)
    rotation!(i, coords, w_inv, 0)
  end
end