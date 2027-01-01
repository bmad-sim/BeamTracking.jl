"""
mkm_quadrupole!()

This integrator uses Matrix-Kick-Matrix to implement a quadrupole
integrator accurate though second-order in the integration step-size. The vectors
kn and ks contain the normal and skew multipole strengths.

Arguments
—————————
beta_0:   β_0 = (βγ)_0 / √(γ_0^2)
gamsqr_0: γ_0^2 = 1 + (βγ)_0^2
tilde_m:  1 / (βγ)_0  # mc^2 / p0·c
k1:  normal quadrupole strength Kn1 (any sign)
ks1: skew quadrupole strength Ks1, or `nothing` for an upright quadrupole
mm: vector of m values for non-zero multipole coefficients
kn: vector of normal multipole strengths scaled by Bρ0
ks: vector of skew multipole strengths scaled by Bρ0
L: element length
"""
@makekernel fasttpsa=true function mkm_quadrupole!(i, coords::Coords, s, radiation_params, beta_0, gamsqr_0, tilde_m, a, k1, ks1, mm, kn, ks, L)
  other_multipoles = (length(mm) > 1)
  # (map: a batched length is a SIMD Vec, which can't be broadcast with a tuple)
  knl = map(k -> k*L/2, kn)
  ksl = map(k -> k*L/2, ks)
  
  rel_p = 1 + coords.v[i,PZI]
  px = coords.v[i,PXI]
  py = coords.v[i,PYI]
  P_s2 = rel_p*rel_p - px*px - py*py
  good_momenta = (scalar(P_s2) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])

  if !isnothing(coords.q) && other_multipoles
    rotate_spin!(i, coords, a, 0, tilde_m, mm, knl, ksl, 2)
  end

  if !isnothing(radiation_params)
    q, mc2, E_ref = radiation_params
    deterministic_radiation_multipole!(i, coords, q, mc2, E_ref, 0, mm, kn, ks, L / 2)
  end

  if other_multipoles
    multipole_kick!(i, coords, mm, knl, ksl, 2)
  end

  quadrupole_kick!(i, coords, beta_0, gamsqr_0, tilde_m, L / 2)

  if !isnothing(coords.q)
    quadrupole_magnus6!(i, coords, k1, ks1, tilde_m, a, L)
  else
    quadrupole_matrix!(i, coords, k1, ks1, L)
  end

  quadrupole_kick!(i, coords, beta_0, gamsqr_0, tilde_m, L / 2)
  
  if other_multipoles
    multipole_kick!(i, coords, mm, knl, ksl, 2)
  end

  if !isnothing(radiation_params)
    deterministic_radiation_multipole!(i, coords, q, mc2, E_ref, 0, mm, kn, ks, L / 2)
  end

  if !isnothing(coords.q) && other_multipoles
    rotate_spin!(i, coords, a, 0, tilde_m, mm, knl, ksl, 2)
  end
end


"""
quadrupole_matrix!()

Track "matrix part" of quadrupole: the exact solution of
H = (px² + py²)/(2(1 + δ)) + (k1 (x² - y²) - 2 ks1 x y)/2, with z from the path length.

Arguments
—————————
k1:  g / Bρ0 = g / (p0 / q)
         where g and Bρ0 respectively denote the quadrupole gradient
         and (signed) reference magnetic p_over_q_ref. Any sign.
ks1: skew strength Ks1, or `nothing` for an upright quadrupole (the planes are then separate)
s: element length
"""
@makekernel fasttpsa=true function quadrupole_matrix!(i, coords::Coords, k1, ks1, s)
  v = coords.v
  alive = (coords.state[i] == STATE_ALIVE)

  rel_p = 1 + v[i,PZI]
  xp = v[i,PXI] / rel_p  # x'
  yp = v[i,PYI] / rel_p  # y'

  if isnothing(ks1)
    arg = k1*s*s/rel_p

    # From half angles, so that cos - 1 and cosh - 1 stay accurate for short steps (a cosine
    # rounded near 1 is a systematic error in the focusing, the same in every turn).
    # sincos_quaternion_pm(x) gives (sin(√x)/√x, cos(√x)) of x and -x: the x plane (argument
    # arg) and the y plane (-arg) of a focusing or defocusing magnet
    sinecu4, cosine4, shinecu4, coshine4 = sincos_quaternion_pm(arg/4)
    sx  = sinecu4*cosine4
    sy  = shinecu4*coshine4
    cxm1 = -arg*sinecu4*sinecu4/2
    cym1 =  arg*shinecu4*shinecu4/2
    cx = 1 + cxm1
    cy = 1 + cym1

    new_px = v[i,PXI] + v[i,PXI] * cxm1 - k1 * v[i,XI] * s * sx
    new_py = v[i,PYI] + v[i,PYI] * cym1 + k1 * v[i,YI] * s * sy
    new_z  = v[i,ZI]  - (s / 4) * (  xp * xp * (1 + sx * cx)
                                      + yp * yp * (1 + sy * cy)
                                      + k1 / rel_p
                                          * ( v[i,XI]*v[i,XI] * (1 - sx * cx)
                                            - v[i,YI]*v[i,YI] * (1 - sy * cy) )
                                    ) + arg * (v[i,XI] * xp * sx * sx
                                    - v[i,YI] * yp * sy * sy) / 2
    new_x  = v[i,XI] + v[i,XI] * cxm1 + xp * s * sx
    new_y  = v[i,YI] + v[i,YI] * cym1 + yp * s * sy
  else
    # A skew or tilted quadrupole, without rotating into its own frame (which would neither be
    # exact for any angle nor analytic at zero strength): with u = (x, y) the force is -K u,
    # K = [k1 -ks1; -ks1 -k1] (px' = -by, py' = bx), and every function of X = K s²/(1 + δ) in
    # the solution is E(q) I + O(q) X, because X² = q I with q = (k1² + ks1²) s⁴/(1 + δ)²
    x = v[i,XI]
    y = v[i,YI]
    px = v[i,PXI]
    py = v[i,PYI]
    s2p = s*s/rel_p
    k2 = k1*k1 + ks1*ks1
    q = k2*s2p*s2p
    # cos√X - 1 and S = sin√X/√X; C = cos√X, S C and S² from them
    cm1_e, cm1_o, sc_e, sc_o = quadrupole_functions(q)
    c_e = 1 + cm1_e
    scc_e = sc_e*c_e + sc_o*cm1_o*q
    scc_o = sc_e*cm1_o + sc_o*c_e
    sc2_e = sc_e*sc_e + sc_o*sc_o*q
    sc2_o = 2*sc_e*sc_o
    # K u, K p and K u' (u' = p/(1 + δ)); X = s2p K and X K = s2p k2 I
    ku_x = k1*x - ks1*y
    ku_y = -ks1*x - k1*y
    kp_x = k1*px - ks1*py
    kp_y = -ks1*px - k1*py
    kup_x = k1*xp - ks1*yp
    kup_y = -ks1*xp - k1*yp

    # u + (C - 1) u + s S u',  p + (C - 1) p - s S K u (the products with s2p computed once)
    cm1_os = cm1_o*s2p
    sc_os = sc_o*s2p
    sc_osk = sc_os*k2
    new_x  = x + cm1_e*x + cm1_os*ku_x + s*(sc_e*xp + sc_os*kup_x)
    new_y  = y + cm1_e*y + cm1_os*ku_y + s*(sc_e*yp + sc_os*kup_y)
    new_px = px + cm1_e*px + cm1_os*kp_x - s*(sc_e*ku_x + sc_osk*x)
    new_py = py + cm1_e*py + cm1_os*kp_y - s*(sc_e*ku_y + sc_osk*y)
    # z - s/4 (u'ᵀ (1 + S C) u' + uᵀ K (1 - S C) u/(1 + δ)) + uᵀ X S² u'/2
    upup = xp*xp + yp*yp
    upkup = xp*kup_x + yp*kup_y
    uku = x*ku_x + y*ku_y
    uu = x*x + y*y
    ukup = x*kup_x + y*kup_y
    uup = x*xp + y*yp
    scc_os = scc_o*s2p
    new_z  = v[i,ZI] - (s / 4) * ( (1 + scc_e)*upup + scc_os*upkup
                                   + ((1 - scc_e)*uku - scc_os*k2*uu) / rel_p
                                 ) + (s2p*sc2_e*ukup + sc2_o*q*uup) / 2
  end

  v[i,PXI] = vifelse(alive, new_px, v[i,PXI])
  v[i,PYI] = vifelse(alive, new_py, v[i,PYI])
  v[i,ZI]  = vifelse(alive, new_z,  v[i,ZI])
  v[i,XI]  = vifelse(alive, new_x,  v[i,XI])
  v[i,YI]  = vifelse(alive, new_y,  v[i,YI])
end 


# 1 in the number type of x, for series coefficients: one(x) for numbers, SIMD vectors and Duals,
# and a number for a TPS (whose products with numbers are cheaper than with constant TPS, and the
# same bitwise)
series_one(x) = series_one(is_tps(x), x)
series_one(::IsNotTPS, x) = one(x)
series_one(::IsTPS, x) = one(TPSAInterface.numtype(x))

"""
    quadrupole_functions(q) -> (cm1_e, cm1_o, s_e, s_o)

For a matrix X with X² = q I: cos√X - 1 = cm1_e I + cm1_o X and sin√X/√X = s_e I + s_o X
(the even and odd parts of the power series in X). They are power series in q, so analytic also
at q = 0: Taylor series in Horner form for |q| < 16 (where `sincos_quaternion` of the eigenvalues
±√q uses its series; the first omitted terms are below 1e-18 of the first ones), else from the
closed forms, which do not cancel there.
"""
@inline function quadrupole_functions(q)
  # (o/n is a constant of the number type of q, a number for a TPS: multiplies, not divisions)
  o = series_one(q)
  # (@FastTPSA: a TPS gets temporaries for the intermediate results, as in the kernels)
  cm1_e = @FastTPSA q*(o/24)*(1 + q*(o/1680)*(1 + q*(o/11880)*(1 + q*(o/43680)*
          (1 + q*(o/116280)*(1 + q*(o/255024))))))
  cm1_o = @FastTPSA -(o/2)*(1 + q*(o/360)*(1 + q*(o/5040)*(1 + q*(o/24024)*
          (1 + q*(o/73440)*(1 + q*(o/175560))))))
  s_e = @FastTPSA 1 + q*(o/120)*(1 + q*(o/3024)*(1 + q*(o/17160)*(1 + q*(o/57120)*
        (1 + q*(o/143640)))))
  s_o = @FastTPSA -(o/6)*(1 + q*(o/840)*(1 + q*(o/7920)*(1 + q*(o/32760)*(1 + q*(o/93024)*
        (1 + q*(o/212520))))))
  small = (abs(q) < 16)
  all(small) && return cm1_e, cm1_o, s_e, s_o
  # (lanes with a small q take the series: the closed forms lose accuracy there)
  lam = sqrt(vifelse(small, 16*one(q), q))
  s_p, c_p = sincos_quaternion(lam)   # sin(√λ)/√λ, cos(√λ)
  s_m, c_m = sincos_quaternion(-lam)  # sinh(√λ)/√λ, cosh(√λ)
  return (vifelse(small, cm1_e, (c_p + c_m)/2 - 1), vifelse(small, cm1_o, (c_p - c_m)/(2*lam)),
          vifelse(small, s_e, (s_p + s_m)/2), vifelse(small, s_o, (s_p - s_m)/(2*lam)))
end


"""
quadrupole_kick!()

Track "remaining part" of quadrupole —— a position kick.

### Note re implementation:
A common factor that appears in the expressions for `zf.x` and `zf.y`
originally included a factor with the generic form ``1 - \\sqrt{1 - A}``,
which suffers a loss of precision when ``|A| \\ll 1``. To combat that
problem, we rewrite it in the form ``A / (1 + \\sqrt{1-A})``---more
complicated, yes, but far more accurate.

Arguments
—————————
beta_0:   β_0 = (βγ)_0 / √(γ_0^2)
gamsqr_0: γ_0^2 = 1 + (βγ)_0^2 (not used: 1/γ_0^2 = tilde_m^2 β_0^2)
tilde_m:  1 / (βγ)_0  # mc^2 / p0·c
s: element length
"""
@makekernel function quadrupole_kick!(i, coords::Coords, beta_0, gamsqr_0, tilde_m, s)
  v = coords.v

  @FastTPSA begin
    P      = 1 + v[i,PZI]             # [scaled] total momentum, P/P0 = 1 + δ
    PtSqr  = v[i,PXI]*v[i,PXI] + v[i,PYI]*v[i,PYI]  # (transverse momentum)^2, P⟂^2 = (Px^2 + Py^2) / P0^2
    Ps2    = P*P - PtSqr        
  end
  good_momenta = (scalar(Ps2) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
  # (a = b, then @FastTPSA! a = ...: a TPS is written into that of b, see exact_drift!)
  Ps = Ps2
  @FastTPSA! Ps = sqrt(vifelse_one(good_momenta, Ps2)) # longitudinal momentum,   Ps   = √[(1 + δ)^2 - P⟂^2]
  alive = (coords.state[i] == STATE_ALIVE)

  @FastTPSA begin
    dxy = s * PtSqr / (P * Ps * (P + Ps))  # (common to x and y)
    new_x = v[i,XI] + v[i,PXI] * dxy
  end
  new_y = dxy
  @FastTPSA! new_y = v[i,YI] + v[i,PYI] * dxy
  # (1/γ_0^2 = tilde_m^2 β_0^2: multiplies, not a division)
  new_z = P
  @FastTPSA! new_z = v[i,ZI] - s * (P * (PtSqr - v[i,PZI] * (2 + v[i,PZI]) * (tilde_m*tilde_m*beta_0*beta_0))
                                / ( beta_0 * sqrt(P*P + tilde_m*tilde_m) * Ps
                                    * (beta_0 * sqrt(P*P + tilde_m*tilde_m) + Ps)
                                  )
                            - PtSqr / (2 * P*P))
  v[i,XI] = vifelse(alive, new_x, v[i,XI])
  v[i,YI] = vifelse(alive, new_y, v[i,YI])
  v[i,ZI] = vifelse(alive, new_z, v[i,ZI])
end 


# There seems to be a bug with FastTPSA temps not being released
# k1, ks1 as in quadrupole_matrix!. The field enters as by = k1 x - ks1 y, bx = ks1 x + k1 y
# (k1 x and k1 y for an upright quadrupole)
@inline @generated function quadrupole_magnus6!(i, coords::Coords{<:Any,V}, k1, ks1, tilde_m, a, L) where {V}
  T = base_type(eltype(V))
  coeff = sqrt(15)/10
  if T == Float16 || T == Float32
    coeff = T(coeff)
  end
  if ks1 <: Nothing
    field = quote
      k1_chi = -k1*chi
      k1_g = k1*a*gamma_minus_1/rel_p2

      coeff1_1 = k1_chi/ps_1
      coeff1_2 = k1_chi/ps_2
      coeff1_3 = k1_chi/ps_3

      coeff2_1 = k1_g*(x_1*py_1 + y_1*px_1)/ps_1
      coeff2_2 = k1_g*(x_2*py_2 + y_2*px_2)/ps_2
      coeff2_3 = k1_g*(x_3*py_3 + y_3*px_3)/ps_3

      a1 = (coeff1_1*y_1 + coeff2_1*px_1, coeff1_1*x_1 + coeff2_1*py_1, coeff2_1*ps_1)
      a2 = (coeff1_2*y_2 + coeff2_2*px_2, coeff1_2*x_2 + coeff2_2*py_2, coeff2_2*ps_2)
      a3 = (coeff1_3*y_3 + coeff2_3*px_3, coeff1_3*x_3 + coeff2_3*py_3, coeff2_3*ps_3)
    end
  else
    field = quote
      g = a*gamma_minus_1/rel_p2

      by_1 = k1*x_1 - ks1*y_1
      by_2 = k1*x_2 - ks1*y_2
      by_3 = k1*x_3 - ks1*y_3
      bx_1 = ks1*x_1 + k1*y_1
      bx_2 = ks1*x_2 + k1*y_2
      bx_3 = ks1*x_3 + k1*y_3

      coeff1_1 = -chi/ps_1
      coeff1_2 = -chi/ps_2
      coeff1_3 = -chi/ps_3

      coeff2_1 = g*(by_1*py_1 + bx_1*px_1)/ps_1
      coeff2_2 = g*(by_2*py_2 + bx_2*px_2)/ps_2
      coeff2_3 = g*(by_3*py_3 + bx_3*px_3)/ps_3

      a1 = (coeff1_1*bx_1 + coeff2_1*px_1, coeff1_1*by_1 + coeff2_1*py_1, coeff2_1*ps_1)
      a2 = (coeff1_2*bx_2 + coeff2_2*px_2, coeff1_2*by_2 + coeff2_2*py_2, coeff2_2*ps_2)
      a3 = (coeff1_3*bx_3 + coeff2_3*px_3, coeff1_3*by_3 + coeff2_3*py_3, coeff2_3*ps_3)
    end
  end
  body = quote
    v = coords.v
    q = coords.q

    rel_p = 1 + v[i,PZI]
    rel_p2 = rel_p*rel_p

    eta = $coeff*L

    quadrupole_matrix!(i, coords, k1, ks1, L/2 - eta)

    x_1  = v[i,XI]
    px_1 = v[i,PXI]
    y_1  = v[i,YI]
    py_1 = v[i,PYI]

    ps_1_2 = rel_p2 - px_1*px_1 - py_1*py_1
    good_momenta = (scalar(ps_1_2) > 0)
    alive_at_start = (coords.state[i] == STATE_ALIVE)
    coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    ps_1_1 = one(ps_1_2)
    ps_1 = sqrt(vifelse(good_momenta, ps_1_2, ps_1_1))

    quadrupole_matrix!(i, coords, k1, ks1, eta)

    x_2  = v[i,XI]
    px_2 = v[i,PXI]
    y_2  = v[i,YI]
    py_2 = v[i,PYI]

    ps_2_2 = rel_p2 - px_2*px_2 - py_2*py_2
    good_momenta = (scalar(ps_2_2) > 0)
    alive_at_start = (coords.state[i] == STATE_ALIVE)
    coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    ps_2_1 = one(ps_2_2)
    ps_2 = sqrt(vifelse(good_momenta, ps_2_2, ps_2_1))

    quadrupole_matrix!(i, coords, k1, ks1, eta)

    x_3  = v[i,XI]
    px_3 = v[i,PXI]
    y_3  = v[i,YI]
    py_3 = v[i,PYI]

    ps_3_2 = rel_p2 - px_3*px_3 - py_3*py_3
    good_momenta = (scalar(ps_3_2) > 0)
    alive_at_start = (coords.state[i] == STATE_ALIVE)
    coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    ps_3_1 = one(ps_3_2)
    ps_3 = sqrt(vifelse(good_momenta, ps_3_2, ps_3_1))

    quadrupole_matrix!(i, coords, k1, ks1, L/2 - eta)

    beta_gamma = rel_p/tilde_m
    beta_gamma2 = beta_gamma*beta_gamma
    gamma_minus_1 = beta_gamma2/(1 + sqrt(1 + beta_gamma2))
    gamma = gamma_minus_1 + 1
    chi = 1 + a*gamma

    $field

    # (L and eta are SIMD Vecs with batched lengths, which can't be broadcast with tuples; and
    # the body of a generated function can't have closures)
    alpha1 = (L*a2[1], L*a2[2], L*a2[3])
    f2 = 10*eta/3
    d2 = a3 .- a1
    alpha2 = (f2*d2[1], f2*d2[2], f2*d2[3])
    f3 = 10*L/3
    d3 = a3 .- (2 .* a2) .+ a1
    alpha3 = (f3*d3[1], f3*d3[2], f3*d3[3])

    c1 = cross(alpha1, alpha2)
    c2 = cross(alpha1, (2 .* alpha3) .+ c1) ./ (-60)

    omega = alpha1 .+ (alpha3 ./ 12) .+ (cross((-20 .* alpha1) .- alpha3 .+ c1, alpha2 .+ c2) ./ 240)

    q1 = expq(omega, alive)
    q2 = quat_mul(q1, q[i,Q0], q[i,QX], q[i,QY], q[i,QZ])
    q[i,Q0], q[i,QX], q[i,QY], q[i,QZ] = q2
    return
  end
  return :(@inbounds $body) # not inlined, so its own @inbounds (see _check_lane)
end


function cross(v1, v2)
  @inbounds begin
    a1, b1, c1 = v1
    a2, b2, c2 = v2
    o1 = b1*c2 - b2*c1
    o2 = c1*a2 - c2*a1
    o3 = a1*b2 - a2*b1
  end
  return (o1, o2, o3)
end