@makekernel fastgtpsa=true function elsep_rad!(i, coords::Coords, s, radiation_params, kE, beta_0, tilde_m, w, w_inv, a, L)
  if !isnothing(w)
    rotation!(i, coords, w, 0)
  end

  if !isnothing(radiation_params)
    q, mc2, E_ref = radiation_params
    deterministic_radiation_elsep!(i, coords, beta_0, tilde_m, q, mc2, E_ref, kE, L / 2)
  end

  exact_elsep!(i, coords, kE, beta_0, tilde_m, a, L)

  if !isnothing(radiation_params)
    deterministic_radiation_elsep!(i, coords, beta_0, tilde_m, q, mc2, E_ref, kE, L / 2)
  end

  if !isnothing(w_inv)
    rotation!(i, coords, w_inv, 0)
  end
end


@makekernel fastgtpsa=true function exact_elsep!(i, coords::Coords, kE, beta_0, tilde_m, a, L)
  v = coords.v
  x = v[i,XI]
  px = v[i,PXI]
  px2 = px*px
  py = v[i,PYI]
  py2 = py*py
  ptau_plus_inv_beta_0 = v[i,PZI] + 1/beta_0
  rel_E = ptau_plus_inv_beta_0 + kE*v[i,XI]
  tilde_m2 = tilde_m*tilde_m
  
  ps2 = rel_E*rel_E - tilde_m2 - px2 - py2
  good_momenta = (scalar(ps2) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  ps2_1 = one(ps2)
  ps = sqrt(vifelse(good_momenta, ps2, ps2_1))
  
  arg = kE*L/ps
  sinhcu_arg_half = sinhcu(arg/2)
  sinhcu_arg_half_2 = sinhcu_arg_half*sinhcu_arg_half
  cosh_arg_minus_1_over_kE = kE*L*L/(2*ps2)*sinhcu_arg_half_2
  cosh_arg = 1 + kE*cosh_arg_minus_1_over_kE
  sinh_arg_over_kE = L/ps*sinhcu_arg_half*sqrt(1 + sinhcu_arg_half_2*arg*arg/4)
  sinh_arg = kE*sinh_arg_over_kE

  new_x   = x*cosh_arg + ptau_plus_inv_beta_0*cosh_arg_minus_1_over_kE + px*sinh_arg_over_kE
  new_px  = px*cosh_arg + (x*kE + ptau_plus_inv_beta_0)*sinh_arg
  new_y   = v[i,YI] + L*py/ps
  # tau + L/beta_0 - (x*sinh_arg + E*sinh_arg_over_kE + px*cosh_arg_minus_1_over_kE), E =
  # ptau_plus_inv_beta_0, without the cancellation of L/beta_0 and E*sinh_arg_over_kE (size L):
  # with sinh(arg)/arg = 1 - one_sinhcu(arg), L/beta_0 - E*sinh_arg_over_kE =
  # L*(ps^2 - beta_0^2*E^2)/(beta_0*ps*(ps + beta_0*E)) + E*L/ps*one_sinhcu(arg), and
  # ps^2 - beta_0^2*E^2 = kE*x*(E + rel_E) - px^2 - py^2 + ptau*(ptau + 2/beta_0)/gamma_0^2
  b0E = beta_0*ptau_plus_inv_beta_0
  ps2_b0E2 = kE*x*(ptau_plus_inv_beta_0 + rel_E) - px2 - py2 +
             v[i,PZI]*(v[i,PZI] + 2/beta_0)*tilde_m2*beta_0*beta_0
  new_tau = v[i,ZI] + L*ps2_b0E2/(beta_0*ps*(ps + b0E)) +
            ptau_plus_inv_beta_0*L/ps*one_sinhcu(arg) - (x*sinh_arg + px*cosh_arg_minus_1_over_kE)

  v[i,XI]  = vifelse(alive, new_x,   v[i,XI])
  v[i,PXI] = vifelse(alive, new_px,  v[i,PXI])
  v[i,YI]  = vifelse(alive, new_y,   v[i,YI])
  v[i,ZI]  = vifelse(alive, new_tau, v[i,ZI])

  if !isnothing(coords.q) && !isnothing(a)
    q = coords.q

    dpx = px*kE*cosh_arg_minus_1_over_kE + (x*kE + ptau_plus_inv_beta_0)*sinh_arg
    p_perp2 = py2 + ps2
    factor = tilde_m2 + p_perp2

    good_momenta = (scalar(p_perp2) > 0)
    alive_at_start = (coords.state[i] == STATE_ALIVE)
    coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    p_perp = sqrt(vifelse(good_momenta, p_perp2, ps2_1))

    mgamma_i2 = factor + px2
    good_momenta = (scalar(mgamma_i2) > 0)
    alive_at_start = (coords.state[i] == STATE_ALIVE)
    coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    mgamma_i = sqrt(vifelse(good_momenta, mgamma_i2, ps2_1))

    mgamma_f2 = factor + v[i,PXI]*v[i,PXI]
    good_momenta = (scalar(mgamma_f2) > 0)
    alive_at_start = (coords.state[i] == STATE_ALIVE)
    coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    mgamma_f = sqrt(vifelse(good_momenta, mgamma_f2, ps2_1))

    mdgamma = (px + v[i,PXI])/(mgamma_i + mgamma_f)*dpx

    # log((px_f + mgamma_f)/(px + mgamma_i)) as log1p of its difference from 1 (electrons: I1 is
    # large, a*I1 lost ~eps/(kE*L) relative)
    arg1_1 = vifelse(alive, (dpx + mdgamma)/(px + mgamma_i), zero(mdgamma))
    I1 = log1p_s(arg1_1)/tilde_m
    I2 = 2*atan(p_perp*(dpx + mdgamma)/(p_perp2 + (px + mgamma_i + tilde_m)*(v[i,PXI] + mgamma_f + tilde_m)))/p_perp
    coeff = a*I1 + I2

    o1 =  zero(coeff)
    o2 =  coeff*ps
    o3 = -coeff*py

    q1 = expq((o1, o2, o3), alive)
    q2 = quat_mul(q1, q[i,Q0], q[i,QX], q[i,QY], q[i,QZ])
    q[i,Q0], q[i,QX], q[i,QY], q[i,QZ] = q2
  end
end


@makekernel fastgtpsa=true function deterministic_radiation_elsep!(i, coords::Coords, beta_0, tilde_m, q, mc2, E_ref, kE, L)
  e_vec = (c_light(eltype(coords.v))*kE, 0, 0)
  phi = -kE*coords.v[i,XI]

  mad_to_bmad!(i, coords, beta_0, tilde_m, phi)
  deterministic_radiation_field!(i, coords, q, mc2, E_ref, 0, 0, 0, e_vec, (0, 0, 0), L)
  bmad_to_mad!(i, coords, beta_0, tilde_m, phi)
end


@makekernel function stochastic_radiation!(i, coords::Coords, s, ::typeof(exact_elsep!), backend, q, mc2, E_ref, kE, w, w_inv, L)
  if !isnothing(w)
    rotation!(i, coords, w, 0)
  end

  e_vec = (c_light(eltype(coords.v))*kE, 0, 0)
  phi = -kE*coords.v[i,XI]
  tilde_m = mc2/E_ref # ultrarelativistic approximation

  mad_to_bmad!(i, coords, 1, tilde_m, phi)
  stochastic_radiation_field!(i, coords, backend, q, mc2, E_ref, 0, 0, 0, e_vec, (0, 0, 0), L)
  bmad_to_mad!(i, coords, 1, tilde_m, phi)

  if !isnothing(w_inv)
    rotation!(i, coords, w_inv, 0)
  end
end


function callback_electric!(i, coords, cur_s, cur_t_ref, beta_0, tilde_m, kE, w, ::Val{in}) where {in}
  @inbounds begin @FastGTPSA begin
    # The field is along x in the frame rotated by w (see elsep_rad!), so the potential uses that x
    if isnothing(w)
      x = coords.v[i,XI]
    else
      x = (1 - 2*(w[QY]*w[QY] + w[QZ]*w[QZ]))*coords.v[i,XI] + 2*(w[QX]*w[QY] - w[QZ]*w[Q0])*coords.v[i,YI]
    end
    phi = -kE*x
    if in
      bmad_to_mad!(i, coords, beta_0, tilde_m, phi)
    else
      mad_to_bmad!(i, coords, beta_0, tilde_m, phi)
    end
  end end
end