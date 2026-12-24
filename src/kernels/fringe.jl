# Magnetic hard edge (Beamlines' HardEdge) at the entrance (sgn = 1) or the exit (sgn = -1) of a
# magnet, in its body frame, with the face angle e of that end and sc = (sin(e), cos(e)) (nothing
# without BendParams; sc computed once per element when the chain is built, before lowering). At
# the entrance, in this order (reversed at the exit): the face (polar_Y!), half of the spin
# rotation, Forest's exact edge of the normal dipole Kn0 unless cyl, one point transformation with
# PTC's paraxial edges of the skew dipole Ks0, of Kn0 if cyl and of the multipoles of orders 1 to
# nmax (Forest-Milutinovic, to leading order), the other half of the spin rotation, the wedge of
# field between the face and the plane of the end (exact_wedge!). Kn0, Ks0 and Ksol are nothing if
# the magnet has none; mm, kn, ks are its multipoles (solenoid and dipole entries are skipped). cyl
# (cylindrical_dipole) and nmax are those of the model of that end; nmax = -1 leaves out the dipole
# edges (and their spin rotation), not the face and its wedge.
# Between the face and the wedge, v[i,PXI] holds px - p0, p0 = sgn*sin(e) the px of the reference
# particle in the frame of the face: px itself, about p0, lost eps*p0 at every face (1.2e-9 in
# Float32 at e = 0.01).
# The end is end_: Val{1}, Val{-1}, or, where both ends have the same parts (no face, no dipole:
# the quadrupoles, sextupoles, ... on CPUs; see edge), the value 1, -1, so that both ends run one
# compiled kernel (two, one per end, were most of the compiled code of such a magnet). For the
# other magnets the end stays a type: their two ends are different code, and one kernel holding
# both compiled 14-28% slower (and both orders in one GPU kernel cost registers)
function fringe!(i, coords::Coords, a, tilde_m, beta_0, e, sc, Ksol, Kn0, Ks0, mm, kn, ks, cyl,
                 nmax, end_)
  @inbounds begin @FastGTPSA begin
    v = coords.v
    sgn = end_sign(end_)
    # The field in the wedge (only with face angles, i.e. BendParams)
    Kn0_wedge = isnothing(Kn0) ? 0 : Kn0

    p0 = isnothing(e) ? nothing : sgn*sc[1]

    if has_face(e)
      if sgn == 1
        polar_Y!(i, coords, e, sc, tilde_m, beta_0, a, true)
      else
        exact_wedge!(i, coords, -e, (-sc[1], sc[2]), Kn0_wedge, tilde_m, beta_0, a, true)
      end
    end

    if !isnothing(coords.q)
      edge_spin!(i, coords, a, tilde_m, Ksol, Kn0, Ks0, mm, kn, ks, nmax, sgn, true, p0)
    end

    # The dipole edges before the multipole edges at the entrance, after them at the exit (the
    # multipole edges written once: one copy for both ends with a value end)
    rel_p = 1 + v[i,PZI]
    if sgn == 1
      if !isnothing(Kn0) && nmax >= 0 && !cyl
        dipole_edge!(i, coords, rel_p, sgn, Kn0, p0)
      end
    end
    multipole_edge!(i, coords, rel_p, sgn, cyl, Kn0, Ks0, mm, kn, ks, nmax, p0)
    if sgn != 1
      if !isnothing(Kn0) && nmax >= 0 && !cyl
        dipole_edge!(i, coords, rel_p, sgn, Kn0, p0)
      end
    end

    if !isnothing(coords.q)
      edge_spin!(i, coords, a, tilde_m, Ksol, Kn0, Ks0, mm, kn, ks, nmax, sgn, false, p0)
    end

    if has_face(e)
      if sgn == 1
        exact_wedge!(i, coords, -e, (-sc[1], sc[2]), Kn0_wedge, tilde_m, beta_0, a, false)
      else
        polar_Y!(i, coords, e, sc, tilde_m, beta_0, a, false)
      end
    end
  end end
  return nothing
end

end_sign(::Val{sgn}) where {sgn} = sgn
end_sign(sgn) = sgn

# Whether there is a face angle: not without BendParams (nothing, known to the compiler: the face
# code with an Int angle would compute in Float64, which GPUs may not support), not for an exactly
# zero one, but for a Taylor series knob at zero (which compares equal to 0: with !(e == 0) its
# derivative was lost), and always for a SIMD Vec (a time dependent or batched angle, which may be
# zero in some lanes: at e = 0 the face and the wedge only check for losses, and may turn a px of
# -0.0 into 0.0)
has_face(::Nothing) = false
has_face(e) = !(e == 0)
has_face(e::TPS) = !isequal(e, 0)
has_face(e::SIMD.Vec) = true

# Forest's exact hard edge of a normal dipole of strength K (sgn = 1 entrance, -1 exit); p0: see
# fringe!
@inline function dipole_edge!(i, coords::Coords, rel_p, sgn, K, p0)
  @inbounds begin @FastGTPSA begin
    v = coords.v
    x  = v[i,XI]
    px = v[i,PXI]
    if !isnothing(p0)
      px += p0
    end
    y  = v[i,YI]
    py = v[i,PYI]
    alive = (coords.state[i] == STATE_ALIVE)

    ps2 = rel_p*rel_p - px*px - py*py
    good_momenta = (scalar(ps2) > 0)
    coords.state[i] = vifelse(!good_momenta & alive, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    ps2_1 = one(ps2)
    ps = sqrt(vifelse(good_momenta, ps2, ps2_1))

    inv_ps = inv(ps)
    xp = px*inv_ps
    yp = py*inv_ps
    yp_2 = yp*yp
    inv_yp_factor = inv(1 + yp_2)

    y_sqrt2 = 1 + sgn*K*xp*yp*inv_ps*inv_yp_factor*2*y
    good_sqrt = (scalar(y_sqrt2) > 0)
    coords.state[i] = vifelse(!good_sqrt & alive, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    y_sqrt2_1 = one(y_sqrt2)
    y_sqrt = sqrt(vifelse(good_sqrt, y_sqrt2, y_sqrt2_1))

    new_y  = 2*y/(1 + y_sqrt)
    new_y2 = new_y*new_y
    new_py = py - sgn*K*xp*inv_yp_factor*new_y
    new_x  = x  + sgn*K*inv_ps/2*new_y2*inv_yp_factor*((1 + xp*xp) - 2*xp*xp*yp_2*inv_yp_factor)
    new_z  = v[i,ZI]  - sgn*K*rel_p*xp*inv_ps*inv_ps/2*(1 - yp_2)*inv_yp_factor*inv_yp_factor*new_y2

    v[i,XI]  = vifelse(alive, new_x,  v[i,XI])
    v[i,YI]  = vifelse(alive, new_y,  v[i,YI])
    v[i,PYI] = vifelse(alive, new_py, v[i,PYI])
    v[i,ZI]  = vifelse(alive, new_z,  v[i,ZI])
  end end
  return nothing
end

# The point transformation x -> x - f(x), p -> (1 - ∂f/∂x)^(-T) p (and z), with f the sum of the
# edges of the dipoles (order 0: Ks0, and Kn0 if cyl) and of the multipoles of orders 1 to nmax
# (PTC's hard edge, paraxial; its terms of orders 0 to 2 are those checked against Xsuite and
# MAD-NG, see the tests); p0: see fringe!
@inline function multipole_edge!(i, coords::Coords, rel_p, sgn, cyl, Kn0, Ks0, mm, kn, ks, nmax,
                                 p0)
  @inbounds begin @FastGTPSA begin
    v = coords.v
    dipole_term = ((!isnothing(Kn0) && cyl) | !isnothing(Ks0)) && nmax >= 0
    apply = dipole_term
    for j in 1:length(mm)
      apply = apply | ((mm[j] >= 2) & (mm[j] - 1 <= nmax))
    end
    if apply
      fx_over_rel_p = zero(v[i,XI])
      fy_over_rel_p = zero(v[i,XI])
      alphax = zero(v[i,XI])
      alphay = zero(v[i,XI])
      betax = zero(v[i,XI])

      x2 = v[i,XI]*v[i,XI]
      y2 = v[i,YI]*v[i,YI]
      xy = v[i,XI]*v[i,YI]

      # The dipoles: order n = 0 below, written out
      if dipole_term
        if !isnothing(Kn0) && cyl
          Kn0_over_rel_p = sgn*Kn0/rel_p
          fx_over_rel_p += -Kn0_over_rel_p/8*(x2 + 3*y2)
          fy_over_rel_p += Kn0_over_rel_p/4*xy
          alphax += -(Kn0_over_rel_p*v[i,XI])/4
          alphay += -(3*Kn0_over_rel_p*v[i,YI])/4
          betax += (Kn0_over_rel_p*v[i,YI])/4
        end
        if !isnothing(Ks0)
          Ks0_over_rel_p = sgn*Ks0/rel_p
          fx_over_rel_p += -Ks0_over_rel_p/4*xy
          fy_over_rel_p += Ks0_over_rel_p/8*(3*x2 + y2)
          alphax += -(Ks0_over_rel_p*v[i,YI])/4
          alphay += -(Ks0_over_rel_p*v[i,XI])/4
          betax += (3*Ks0_over_rel_p*v[i,XI])/4
        end
      end
      # Order n = mm[j] - 1: f = -Re[u*(x - i*(n+3)/(n+1)*y), u*(y + i*(n+3)/(n+1)*x)] with
      # u = c*z^(n+1), w = c*z^n, z = x + i*y, c = sgn*(Kn + i*Ks)/(n!*4*(n+2)*rel_p)
      x = v[i,XI]
      y = v[i,YI]
      one_s = one(float_type(eltype(v))) # (the ratios of integers below as scalars, not lanes)
      fx_over_rel_p, fy_over_rel_p, alphax, alphay, betax =
        multipole_edge_orders(mm, kn, ks, nmax, sgn, rel_p, x, y, one_s, fx_over_rel_p,
                              fy_over_rel_p, alphax, alphay, betax)

      delta = 1 - alphax*alphax - alphay*betax
      good_delta = (scalar(delta) > 0)
      alive_at_start = (coords.state[i] == STATE_ALIVE)
      coords.state[i] = vifelse(!good_delta & alive_at_start, STATE_LOST, coords.state[i])
      alive = (coords.state[i] == STATE_ALIVE)
      delta_1 = one(delta)
      delta = vifelse(good_delta, delta, delta_1)
      inv_delta = inv(delta)
      px_over_delta = v[i,PXI]*inv_delta
      py_over_delta = v[i,PYI]*inv_delta

      new_x  = v[i,XI] - fx_over_rel_p
      new_y  = v[i,YI] - fy_over_rel_p
      new_px = (1 + alphax)*px_over_delta + betax*py_over_delta
      new_py = alphay*px_over_delta + (1 - alphax)*py_over_delta
      px_z = new_px
      if !isnothing(p0) # px - p0 in and out: the terms of p0, (1 + alphax)/delta - 1 written out
        new_px += p0*(alphax*(1 + alphax) + alphay*betax)*inv_delta
        new_py += p0*alphay*inv_delta
        px_z = new_px + p0
      end
      new_z  = v[i,ZI] + (px_z*fx_over_rel_p + new_py*fy_over_rel_p)/rel_p

      v[i,XI]  = vifelse(alive, new_x,  v[i,XI])
      v[i,PXI] = vifelse(alive, new_px, v[i,PXI])
      v[i,YI]  = vifelse(alive, new_y,  v[i,YI])
      v[i,PYI] = vifelse(alive, new_py, v[i,PYI])
      v[i,ZI]  = vifelse(alive, new_z,  v[i,ZI])
    end
  end end
  return nothing
end

# Half of the spin rotation of the edge, before (before = true) or after the orbit: Bz is the jump
# of the scalar potential of the multipoles (orders 0 to nmax), the solenoid edge has Bx, By and
# the vector potential (ax, ay) only in the body; p0: see fringe!
@inline function edge_spin!(i, coords::Coords, a, tilde_m, Ksol, Kn0, Ks0, mm, kn, ks, nmax, sgn,
                            before, p0)
  @inbounds begin @FastGTPSA begin
    v = coords.v
    if isnothing(Ksol)
      ax = 0
      ay = 0
      bx = 0
      by = 0
    else
      if (sgn > 0) == before
        ax = zero(v[i,YI]*Ksol)
        ay = zero(v[i,XI]*Ksol)
      else
        ax = -v[i,YI]*Ksol/2
        ay =  v[i,XI]*Ksol/2
      end
      bx = zero(v[i,XI])
      by = zero(v[i,XI])
      bx += -sgn*v[i,XI]*Ksol/2
      by += -sgn*v[i,YI]*Ksol/2
    end
    if !isnothing(p0) # (rotate_spin_field! takes px = v[i,PXI] - ax)
      ax = ax - p0
    end
    if !isnothing(Kn0) & !isnothing(Ks0)
      bz = sgn*v[i,YI]*Kn0 + sgn*v[i,XI]*Ks0
    elseif !isnothing(Kn0)
      bz = sgn*v[i,YI]*Kn0
    elseif !isnothing(Ks0)
      bz = sgn*v[i,XI]*Ks0
    else
      bz = zero(v[i,XI])
    end
    if nmax < 0 # no dipole edges
      bz = zero(bz)
    end
    # Order n = mm[j] - 1: the scalar potential Im[(Kn + i*Ks)*z^(n+1)]/(n+1)!, z = x + i*y
    x = v[i,XI]
    y = v[i,YI]
    bz = edge_spin_orders(mm, kn, ks, nmax, sgn, x, y, one(float_type(eltype(v))), bz)
    rotate_spin_field!(i, coords, a, 0, tilde_m, ax, ay, (0, 0, 0), (bx, by, bz),
                       one_half(eltype(coords.v)))
  end end
  return nothing
end

# The multipole orders of multipole_edge! and edge_spin!, unrolled over the coefficients (as
# normalized_field): kn[j] and ks[j] may be of different types (numbers and, in SIMD lanes, Vecs of
# batched or time dependent strengths), so a loop with a run-time index is not type stable
@generated function multipole_edge_orders(mm, kn, ks, nmax, sgn, rel_p, x, y, one_s,
                                          fx_over_rel_p, fy_over_rel_p, alphax, alphay, betax)
  N = length(mm)
  return quote
    Base.@_inline_meta # (as the loops in the edges were: not a call returning values in memory)
    @inbounds @FastGTPSA begin
      $([quote
          n = mm[$j] - 1
          if (n >= 1) & (n <= nmax)
            nfac = one_s # n!: in c, not a division per step below
            for k in 2:n
              nfac *= k
            end
            wscale = sgn/(4*(n + 2)*nfac*rel_p)
            wr = kn[$j]*wscale
            wi = ks[$j]*wscale
            for k in 1:n
              t  = wr*x - wi*y
              wi = wr*y + wi*x
              wr = t
            end
            ur = wr*x - wi*y
            ui = wr*y + wi*x
            ui_n = ui*(one_s*(n + 3)/(n + 1))
            fx_over_rel_p += -(ur*x + ui_n*y)
            fy_over_rel_p += -(ur*y - ui_n*x)
            alphax += -((n + 1)*wr*x + (n + 3)*wi*y + ur)
            alphay += (n + 1)*wi*x - (n + 3)*wr*y - ui_n
            betax += -((n + 1)*wr*y - (n + 3)*wi*x) + ui_n
          end
        end for j in 1:N]...)
    end
    return fx_over_rel_p, fy_over_rel_p, alphax, alphay, betax
  end
end

@generated function edge_spin_orders(mm, kn, ks, nmax, sgn, x, y, one_s, bz)
  N = length(mm)
  return quote
    Base.@_inline_meta # (as the loops in the edges were: not a call returning values in memory)
    @inbounds @FastGTPSA begin
      $([quote
          n = mm[$j] - 1
          if (n >= 1) & (n <= nmax)
            pr = kn[$j]
            pi_ = ks[$j]
            for k in 1:n+1
              inv_k = one_s/k
              t   = (pr*x - pi_*y)*inv_k
              pi_ = (pr*y + pi_*x)*inv_k
              pr  = t
            end
            bz += sgn*pi_
          end
        end for j in 1:N]...)
    end
    return bz
  end
end


# Electric dipole edge (EMultipoleParams: the field kE along x in the frame rotated by w) at the
# entrance (sgn = 1) or the exit (sgn = -1) of the element, on the coordinates outside it, where the
# potential is zero. Only the spin turns: the change of the orbit at the edge is the change of the
# potential, which the conversion to the canonical coordinates of the body takes into account
# (exact_bl.jl). Half of the rotation with E_z of the edge and the coordinates outside, half with
# those inside (potential phi = -kE x), in the order the particle passes them
function electric_edge!(i, coords::Coords, a, tilde_m, kE, w, w_inv, ::Val{sgn}) where {sgn}
  @inbounds begin @FastGTPSA begin
    if !isnothing(coords.q)
      if !isnothing(w)
        rotation!(i, coords, w, 0)
      end

      beta_0 = 1/sqrt(1 + tilde_m*tilde_m)
      phi = -kE*coords.v[i,XI]
      e_vec = (0, 0, -sgn*c_light(eltype(coords.v))*phi)

      if sgn > 0
        rotate_spin_field!(i, coords, a, 0, tilde_m, 0, 0, e_vec, (0, 0, 0), one_half(eltype(coords.v)))
      end
      bmad_to_mad!(i, coords, beta_0, tilde_m, zero(phi))
      mad_to_bmad!(i, coords, beta_0, tilde_m, phi)
      rotate_spin_field!(i, coords, a, 0, tilde_m, 0, 0, e_vec, (0, 0, 0), one_half(eltype(coords.v)))
      bmad_to_mad!(i, coords, beta_0, tilde_m, phi)
      mad_to_bmad!(i, coords, beta_0, tilde_m, zero(phi))
      if sgn < 0
        rotate_spin_field!(i, coords, a, 0, tilde_m, 0, 0, e_vec, (0, 0, 0), one_half(eltype(coords.v)))
      end

      if !isnothing(w_inv)
        rotation!(i, coords, w_inv, 0)
      end
    end
  end end
  return nothing
end


# The face (polar_Y!) and the wedge (exact_wedge!) turn the frame by theta about y, sc =
# (sin(theta), cos(theta)); to_face (into the frame of the face): v[i,PXI] is px before and
# px - sin(theta) after (see fringe!), else px + sin(theta) before and px after
@makekernel fastgtpsa=true function exact_wedge!(i, coords::Coords, theta, sc, Kn0, tilde_m, beta_0,
                                                 a, to_face)
  v = coords.v
  sin_theta, cos_theta = sc
  # px, ps of the reference particle before
  px_ref = to_face ? zero(sin_theta) : -sin_theta
  ps_ref = to_face ? one(cos_theta) : cos_theta
  px_0 = v[i,PXI] + px_ref
  py_0 = v[i,PYI]
  rel_p = 1 + v[i,PZI]
  rel_p2 = rel_p*rel_p

  pt2 = rel_p2 - py_0*py_0
  good_momenta = (scalar(pt2) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  pt2_1 = one(pt2)
  pt = sqrt(vifelse(good_momenta, pt2, pt2_1))

  ps2 = pt2 - px_0*px_0
  good_momenta = (scalar(ps2) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  ps2_1 = one(ps2)
  ps = sqrt(vifelse(good_momenta, ps2, ps2_1))

  # P, S the new px, ps without the field; dP = P - (sin_theta if to_face, else 0), with ps - ps_ref
  # written out (px_ref^2 + ps_ref^2 = 1)
  dps = (v[i,PZI]*(2 + v[i,PZI]) - v[i,PXI]*(v[i,PXI] + 2*px_ref) - py_0*py_0)/(ps + ps_ref)
  dP = v[i,PXI]*cos_theta + dps*sin_theta
  P = to_face ? dP + sin_theta : dP
  S = ps*cos_theta - px_0*sin_theta
  new_dpx = dP - Kn0*v[i,XI]*sin_theta
  new_px = P - Kn0*v[i,XI]*sin_theta
  new_ps2 = pt2 - new_px*new_px
  good_momenta = (scalar(new_ps2) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  new_ps2_1 = one(new_ps2)
  new_ps = sqrt(vifelse(good_momenta, new_ps2, new_ps2_1))

  xi_num = sin_theta*(2*v[i,XI]*px_0*cos_theta + (2*v[i,XI]*ps - Kn0*v[i,XI]*v[i,XI])*sin_theta)
  xi_den = new_ps + ps*cos_theta - px_0*sin_theta
  good_xi = ((scalar(xi_den) > 0) | (scalar(xi_den) < 0))
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_xi & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  xi_den_1 = one(xi_den)
  xi_den = vifelse(good_xi, xi_den, xi_den_1)
  inv_xi_den = inv(xi_den)
  xi = xi_num*inv_xi_den

  # The angle by which the field turns the momentum in the wedge, theta + the angle from (ps, px_0)
  # to (new_ps, new_px), is atan2(Kn0*C, D), with P, S the new px, ps without the field: C written
  # without dividing by Kn0 (new_ps - S = Kn0*x*sin_theta*(2P - Kn0*x*sin_theta)/(new_ps + S)), so
  # that the wedge is analytic at Kn0 = 0 (and accurate at small Kn0, where theta + atan2(...)
  # cancels). Lp/pt = angle/Kn0
  C = v[i,XI]*sin_theta*(P*(2*P - Kn0*v[i,XI]*sin_theta)*inv_xi_den + S)
  D = new_ps*S + new_px*P
  good_D = (scalar(D) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_D & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  D_1 = one(D)
  D = vifelse(good_D, D, D_1)
  C_over_D = C/D
  angle = Kn0*C_over_D
  Lp_over_pt = C_over_D*atanc(angle)

  new_x  = v[i,XI]*cos_theta + xi
  new_y  = v[i,YI] + v[i,PYI]*Lp_over_pt
  new_z  = v[i,ZI] - rel_p*Lp_over_pt

  v[i,XI]  = vifelse(alive, new_x,  v[i,XI])
  v[i,PXI] = vifelse(alive, new_dpx, v[i,PXI])
  v[i,YI]  = vifelse(alive, new_y,  v[i,YI])
  v[i,ZI]  = vifelse(alive, new_z,  v[i,ZI])

  if !isnothing(coords.q) && !isnothing(a)
    q = coords.q

    beta_gamma = rel_p/tilde_m
    beta_gamma2 = beta_gamma*beta_gamma
    gamma_minus_1 = beta_gamma2/(1 + sqrt(1 + beta_gamma2))
    gamma = gamma_minus_1 + 1
    factor = Lp_over_pt*Kn0
    coeff = a*factor*gamma_minus_1*py_0/rel_p2

    o1 = coeff*px_0
    o2 = coeff*py_0 - a*gamma*factor
    o3 = coeff*ps
    q1 = expq((o1, o2, o3), alive)

    theta_0 = zero(theta - factor)
    angle = vifelse(alive, (theta - factor)/2, theta_0)
    s, c = sincos(angle)
    q2 = (c, theta_0, s, theta_0)
    q3 = quat_mul(q2, q1)
    q4 = quat_mul(q3, q[i,Q0], q[i,QX], q[i,QY], q[i,QZ])
    q[i,Q0], q[i,QX], q[i,QY], q[i,QZ] = q4
  end
end


@makekernel fastgtpsa=true function polar_Y!(i, coords::Coords, theta, sc, tilde_m, beta_0, a,
                                             to_face)
  v = coords.v
  rel_p = 1 + v[i,PZI]
  s, c = sc
  # px, ps of the reference particle before (see exact_wedge!)
  px_ref = to_face ? zero(s) : -s
  ps_ref = to_face ? one(c) : c
  px = v[i,PXI] + px_ref

  ps2 = rel_p*rel_p - px*px - v[i,PYI]*v[i,PYI]
  good_momenta = (scalar(ps2) > 0)
  alive_at_start = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  ps2_1 = one(ps2)
  ps = sqrt(vifelse(good_momenta, ps2, ps2_1))

  # (x = x*ps/(c*ps - s*px) would save a division, but its rounding adds up in rings of identical
  # bends with faces: Float32, 100 bends, 300 turns, rms px +14-34%)
  t = s/c
  inv_ps = inv(ps)

  denom = 1 - t*px*inv_ps
  abs_denom = abs(denom)
  denom_1 = one(denom)
  denom_0 = zero(denom)
  good_denom = (scalar(abs_denom) > scalar(denom_0))
  coords.state[i] = vifelse(!good_denom & alive, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)
  denom = vifelse(good_denom, denom, denom_1)

  new_x = v[i,XI]/(c*denom)
  coeff = s*new_x*inv_ps
  # px*c + ps*s less that of the reference, with ps - ps_ref written out
  dps = (v[i,PZI]*(2 + v[i,PZI]) - v[i,PXI]*(v[i,PXI] + 2*px_ref) - v[i,PYI]*v[i,PYI])/(ps + ps_ref)
  new_px = v[i,PXI]*c + dps*s
  new_y = v[i,YI] + v[i,PYI]*coeff
  new_z = v[i,ZI] - rel_p*coeff
  v[i,XI]  = vifelse(alive, new_x,  v[i,XI])
  v[i,PXI] = vifelse(alive, new_px, v[i,PXI])
  v[i,YI]  = vifelse(alive, new_y,  v[i,YI])
  v[i,ZI]  = vifelse(alive, new_z,  v[i,ZI])

  if !isnothing(coords.q) && !isnothing(a)
    q = coords.q

    theta_0 = zero(theta)
    angle = vifelse(alive, theta/2, theta_0)
    s, c = sincos(angle)
    q1 = (c, theta_0, s, theta_0)
    q2 = quat_mul(q1, q[i,Q0], q[i,QX], q[i,QY], q[i,QZ])
    q[i,Q0], q[i,QX], q[i,QY], q[i,QZ] = q2
  end
end