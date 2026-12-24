"""
    isochronous_drift!(i, coords, L)

Isochronous drifting used in the alignment algorithm. 
The difference between this and the standard drift is that the reference time does not change
as the particle drifts from beginning to end.

## Arguments
- `L`:       element length, in meters
"""
@makekernel fastgtpsa=true function isochronous_drift!(i, coords::Coords, L)
  v = coords.v

  rel_p = 1 + v[i,PZI]
  P_t2 = v[i,PXI]*v[i,PXI] + v[i,PYI]*v[i,PYI]
  P_s2 = rel_p*rel_p - P_t2

  good_momenta = (scalar(P_s2) > 0)
  alive = (coords.state[i] == STATE_ALIVE)
  coords.state[i] = vifelse(!good_momenta & alive, STATE_LOST, coords.state[i])
  alive = (coords.state[i] == STATE_ALIVE)

  P_s2_1 = one(P_s2)
  P_s = sqrt(vifelse(good_momenta, P_s2, P_s2_1))

  new_x = v[i,XI] + v[i,PXI] * L / P_s
  new_y = v[i,YI] + v[i,PYI] * L / P_s
  new_z = v[i,ZI] - rel_p * L / P_s

  v[i,XI] = vifelse(alive, new_x, v[i,XI])
  v[i,YI] = vifelse(alive, new_y, v[i,YI])
  v[i,ZI] = vifelse(alive, new_z, v[i,ZI])
end

#---------------------------------------------------------------------------------------------------
"""
    function translation!(i, coords::Coords, dr, z0) -> z1

Transform phase-space particle coordinates when the coordinate system is translated by the vector `dr`.

## Arguments
- `dr`:      coordinate system translation.
- `z0`       The particle longitudinal distance from the center of rotation. 
"""
@makekernel fastgtpsa=true function translation!(i, coords::Coords, dr, z0)
  v = coords.v
  alive = (coords.state[i] == STATE_ALIVE)

  x = v[i,XI] - dr[1]
  y = v[i,YI] - dr[2]
  z = z0    - dr[3]

  v[i,XI] = vifelse(alive, x, v[i,XI])
  v[i,YI] = vifelse(alive, y, v[i,YI])
end

#---------------------------------------------------------------------------------------------------

"""
    rotation!(i, coords::Coords, q_inv, z_0) -> z_1 - z_0

Particle coordinate rotation. This rotates both `(x, y)` and `(px, py, pz)` phase space coordinates.

## Arguments
- `q_inv`   The particle quaternion rotation. This is the inverse of the rotation of the coordinate system.
- `z_0`     The longitudinal particle distance from the center of rotation. 

## Output
- `z_1 - z_0` The change of the particle longitudinal distance `z_1` from the center of rotation
              (without the cancellation of `z_1 - z_0` when `z_0` is large, e.g. half the length
              of a misaligned element).
"""
@inline function rotation!(i, coords::Coords, q_inv, z_0) 
  @FastGTPSA begin @inbounds begin
    v = coords.v
    rel_p = 1 + v[i,PZI]
    ps_02 = rel_p*rel_p - v[i,PXI]*v[i,PXI] - v[i,PYI]*v[i,PYI]
    good_momenta = (scalar(ps_02) > 0)
    alive_at_start = (coords.state[i] == STATE_ALIVE)
    coords.state[i] = vifelse(!good_momenta & alive_at_start, STATE_LOST, coords.state[i])
    alive = (coords.state[i] == STATE_ALIVE)
    ps_02_1 = one(ps_02)
    ps_0 = sqrt(vifelse(good_momenta, ps_02, ps_02_1))

    w11 = 1 - 2*(q_inv[QY]*q_inv[QY] + q_inv[QZ]*q_inv[QZ])
    w12 =     2*(q_inv[QX]*q_inv[QY] - q_inv[QZ]*q_inv[Q0])
    w13 =     2*(q_inv[QX]*q_inv[QZ] + q_inv[QY]*q_inv[Q0])

    w21 =     2*(q_inv[QX]*q_inv[QY] + q_inv[QZ]*q_inv[Q0])
    w22 = 1 - 2*(q_inv[QX]*q_inv[QX] + q_inv[QZ]*q_inv[QZ])
    w23 =     2*(q_inv[QY]*q_inv[QZ] - q_inv[QX]*q_inv[Q0])

    w31 =     2*(q_inv[QX]*q_inv[QZ] - q_inv[QY]*q_inv[Q0])
    w32 =     2*(q_inv[QY]*q_inv[QZ] + q_inv[QX]*q_inv[Q0])
    w33_1 =  -2*(q_inv[QX]*q_inv[QX] + q_inv[QY]*q_inv[QY])  # w33 - 1

    x_0 = v[i,XI]
    y_0 = v[i,YI]
    new_x = w11*x_0 + w12*y_0 + w13*z_0
    new_y = w21*x_0 + w22*y_0 + w23*z_0
    new_dz = w31*x_0 + w32*y_0 + w33_1*z_0

    v[i,XI] = vifelse(alive, new_x, x_0)
    v[i,YI] = vifelse(alive, new_y, y_0)
    zero_z = zero(new_dz)
    z_out = vifelse(alive, new_dz, zero_z)

    px_0 = v[i,PXI]
    py_0 = v[i,PYI]
    new_px = w11*px_0 + w12*py_0 + w13*ps_0
    new_py = w21*px_0 + w22*py_0 + w23*ps_0
    v[i,PXI] = vifelse(alive, new_px, px_0)
    v[i,PYI] = vifelse(alive, new_py, py_0)
  
    q1 = coords.q
    if !isnothing(q1)
      q = quat_mul(q_inv, q1[i,Q0], q1[i,QX], q1[i,QY], q1[i,QZ])
      q0 = vifelse(alive, q[Q0], q1[i,Q0])
      qx = vifelse(alive, q[QX], q1[i,QX])
      qy = vifelse(alive, q[QY], q1[i,QY])
      qz = vifelse(alive, q[QZ], q1[i,QZ])
      q1[i,Q0], q1[i,QX], q1[i,QY], q1[i,QZ] = q0, qx, qy, qz
    end
  
    return z_out
  end end
end