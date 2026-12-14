#---------------------------------------------------------------------------------------------------
# track_alignment_straight_at_s!
# in=true  : nominal -> body  (entering),  reduces to track_alignment_straight_entering! at s=0
# in=false : body -> nominal  (exiting),   reduces to track_alignment_straight_exiting!  at s=L

@inline function track_alignment_straight_at_s!(i, coords::Coords, x_off, y_off, z_off,
                                  x_rot, y_rot, tilt, ele_orient, L, s, ::Val{in}) where {in}
  # Signed longitudinal distance from the element center (rotation center) to the s-face.
  L2 = @FastGTPSA (L/2 - s) * ele_orient

  if in
    q = inv_rot_quaternion(x_rot, y_rot, tilt)
    translation!(i, coords, (x_off, y_off, 0), 0)
    dz = rotation!(i, coords, q, -L2 - z_off)
    isochronous_drift!(i, coords, z_off - dz)           # -(-L2 - z_off + dz) - L2
  else
    q = rot_quaternion(x_rot, y_rot, tilt)
    dz = rotation!(i, coords, q, -L2)
    translation!(i, coords, (-x_off, -y_off, 0), 0)     # adds x_off, y_off (guarded)
    isochronous_drift!(i, coords, -z_off - dz)          # -L2 - z_off - (-L2 + dz)
  end
end

# TRANSFORM FOR CALLBACKS:
# note this doesn't have the s argument after L, instead using cur_s
@inline function callback_alignment_straight_at_s!(
  i, coords, cur_s, cur_t_ref, x_off, y_off, z_off, x_rot, y_rot, tilt, ele_orient, L, in
  )
  return track_alignment_straight_at_s!(i, coords, x_off, y_off, z_off, x_rot, y_rot, tilt, ele_orient, L, cur_s, in)
end

#---------------------------------------------------------------------------------------------------
# track_roll!: the branch -> body transform of a bend rolled by tilt_ref and not misaligned (PALS:
# the body frame is rolled by tilt_ref about the longitudinal axis). in=true: branch -> body,
# in=false: body -> branch. c, s = cos(tilt_ref), sin(tilt_ref); q = rot_quaternion(0, 0, -tilt_ref)
# for in=true, its inverse for in=false (the rotation of the spin)

@inline function track_roll!(i, coords::Coords, c, s, q, ::Val{in}) where {in}
  @FastGTPSA begin @inbounds begin
    v = coords.v
    alive = (coords.state[i] == STATE_ALIVE)
    sr = in ? s : -s
    x  = v[i,XI]
    y  = v[i,YI]
    px = v[i,PXI]
    py = v[i,PYI]
    v[i,XI]  = vifelse(alive, c*x + sr*y, x)
    v[i,YI]  = vifelse(alive, c*y - sr*x, y)
    v[i,PXI] = vifelse(alive, c*px + sr*py, px)
    v[i,PYI] = vifelse(alive, c*py - sr*px, py)
    q1 = coords.q
    if !isnothing(q1)
      qn = quat_mul(q, q1[i,Q0], q1[i,QX], q1[i,QY], q1[i,QZ])
      q1[i,Q0] = vifelse(alive, qn[Q0], q1[i,Q0])
      q1[i,QX] = vifelse(alive, qn[QX], q1[i,QX])
      q1[i,QY] = vifelse(alive, qn[QY], q1[i,QY])
      q1[i,QZ] = vifelse(alive, qn[QZ], q1[i,QZ])
    end
  end end
end

# TRANSFORM FOR CALLBACKS
@inline function callback_roll!(i, coords, cur_s, cur_t_ref, c, s, q, in)
  return track_roll!(i, coords, c, s, q, in)
end

#---------------------------------------------------------------------------------------------------
"""
    function track_coord_transform!(i, coords::Coords, r, q)

Particle tracking using the coordinate transformation `(r, q)` followed by a drift to
the "element edge". The drifting is such that the particle's `z` coordinate (not to be confused with
the phase-space `z` coordinate) is zero.

`(r, q)` is the transformation of the coordinate system. The particle transformation is the
inverse of this transformation.
"""
@makekernel function track_coord_transform!(i, coords::Coords, r, q)
  translation!(i, coords, (r[1], r[2], 0), 0)
  dz = rotation!(i, coords, quat_inv(q), -r[3])
  ##println("***AA: $(coords.v[1,:]) :: $dz")
  isochronous_drift!(i, coords, r[3] - dz)
  ##println("***BB: $(coords.v[1,:])")
end

#---------------------------------------------------------------------------------------------------
# s = 0 entering, s = L exiting
@inline function track_coord_bend_transform_at_s!(i, coords::Coords, mid_r, q_mis, q_roll, st, ct,
                                                  g_ref, L, s, ::Val{in}) where {in}
  r, q = coord_alignment_bend_at_s(mid_r, q_mis, q_roll, st, ct, g_ref, L, s)
  if in
    track_coord_transform!(i, coords, r, q)
  else
    q_inv = quat_inv(q)
    r_inv = .-quat_rotate(r, q_inv)
    track_coord_transform!(i, coords, r_inv, q_inv)
  end
end

# TRANSFORM FOR CALLBACKS:
# note this doesn't have the s argument after L, instead using cur_s
@inline function callback_coord_bend_transform_at_s!(
  i, coords, cur_s, cur_t_ref, mid_r, q_mis, q_roll, st, ct, g_ref, L, in,
  )
  return track_coord_bend_transform_at_s!(i, coords, mid_r, q_mis, q_roll, st, ct, g_ref, L, cur_s,
                                          in)
end