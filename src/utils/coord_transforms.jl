#---------------------------------------------------------------------------------------------------
# coord_concatenation(r1, q1, r2, q2) -> dr, q

"""
    coord_concatenation(r1, q1, r2, q2) -> dr, q

Returns the composite transform for the coordinate transform (`r1`, `q1`) followed by (`r2`, `q2`).
Note: This is the transform for coordinates which is the reverse of particle propagation.

## Output
- `r`     Composite coordinate origin shift.
- `q`     Composite Quaternion rotation.
"""
function coord_concatenation(r1, q1, r2, q2)
  return quat_rotate(r2, q1) .+ r1, quat_mul(q1, q2)
end



#---------------------------------------------------------------------------------------------------
# coord_alignment_bend_mid

"""
    coord_alignment_bend_mid(x_off, y_off, z_off, x_rot, y_rot, tilt, g_ref, tilt_ref, L)
                                                          -> mid_r, q_mis, q_roll, st, ct

Returns the `s`-independent part of the bend alignment transform: the misalignment
transform referenced to the bend arc center, plus the precomputed `sincos(tilt_ref)`.
Compute once, then feed to `coord_alignment_bend_at_s` for as many `s` values as you like.

## Returns
- `mid_r`   Arc-center-referenced origin shift.
- `q_mis`   Misalignment quaternion rotation `rot_quaternion(x_rot, y_rot, tilt)`.
- `q_roll`  `rot_quaternion(0, 0, tilt_ref)` (the arc-center-referenced rotation is
            `quat_mul(q_mis, q_roll)`).
- `st`      `sin(tilt_ref)`.
- `ct`      `cos(tilt_ref)`.
"""
@inline function coord_alignment_bend_mid(x_off, y_off, z_off, x_rot, y_rot, tilt, g_ref, tilt_ref, L)
  st, ct = sincos(tilt_ref)

  ang2 = L * g_ref / 2
  one_c = one_cos_norm(ang2)
  f = -L^2 * g_ref * one_c / 4

  # Misalignment transform (about the chord midpoint), and the rotation by -tilt_ref.
  q_mis = rot_quaternion(x_rot, y_rot, tilt)
  q_roll = rot_quaternion(0, 0, tilt_ref)

  # Translate from arc center to chord midpoint p = (f*ct, f*st, 0), misalign, translate back:
  # (x_off, y_off, z_off) + p - q_mis*p, with q_mis*p - p without cancellation.
  r = (x_off, y_off, z_off) .- quat_rotate_diff((f*ct, f*st, 0), q_mis)

  return r, q_mis, q_roll, st, ct
end

#---------------------------------------------------------------------------------------------------
# coord_alignment_bend_at_s

"""
    coord_alignment_bend_at_s(mid_r, q_mis, q_roll, st, ct, g_ref, L, s) -> r, q

Returns the bend alignment transform at arc-length `s` (0 ≤ s ≤ L) along the bend,
given the precomputed `(mid_r, q_mis, q_roll, st, ct)` from `coord_alignment_bend_mid`.
At `s = 0` this is the entrance-face transform; at `s = L` it is the exit-face
transform (before inversion).

## Returns
- `r`     Coordinate origin shift.
- `q`     Quaternion rotation.
"""
@inline function coord_alignment_bend_at_s(mid_r, q_mis, q_roll, st, ct, g_ref, L, s)
  @FastGTPSA begin
    ds  = L/2 - s
    ang = ds * g_ref
    rx  = -ds * ang * one_cos_norm(ang)
    rz  =  ds * sincu(ang)
  end
  sa, ca = sincos(ang/2)

  # First arc transform (ds, tilt_ref): ra = (rx*ct, rx*st, rz) and qa; the second (-ds, 0):
  # rb = (rx, 0, -rz) and qb = rot_quat((0, -1, 0), -ang). Concatenated with (mid_r, q_mis*q_roll)
  # in between, r = qa*(mid_r + q_mis*w) + ra and q = qa*q_mis*q_roll*qb, with w = q_roll*rb.
  # Without misalignment the arcs cancel: qa*w + ra = 0, and q_roll*qb = qa^-1*q_roll (qb rotates
  # by -ang about q_roll*(0, -1, 0) = (st, -ct, 0)). So r = qa*(mid_r + q_mis*w - w) and
  # q = qa*q_mis*qa^-1*q_roll (q_mis about its axis rotated by qa), without the cancellation of
  # terms of the size of L (in r) and of ang (in q).
  qa = (ca, sa*st, -sa*ct, 0)        # = rot_quat((st, -ct, 0), ang)
  w = (rx*ct, rx*st, -rz)
  r = quat_rotate(mid_r .+ quat_rotate_diff(w, q_mis), qa)
  u = quat_rotate((q_mis[QX], q_mis[QY], q_mis[QZ]), qa)
  q = quat_mul((q_mis[Q0], u[1], u[2], u[3]), q_roll)
  return r, q
end

#---------------------------------------------------------------------------------------------------
#= coord_alignment_bend_entering

"""
    coord_alignment_bend_entering(x_off, y_off, z_off, x_rot, y_rot, tilt,
                                              g_ref, tilt_ref, ele_orient, L) -> dr, q

Returns `dr` origin shift and `q` quaternion rotation for the coordinate transformation
from the nominal bend entrance face (in branch coordinates) to the actual entrance face
(in body coordinates) taking into account the element alignment parameters.
"""
@inline function coord_alignment_bend_entering(x_off, y_off, z_off, x_rot, y_rot, tilt,
                                               g_ref, tilt_ref, ele_orient, L)
  mid_r, q_mis, q_roll, st, ct = coord_alignment_bend_mid(x_off, y_off, z_off, x_rot, y_rot,
                                                          tilt, g_ref, tilt_ref, L)
  return coord_alignment_bend_at_s(mid_r, q_mis, q_roll, st, ct, g_ref, L, zero(L))
end

#---------------------------------------------------------------------------------------------------
# coord_alignment_bend_exiting

"""
    coord_alignment_bend_exiting(x_off, y_off, z_off, x_rot, y_rot, tilt,
                                              g_ref, tilt_ref, ele_orient, L) -> dr, q

Returns `dr` origin shift and `q` quaternion rotation for the coordinate transformation
from the actual exit face (in body coordinates) to the nominal bend exit face
(in branch coordinates) taking into account the element alignment parameters.
"""
@inline function coord_alignment_bend_exiting(x_off, y_off, z_off, x_rot, y_rot, tilt,
                                              g_ref, tilt_ref, ele_orient, L)
  mid_r, q_mis, q_roll, st, ct = coord_alignment_bend_mid(x_off, y_off, z_off, x_rot, y_rot,
                                                          tilt, g_ref, tilt_ref, L)
  dr, q = coord_alignment_bend_at_s(mid_r, q_mis, q_roll, st, ct, g_ref, L, L)
  q_inv = quat_inv(q)
  return .-quat_rotate(dr, q_inv), q_inv
end
=#