"""
This function computes sin(sqrt(x))/sqrt(x) and cos(sqrt(x)), which are both 
necessary for exponentiating a rotation vector into a quaternion.
"""
@inline sincos_quaternion(x) = sincos_quaternion(is_tps(x), x)
@inline function sincos_quaternion(::IsNotTPS, x)
  # (the series of sincos_quaternion_pm; the compiler drops its parts for -x)
  all(abs(x) < 1) || return _sincos_quaternion(x)
  s, c = sincos_quaternion_pm(x)
  return s, c
end

"""
    sincos_quaternion_pm(x) -> (s(x), c(x), s(-x), c(-x))

`sincos_quaternion` of x and of -x, s = sin(√x)/√x and c = cos(√x) (e.g. both planes of an
upright quadrupole): their series share the even and odd parts of their tails.
"""
@inline sincos_quaternion_pm(x) = sincos_quaternion_pm(is_tps(x), x)
@inline function sincos_quaternion_pm(::IsNotTPS, x)
  # Taylor series in x when |x| < 1 for every particle (through x^9: the first omitted terms are
  # below 5e-19, of the first derivatives 5e-18, of the second 4e-17; through x^6 for single
  # precision, below): only multiplies and adds, instead of sqrt, sin, cos, sinh and cosh per
  # particle, which do not vectorize. The test is one compare (and one reduction for a SIMD
  # vector)
  if all(abs(x) < 1)
    # s(x) = 1 + x*(-1/3! + x*R(x)) with R(x) = 1/5! - x/7! + ... - x^7/19! = R_e(x²) - x*R_o(x²),
    # so R(-x) = R_e + x*R_o; c(x) the same with even factorials. The last two Horner steps are
    # per sign (they set the accuracy: within 0.81 ulp with FMAs, 1.09 without; Float32 every
    # 2^-12 <= |x| < 1, Float64 sampled). (o/n is a constant of the number type of x: multiplies
    # instead of divisions)
    o = one(x)
    y = x*x
    if base_type(eltype(x)) <: Union{Float16,Float32}
      # single precision (also in Vecs and Duals of it; decided at compile time): through
      # x^6, the first omitted terms are below 1.2e-11 (2e-4 ulp), of the first derivatives
      # 8.1e-11; the same maximum errors as through x^9 (every Float32 2^-12 <= |x| < 1, and
      # derivatives). Float16 runs through x^3 in s and x^4 in c: o/n! is 0 for n > 8 (n!
      # overflows Float16)
      s_e = muladd(y, muladd(y, o/6227020800, o/362880), o/120)
      s_o = muladd(y, o/39916800, o/5040)
      c_e = muladd(y, muladd(y, o/479001600, o/40320), o/24)
      c_o = muladd(y, o/3628800, o/720)
    else
      s_e = muladd(y, muladd(y, muladd(y, o/355687428096000, o/6227020800), o/362880), o/120)
      s_o = muladd(y, muladd(y, muladd(y, o/121645100408832000, o/1307674368000), o/39916800),
                   o/5040)
      c_e = muladd(y, muladd(y, muladd(y, o/20922789888000, o/479001600), o/40320), o/24)
      c_o = muladd(y, muladd(y, muladd(y, o/6402373705728000, o/87178291200), o/3628800), o/720)
    end
    return muladd(x, muladd(x, muladd(-x, s_o, s_e), -o/6), o),
           muladd(x, muladd(x, muladd(-x, c_o, c_e), -o/2), o),
           muladd(x, muladd(x, muladd(x, s_o, s_e), o/6), o),
           muladd(x, muladd(x, muladd(x, c_o, c_e), o/2), o)
  else
    return (_sincos_quaternion(x)..., _sincos_quaternion(-x)...)
  end
end

@generated function _sincos_quaternion(x::T) where {T}
  TS = base_type(eltype(T)) # (eltype: the lane type of a SIMD.Vec)
  if TS == Float16 || TS == Float32
    threshold = sqrt(24*eps(TS))
  else
    threshold = 7.3e-8 
  end
  return quote
    abs_x = abs(x)
    sq = sqrt(abs_x)
    s = vifelse(x > 0, sin(sq), sinh(sq))
    c = vifelse(x > 0, cos(sq), cosh(sq))
    s = s/sq
    s_out = vifelse(abs_x > $threshold, s, 1 - x/6)
    c_out = vifelse(abs_x > $threshold, c, 1 - x/2)
    return s_out, c_out
  end
end

# With the sincosq of the TPSA package:
sincos_quaternion(::IsTPS, x) = TPSAInterface.sincosq(x)
sincos_quaternion_pm(::IsTPS, x) = (sincos_quaternion(x)..., sincos_quaternion(-x)...)

#= OLD FUNCTION:
"""
This function computes sin(sqrt(x))/sqrt(x) and cos(sqrt(x)), which are both 
necessary for exponentiating a rotation vector into a quaternion.
"""
function sincos_quaternion(x::TPS{T}) where {T}
  ε = eps(T)
  N_max = 100
  N = 1
  conv = false
  y = one(x)
  prev_sin = one(x)
  prev_cos = one(x)
  result_sin = one(x)
  result_cos = one(x)
  #sq = one(x)
  # Using FastTPSA! for the following makes other kernels run out of temps
  @FastTPSA begin
    if x < ε
      while !conv && N < N_max
        y = -y*x/((2*N)*(2*N - 1))
        result_sin = prev_sin + y/(2*N + 1)
        result_cos = prev_cos + y
        N += 1
        conv = (normTPS(result_sin - prev_sin) < ε && normTPS(result_cos - prev_cos) < ε)
        prev_sin = result_sin
        prev_cos = result_cos
      end
    else
      conv = true
      sq = sqrt(x)
      result_sin, result_cos = sincos(sq)
      result_sin = result_sin/sq
    end
  end
  if !conv
    @warn "sincos_quaternion convergence not reached in $N_max iterations"
  end
  return result_sin, result_cos
end
=#

"""
This function computes exp(-i/2 v⋅σ) as a quaternion, where σ is the 
vector of Pauli matrices. If compute is false, it returns the identity quaternion.
"""
function expq(v, compute)
  n2 = @FastTPSA (v[1]*v[1] + v[2]*v[2] + v[3]*v[3])/4
  n2_0 = zero(n2)
  s, c = sincos_quaternion(vifelse(compute, n2, n2_0))
  s = vifelse(compute, s, n2_0)
  return (c, s*v[1]/2, s*v[2]/2, s*v[3]/2)
end


"""
    quat_mul(q1, q20, q2x, q2y, q2z) -> q3 = q1*q2

Quaternion multiplication`q1 * q2` where `q2 = [q20, q2x, q2y, q2z]`.
This form of `quat_mul` is used when the quaternions are particle (spin) coordinates and is needed
with SIMD-parallelized tracking. In Float32 and Float16 the quaternions must be unit quaternions:
the product is renormalized to `|q3| = 1`.
"""
function quat_mul(q1, q20, q2x, q2y, q2z)
  a3, b3, c3, d3 = quat_mul(q1, (q20, q2x, q2y, q2z))
  # Float32/Float16: rounding changes |q|^2 by a fraction of eps per rotation, with the same sign
  # turn after turn (the same rotations), so |q| of a spin would drift linearly with the number of
  # turns. Renormalize with one Newton step of 1/sqrt(n) about 1 (no sqrt or division), also for
  # Vecs and Duals of Float32/Float16 (the values as for Float32; a derivative loses its component
  # along q, which is zero for a unit quaternion). Float64, its Vecs and Duals, and TPS unchanged
  # (the condition is resolved at compile time)
  if base_type(typeof(a3)) <: Union{Float32,Float16}
    f = (3 - (a3*a3 + b3*b3 + c3*c3 + d3*d3))/2
    return (a3*f, b3*f, c3*f, d3*f)
  end
  return (a3, b3, c3, d3)
end


"""
    quat_mul(q1, q2) -> q3 = q1*q2

Quaternion multiplication`q1 * q2`, not renormalized in Float32 (it also builds the rotations of
the orbit coordinates, e.g. `rot_quaternion`).

Also see `quat_mul(q1, q20, q2x, q2y, q2z)` which iss the form of `quat_mul` that is used when 
the quaternions are particle (spin) coordinates and is needed with SIMD-parallelized tracking.
"""
function quat_mul(q1, q2)
  a1, b1, c1, d1 = q1[Q0], q1[QX], q1[QY], q1[QZ]
  a2, b2, c2, d2 = q2[Q0], q2[QX], q2[QY], q2[QZ]
  @FastTPSA begin
    a3 = a1*a2 - b1*b2 - c1*c2 - d1*d2
    b3 = a1*b2 + b1*a2 + c1*d2 - d1*c2
    c3 = a1*c2 - b1*d2 + c1*a2 + d1*b2
    d3 = a1*d2 + b1*c2 - c1*b2 + d1*a2
  end
  return (a3, b3, c3, d3)
end


@inline quat_inv(q) = (q[Q0], -q[QX], -q[QY], -q[QZ])



"""
    function quat_rotate(r, q) -> rotated_r

Rotates vector `r` using quaternion `q`.
"""
@inline function quat_rotate(r, q)

  w11 = 1 - 2*(q[QY]*q[QY] + q[QZ]*q[QZ])
  w12 =     2*(q[QX]*q[QY] - q[QZ]*q[Q0])
  w13 =     2*(q[QX]*q[QZ] + q[QY]*q[Q0])

  w21 =     2*(q[QX]*q[QY] + q[QZ]*q[Q0])
  w22 = 1 - 2*(q[QX]*q[QX] + q[QZ]*q[QZ])
  w23 =     2*(q[QY]*q[QZ] - q[QX]*q[Q0])

  w31 =     2*(q[QX]*q[QZ] - q[QY]*q[Q0])
  w32 =     2*(q[QY]*q[QZ] + q[QX]*q[Q0])
  w33 = 1 - 2*(q[QX]*q[QX] + q[QY]*q[QY])

  return (w11*r[1] + w12*r[2] + w13*r[3],
          w21*r[1] + w22*r[2] + w23*r[3],
          w31*r[1] + w32*r[2] + w33*r[3])
end


"""
    function quat_rotate_diff(r, q) -> rotated_r - r

Returns `quat_rotate(r, q) .- r` for a unit quaternion `q = (q0, u)` as
`2*q0*(u × r) + 2*u × (u × r)`, without the cancellation of the difference when the rotation
is small (an error ~eps*|u|*|r| instead of ~eps*|r|).
"""
@inline function quat_rotate_diff(r, q)
  ux, uy, uz = q[QX], q[QY], q[QZ]
  cx = uy*r[3] - uz*r[2]
  cy = uz*r[1] - ux*r[3]
  cz = ux*r[2] - uy*r[1]
  return (2*(q[Q0]*cx + uy*cz - uz*cy),
          2*(q[Q0]*cy + uz*cx - ux*cz),
          2*(q[Q0]*cz + ux*cy - uy*cx))
end


"""
    rot_quat(axis, angle) -> q

Calculates rotation quaternion from axis and angle.
It is assumed that the axis is properly normalized.

## Arguments
- `axis`      Three vector axis.
- `angle`     Rotation angle.

# Returns
- `q`    quaternion 4-vector.
"""
function rot_quat(axis, angle)
  s = sin(angle/2)
  return (cos(angle/2), s*axis[1], s*axis[2], s*axis[3])
end


"""
  rot_quaternion(x_rot, y_rot, z_rot)

Constructs a rotation quaternion based on the given Bryan-Tait angles.

Bmad/SciBmad follows the MAD convention of applying z, x, y rotations in that order.

The inverse quaternion reverses the order of operations and their signs.


Arguments:
- `x_rot::Number`: Rotation angle around the x-axis.
- `y_rot::Number`: Rotation angle around the y-axis.
- `z_rot::Number`: Rotation angle around the z-axis.

"""
function rot_quaternion(x_rot, y_rot, z_rot)
  qz = (cos(z_rot/2), 0, 0, sin(z_rot/2))
  qx = (cos(x_rot/2), sin(x_rot/2), 0, 0)
  qy = (cos(y_rot/2), 0, sin(y_rot/2), 0)
  q = quat_mul(qx, qz)
  q = quat_mul(qy, q)
  return (q[Q0], q[QX], q[QY], q[QZ])
end

# Inverse rotation quaternion
function inv_rot_quaternion(x_rot, y_rot, z_rot)
  qz = (cos(z_rot/2), 0, 0, -sin(z_rot/2))
  qx = (cos(x_rot/2), -sin(x_rot/2), 0, 0)
  qy = (cos(y_rot/2), 0, -sin(y_rot/2), 0)
  q = quat_mul(qx, qy)
  q = quat_mul(qz, q)
  return (q[Q0], q[QX], q[QY], q[QZ])
end
