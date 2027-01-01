# Straight from SIMD.jl:
@inline vifelse(v::Bool, v1::SIMD.Vec{N, T}, v2::SIMD.Vec{N, T}) where {N, T} = SIMD.vifelse(v, v1, v2)
@inline vifelse(v::Bool, v1::SIMD.Vec{N, T}, v2::SIMD.ScalarTypes) where {N, T} = SIMD.vifelse(v, v1, v2)
@inline vifelse(v::Bool, v1::SIMD.ScalarTypes, v2::SIMD.Vec{N, T}) where {N, T} = SIMD.vifelse(v, v1, v2)
@inline vifelse(v::Bool, v1::T, v2::T) where {T} = SIMD.vifelse(v, v1, v2)
@inline vifelse(v::SIMD.Vec{N, Bool}, v1::SIMD.Vec{N, T}, v2::SIMD.Vec{N, T}) where {N, T} = SIMD.vifelse(v, v1, v2)
@inline vifelse(v::SIMD.Vec{N, Bool}, v1::T2, v2::SIMD.Vec{N, T}) where {N, T, T2 <:SIMD.ScalarTypes} = SIMD.vifelse(v, v1, v2)
@inline vifelse(v::SIMD.Vec{N, Bool}, v1::SIMD.Vec{N, T}, v2::T2) where {N, T, T2 <:SIMD.ScalarTypes} = SIMD.vifelse(v, v1, v2)
# One that probably should be in SIMD but isn't (?)
@inline vifelse(v::SIMD.Vec{N, Bool}, v1::T, v2::T) where {N,T<:SIMD.ScalarTypes} = vifelse(v, SIMD.Vec{N,T}(v1), SIMD.Vec{N,T}(v2))
# Fallback for type unstable:
@inline vifelse(v::Union{Bool,SIMD.Vec{N, Bool}}, v1, v2) where {N} = ifelse(v, v1, v2)

# The number that x carries without its derivatives: the value of a Dual (of a nested one too), the
# scalar part of a TPS, and any other x itself. For the conditions of the kernels where the derivatives
# must not decide: Duals and TPSs compare them when the values are equal, so e.g. a particle exactly on an
# aperture would be lost as a Dual but not as the number
@inline scalar(x) = scalar(is_tps(x), x)
@inline scalar(x::ForwardDiff.Dual) = scalar(ForwardDiff.value(x))
@inline scalar(::IsNotTPS, x) = x
@inline scalar(::IsTPS, x) = TPSAInterface.scalar(x)

# x where c, else one or zero: the one or zero of a TPS is only made if it is needed
@inline vifelse_one(c, x) = vifelse_one(is_tps(x), c, x)
@inline vifelse_one(::IsNotTPS, c, x) = vifelse(c, x, one(x))
@inline vifelse_one(::IsTPS, c, x) = c ? x : one(x)
@inline vifelse_zero(c, x) = vifelse_zero(is_tps(x), c, x)
@inline vifelse_zero(::IsNotTPS, c, x) = vifelse(c, x, zero(x))
@inline vifelse_zero(::IsTPS, c, x) = c ? x : zero(x)


# sincu and sinhcu are TPSAInterface's (numbers and TPSs); here their methods for SIMD vectors,
# with the same series as the numbers' lane by lane
function sincu(x::SIMD.Vec)
  # Taylor series through x^8 for |x| < 0.1: its error x^10/39916800 is below eps(Float64)/2,
  # and its derivatives (ForwardDiff) stay accurate where those of sin(x)/x cancel
  x2 = x*x
  s = 1 - x2/6*(1 - x2/20*(1 - x2/42*(1 - x2/72)))
  all(abs(x) < one(x)/10) && return s  # (a Vec: without the vector sin)
  return vifelse(abs(x) < one(x)/10, s, sin(x)/x)
end


"""
    one_sincu(x)

Compute ``1 - \\operatorname{sincu}(x) = 1 - \\sin(x) / x`` with accuracy near the origin.
"""
one_sincu(x) = one_sincu(is_tps(x), x)
function one_sincu(::IsNotTPS, x)
  # Taylor series through x^24 for |x| < 2: its error x^26/27! is below 2e-20 relative to the
  # result, where 1 - sin(x)/x cancels (by a factor 6 at 1, 1.8 at 2). Against BigFloat (Float64
  # and Float32): at most 1.7 eps in the series, 0.9 above 2. When every |x| < 1/4 (bends,
  # particle angles) through x^12 (error below 1e-18 relative)
  x2 = x*x
  all(abs(x) < one(x)/4) && return x2*(one(x)/6)*(1 - x2*(one(x)/20)*(1 - x2*(one(x)/42)*
    (1 - x2*(one(x)/72)*(1 - x2*(one(x)/110)*(1 - x2*(one(x)/156))))))
  s = x2*(one(x)/6)*(1 - x2*(one(x)/20)*(1 - x2*(one(x)/42)*(1 - x2*(one(x)/72)*
      (1 - x2*(one(x)/110)*(1 - x2*(one(x)/156)*(1 - x2*(one(x)/210)*(1 - x2*(one(x)/272)*
      (1 - x2*(one(x)/342)*(1 - x2*(one(x)/420)*(1 - x2*(one(x)/506)*(1 - x2*(one(x)/600))))))))))))
  all(abs(x) < 2*one(x)) && return s
  return vifelse(abs(x) < 2*one(x), s, 1 - sin(x)/x)
end
# As atanc: both branches are computed, and a truncated series gives wrong high-order coefficients.
# The scalar part of 1 - sincu(x) cancels as above: it is the one of the scalar
one_sincu(::IsTPS, x) = (t = 1 - sincu(x); TPSAInterface.seti!(t, one_sincu(scalar(x)), 0); t)


function sinhcu(x::SIMD.Vec)
  # Taylor series through x^8 for |x| < 0.1, as in sincu
  x2 = x*x
  s = 1 + x2/6*(1 + x2/20*(1 + x2/42*(1 + x2/72)))
  all(abs(x) < one(x)/10) && return s
  return vifelse(abs(x) < one(x)/10, s, sinh(x)/x)
end


"""
    one_sinhcu(x)

Compute ``1 - \\operatorname{sinhcu}(x) = 1 - \\sinh(x) / x`` with accuracy near the origin.
"""
one_sinhcu(x) = one_sinhcu(is_tps(x), x)
function one_sinhcu(::IsNotTPS, x)
  # As one_sincu, with the signs of sinh (cancels by a factor 6.7 at 1, 2.2 at 2; against BigFloat
  # at most 1.9 eps in the series, 2.6 above 2)
  x2 = x*x
  all(abs(x) < one(x)/4) && return -x2*(one(x)/6)*(1 + x2*(one(x)/20)*(1 + x2*(one(x)/42)*
    (1 + x2*(one(x)/72)*(1 + x2*(one(x)/110)*(1 + x2*(one(x)/156))))))
  s = -x2*(one(x)/6)*(1 + x2*(one(x)/20)*(1 + x2*(one(x)/42)*(1 + x2*(one(x)/72)*
      (1 + x2*(one(x)/110)*(1 + x2*(one(x)/156)*(1 + x2*(one(x)/210)*(1 + x2*(one(x)/272)*
      (1 + x2*(one(x)/342)*(1 + x2*(one(x)/420)*(1 + x2*(one(x)/506)*(1 + x2*(one(x)/600))))))))))))
  all(abs(x) < 2*one(x)) && return s
  return vifelse(abs(x) < 2*one(x), s, 1 - sinh(x)/x)
end
one_sinhcu(::IsTPS, x) = (t = 1 - sinhcu(x); TPSAInterface.seti!(t, one_sinhcu(scalar(x)), 0); t)


"""
    atanc(x)

Compute ``\\operatorname{atanc}(x) = \\arctan(x) / x`` with accuracy near the origin.
"""
atanc(x) = atanc(is_tps(x), x)
function atanc(::IsNotTPS, x)
  # Taylor series through x^14 for |x| < 0.05: its error x^16/17 is below eps(Float64)/2
  x2 = x*x
  s = 1 - x2*(one(x)/3 - x2*(one(x)/5 - x2*(one(x)/7 - x2*(one(x)/9 - x2*(one(x)/11 -
      x2*(one(x)/13 - x2*(one(x)/15)))))))
  all(abs(x) < one(x)/20) && return s  # (a Vec: without the vector atan)
  return vifelse(abs(x) < one(x)/20, s, atan(x)/x)
end
# Both branches above are computed, and dividing by a TPS with a zero scalar part is an error.
# For a TPS, exactly: atan(x) = asin(x/r), r = sqrt(1 + x^2), with TPSAInterface's asin(x)/x
atanc(::IsTPS, x) = (r = sqrt(1 + x*x); asincu(x/r)/r)


# (Vecs of Float32, Float64: VecMath's atan(y, x))
function atan2(y, x)
  return atan(y, x)
end


# The exact bend evaluates asin, sincos, atan2 and sin per particle step. When the argument of
# every particle is small, a Taylor series is used instead (truncation below 1e-16 relative; one
# compare, plus one reduction for a Vec).
# Only for floats and Vecs of them: TPS and Duals keep the functions, whose derivatives of every
# order are exact (a series truncated at x^11 gives wrong high-order TPS coefficients)
const SeriesTypes = Union{AbstractFloat, SIMD.Vec{<:Any,<:AbstractFloat}}

asin_s(x) = asin(x)
function asin_s(x::SeriesTypes)
  # Through x^11 for |x| < 0.05
  all(abs(x) < one(x)/20) || return asin(x)
  x2 = x*x
  return x*(1 + x2*(one(x)/6 + x2*(3*one(x)/40 + x2*(5*one(x)/112 + x2*(35*one(x)/1152 +
         x2*(63*one(x)/2816))))))
end

sincos_s(x) = sincos(x)
function sincos_s(x::SeriesTypes)
  # Through x^9 (sin) and x^10 (cos) for |x| < 0.1
  all(abs(x) < one(x)/10) || return sincos(x)
  x2 = x*x
  s = x*(1 - x2*(one(x)/6)*(1 - x2*(one(x)/20)*(1 - x2*(one(x)/42)*(1 - x2*(one(x)/72)))))
  c = 1 - x2*(one(x)/2)*(1 - x2*(one(x)/12)*(1 - x2*(one(x)/30)*(1 - x2*(one(x)/56)*
      (1 - x2*(one(x)/90)))))
  return s, c
end

sin_s(x) = sin(x)
sin_s(x::SeriesTypes) = all(abs(x) < one(x)/10) ? first(sincos_s(x)) : sin(x)

atan2_s(y, x) = atan2(y, x)
function atan2_s(y::T, x::T) where {T<:SeriesTypes}
  # atan(y/x) through (y/x)^11 for x > 0 and |y/x| < 0.05
  r = y/x
  all((x > 0) & (abs(r) < one(r)/20)) || return atan2(y, x)
  r2 = r*r
  return r*(1 - r2*(one(r)/3 - r2*(one(r)/5 - r2*(one(r)/7 - r2*(one(r)/9 - r2*(one(r)/11))))))
end

# log(1 + x) without the cancellation of 1 + x near 0 (log1p, for a Vec lane by lane). As asin_s,
# a series when every |x| < 0.1: 2*atanh(s), s = x/(2 + x), through s^11 (truncation below 4e-17
# relative; BigFloat: 1.8 eps). A TPS takes log(1 + x), whose scalar part cancels: it is
# the one of the scalar (Duals and Metal's Float32 have log1p)
log1p_s(x) = log1p_s(is_tps(x), x)
log1p_s(::IsNotTPS, x) = log1p(x)
function log1p_s(x::SeriesTypes)
  all(abs(x) < one(x)/10) || return log1p(x)
  s = x/(2 + x)
  s2 = s*s
  return 2*s*(1 + s2*(one(x)/3 + s2*(one(x)/5 + s2*(one(x)/7 + s2*(one(x)/9 +
         s2*(one(x)/11))))))
end
log1p_s(::IsTPS, x) = (t = log(1 + x); TPSAInterface.seti!(t, log1p(scalar(x)), 0); t)


"""
    one_cos_norm(x)

Function to calculate `(1 - cos(x)) / x^2` to machine precision.
This is useful if angle can be near zero where the direct evaluation of 
`(1 - cos(x)) / x^2` is inaccurate.
"""
one_cos_norm(x) = sincu(x/2)^2/2
