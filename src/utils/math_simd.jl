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


# sinc/sincu is zero when the real part is Inf and imag is finite
isinf_real(x::Real) = isinf(x)
isinf_real(x::Number) = isinf(real(x)) && isfinite(imag(x))

# sinhc/sinhcu is zero when the imag part is Inf and real is finite
isinf_imag(x::Real) = false
isinf_imag(x::Number) = isfinite(real(x)) && isinf(imag(x))


"""
    sincu(x)

Compute the unnormalized sinc function ``\\operatorname{sincu}(x) = \\sin(x) / (x)`` 
with accuracy near the origin.
"""
function sincu(x)
  # Taylor series through x^8 for |x| < 0.1: its error x^10/39916800 is below eps(Float64)/2,
  # and its derivatives (ForwardDiff) stay accurate where those of sin(x)/x cancel
  x2 = x*x
  s = 1 - x2/6*(1 - x2/20*(1 - x2/42*(1 - x2/72)))
  all(abs(x) < one(x)/10) && return s  # (a Vec: sin runs lane by lane)
  return vifelse(abs(x) < one(x)/10, s, sin(x)/x)
end


"""
    one_sincu(x)

Compute ``1 - \\operatorname{sincu}(x) = 1 - \\sin(x) / x`` with accuracy near the origin.
"""
function one_sincu(x)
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
one_sincu(x::TPS) = (t = 1 - sincu(x); t[0] = one_sincu(GTPSA.scalar(x)); t)


"""
    sinhcu(x)

Compute the unnormalized sinhc function ``\\operatorname{sinhcu}(x) = \\sinh(x) / (x)`` 
with accuracy near the origin.
"""
function sinhcu(x)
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
function one_sinhcu(x)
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
one_sinhcu(x::TPS) = (t = 1 - sinhcu(x); t[0] = one_sinhcu(GTPSA.scalar(x)); t)


"""
    atanc(x)

Compute ``\\operatorname{atanc}(x) = \\arctan(x) / x`` with accuracy near the origin.
"""
function atanc(x)
  # Taylor series through x^14 for |x| < 0.05: its error x^16/17 is below eps(Float64)/2
  x2 = x*x
  s = 1 - x2*(one(x)/3 - x2*(one(x)/5 - x2*(one(x)/7 - x2*(one(x)/9 - x2*(one(x)/11 -
      x2*(one(x)/13 - x2*(one(x)/15)))))))
  return vifelse(abs(x) < one(x)/20, s, atan(x)/x)
end
# Both branches above are computed, and GTPSA aborts dividing by a TPS with a zero scalar part.
# For a TPS, exactly: atan(x) = asin(x/r), r = sqrt(1 + x^2), with GTPSA's asin(x)/x
atanc(x::TPS) = (r = sqrt(1 + x*x); GTPSA.asincu(x/r)/r)


function atan2(y, x)
  return atan(y, x)
end


@generated function atan2(y::SIMD.Vec{N, T}, x::SIMD.Vec{N, T}) where {N, T}
  p = T(pi)
  hp = T(pi/2)
  n = T(NaN)
  return quote
    arctan = atan(y/x)
    return vifelse(x > 0, arctan,
           vifelse((x < 0)  & (y >= 0),  arctan + SIMD.Vec{N, T}($p),
           vifelse((x < 0)  & (y < 0),   arctan - SIMD.Vec{N, T}($p),
           vifelse((x == 0) & (y > 0),   SIMD.Vec{N, T}($hp),
           vifelse((x == 0) & (y < 0),   SIMD.Vec{N, T}(-$hp),
           vifelse((x == 0) & (y == 0),  SIMD.Vec{N, T}(0), 
           SIMD.Vec{N, T}($n)))))))
  end
end


# The exact bend evaluates asin, sincos, atan2 and sin per particle step, which do not vectorize
# (SIMD Vecs run them lane by lane). When the argument of every particle is small, a Taylor series
# is used instead (truncation below 1e-16 relative; one compare, plus one reduction for a Vec).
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
# relative; BigFloat: 1.8 eps). A TPS takes GTPSA's log(1 + x), whose scalar part cancels: it is
# the one of the scalar (Duals and Metal's Float32 have log1p)
log1p_s(x) = log1p(x)
function log1p_s(x::SeriesTypes)
  all(abs(x) < one(x)/10) || return _log1p(x)
  s = x/(2 + x)
  s2 = s*s
  return 2*s*(1 + s2*(one(x)/3 + s2*(one(x)/5 + s2*(one(x)/7 + s2*(one(x)/9 +
         s2*(one(x)/11))))))
end
_log1p(x) = log1p(x)
_log1p(x::SIMD.Vec{N}) where {N} = SIMD.Vec(ntuple(j -> log1p(x[j]), Val(N)))
log1p_s(x::TPS) = (t = log(1 + x); t[0] = log1p(GTPSA.scalar(x)); t)


# Copy-pasted from sincc in bmad-ecosystem
function sincuc(x) 
  c0 = 1//6
  c1 = -1//120
  c2 = 1//5040
  c3 = -1//362880
  x2 = x^2
  return vifelse(abs(x) >= 1//10, (x-sin(x))/x^3, c0+x2*(c1+x2*(c2+x2*c3)))
end

"""
    one_cos_norm(x)

Function to calculate `(1 - cos(x)) / x^2` to machine precision.
This is useful if angle can be near zero where the direct evaluation of 
`(1 - cos(x)) / x^2` is inaccurate.
"""
one_cos_norm(x) = sincu(x/2)^2/2

#=
"""
This function computes J_0(sqrt(x)) and J_1(sqrt(x))/sqrt(x), which are 
necessary for tracking through a cylindrical pillbox cavity.
"""
@inline function bessel01_RF(x)
  threshold = 2.9e-7 # sqrt(64*eps(Float64))
  sq = sqrt(x)
  b0_out = besselj(0, sq)
  b1 = besselj(1, sq)
  b1 = b1/sq
  b1_out = ifelse(x > threshold, b1, 1/2-x/16)
  return b0_out, b1_out
end


"""
This function computes J_0(sqrt(x)) and J_1(sqrt(x))/sqrt(x), which are 
necessary for tracking through a cylindrical pillbox cavity.
"""
@inline function bessel01_RF(x::SIMD.Vec{N, T}) where {N, T}
  threshold = 2.9e-7 # sqrt(64*eps(Float64))
  sq = sqrt(x)
  b0_out = SIMDMathFunctions.vmap(besselj0, sq)
  b1 = SIMDMathFunctions.vmap(besselj1, sq)
  b1 = b1/sq
  b1_out = vifelse(x > threshold, b1, 1/2-x/16)
  return b0_out, b1_out
end


"""
This function computes J_0(sqrt(x)) and J_1(sqrt(x))/sqrt(x), which are 
necessary for tracking through a cylindrical pillbox cavity.
"""
function bessel01_RF(x::TPS{T}) where {T}
  ε = eps(T)
  N_max = 100
  N = 1
  conv0 = false
  conv1 = false
  y = one(x)
  prev0 = one(x)
  prev1 = one(x)
  result0 = one(x)
  result1 = one(x)/2
  @FastGTPSA begin
    while !(conv0 && conv1) && N < N_max
      y = -y*x/(4*N*N)
      result0 = result0 + y
      result1 = result1 + y/(2*(N + 1))
      N += 1
      if normTPS(result0 - prev0) < ε
        conv0 = true
      end
      if normTPS(result1 - prev1) < ε
        conv1 = true
      end
      prev0 = result0
      prev1 = result1
    end
  end
  if N == N_max
    @warn "bessel01_RF convergence not reached in $N_max iterations"
  end
  return result0, result1
end
=#