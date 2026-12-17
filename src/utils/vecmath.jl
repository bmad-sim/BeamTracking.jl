# Vector math: sin, cos, sincos, asin, acos, atan (also atan(y, x)), exp, sinh, cosh, tanh and log
# of SIMD.Vec{N,Float64} and SIMD.Vec{N,Float32}, as methods of Base's functions, so that the
# transcendental functions of the kernels run vectorized for every lane width and CPU.
#
# Why: SIMDMathFunctions (SLEEFPirates on VectorizationBase) decided in Julia code, from
# HostCPUFeatures, how to split a vector and whether to use FMA. In a package image built for
# several CPUs (JULIA_CPU_TARGET, as the conda distribution must) HostCPUFeatures freezes that to
# generic x86 (16-byte vectors, no FMA), which made these functions 2.3-4.4x slower on every CPU.
# Here they work on plain SIMD.jl vectors, which LLVM splits for each CPU clone of the image, and
# the FMA path is chosen per clone (_has_fma).
#
# Sources: SLEEFPirates 0.6.46 (SLEEF's u10 algorithms: src/trig.jl, hyp.jl, log.jl, priv.jl)
# and VectorizationBase 0.21.74 (src/special/double.jl, exp.jl), which SIMDMathFunctions 0.1.3
# called; SLEEF's xexp and xexpf (sleefsimddp.c, sleefsimdsp.c) for exp, xatan2_u1 and xatan2f_u1
# for atan(y, x). Each helper names what it ports.
#
# Decisions:
# - Strict IEEE operations, no fast-math flags (VectorizationBase's carry `nsz contract`, so
#   LLVM fused some of their error terms). `muladd` (fused where the CPU clone has FMA) where
#   today's code fused: the polynomials, the low parts of the double-double products and
#   reciprocals, the last product of the quotient in tanh and the quadrants; also in exact
#   products of the reductions (the same either way).
# - Polynomials by Horner: SLEEFPirates' `estrin` is Horner for a vector wider than a register
#   (Vec{8,Float64} on AVX2), Estrin otherwise (the narrower remainder lanes, AVX-512).
# - Exact products by `fma` where the CPU clone has FMA, otherwise by VectorizationBase's
#   formulas without FMA (Dekker's product of halves split by truncation; what the distribution
#   ran). The Float64 split leaves up to 27 bits in each low part, so lx*ly can round: that path
#   is as accurate (the same ulp class) but not bitwise equal to the FMA path.
# - Large arguments: sin, cos and sincos beyond 2^32 (Float64) and 2^15 (Float32), where the
#   reduction exceeds 1 ulp, take Base's functions per lane (NaN for ±Inf, where Base throws).
# Deviations from the results of SIMDMathFunctions on x86 with AVX2 and FMA (Vec{8,Float64},
# Vec{16,Float32}), measured against MPFR (Float64) and Base's Float64 functions (Float32):
# - Bitwise equal apart from exp and the cases below: Float64 on dense sets (>= 2^24
#   points per function; for the trig functions also 2^22 near the quadrant ties), Float32 on
#   all 2^32 inputs; Julia 1.10 and 1.13 on the CPUs measured (AMD EPYC 7763 and 9V74, Intel
#   i7-8700B). SIMDMathFunctions' Float32 asin changed with the CPU (25 of 2^32 lanes apart on
#   the i7-8700B); these functions give the same results on every CPU with FMA measured, x86
#   and ARM, apart from NaN payloads and Base's results beyond the trig limits.
# - ARM: on Neoverse-N2 equal to SIMDMathFunctions in the same cases as on x86. In code built
#   for apple-m1, LLVM fused more of SIMDMathFunctions' `contract` operations (up to 1.7 ulp).
# - Float32 exp is SLEEF's u10 xexpf (<= 0.99 ulp; VectorizationBase's was 2.63 ulp). Where both
#   are normal they differ in 1.4% of the inputs in (-104, 89) (12-23% per unit interval with
#   1 <= |x| <= 88, 0.5% in (-1, 1)), by at most 3 ulp. Below x = -87.3366, where
#   VectorizationBase returned 0, the results are subnormal (<= 0.751 ulp).
# - Float64 exp is SLEEF's u10 xexp (<= 0.86 ulp with and without FMA; VectorizationBase's was
#   1.248 ulp). They differ in 27% of the inputs in (EXP_MIN, EXP_MAX) (0.001% for |x| <= 1e-3),
#   by 1 ulp; the subnormal results (Base's) are unchanged.
# - The narrower vectors (remainder lanes) ran Estrin in SLEEFPirates (Float64 sin, cos, sinh,
#   cosh, asin, acos, atan; Float32 asin, acos, atan): up to 2.6% of the lanes (cos) differed
#   there from the full width, by 1 ulp, all below 1 ulp. Here every width, one lane included,
#   gives the results of the full width on the same CPU (on each path: with FMA, and without,
#   whose results differ), but for the sign of a NaN from Float64 sin and sincos of NaN (LLVM
#   leaves the quadrant of NaN open). With AVX-512 the full width was Estrin too, Float64 exp
#   another algorithm (<= 1.12 ulp), and log (NaN from 1.5*2^127 and 1.5*2^1023) and Float32
#   exp (wrong beyond |x| ~ 8e7) were broken.
# - Beyond the trig limits, today's results were wrong (NaN, or far outside [-1, 1]: Float64
#   sin(1e20) = -6.3e54, Float32 sin(2.7e11) = 4.4e28).
# - Special values (as Base): asin, atan, sinh, tanh of +0 are +0 (were -0); acos(±0) = pi/2
#   (was -pi/2); atan(±Inf) = ±pi/2 (was NaN); tanh(NaN) = NaN (was ±1); sin(-0) = -0 (was
#   +0); Float64 exp with subnormal results (was 0) and sinh, cosh between SLEEF's overflow and
#   the real one (were Inf) from Base per lane (up to 1.91 ulp Float64, 2.42 Float32, 2.71
#   without FMA: Base's own error).
# - atan(y, x) is new (BeamTracking's atan2 of vectors was atan(y/x) shifted by ±pi: up to 1.6
#   ulp, +pi for atan(-0, x < 0), +0 for atan(-0, +0) and atan(±0, -0), NaN for atan(±Inf,
#   ±Inf)); zeros, infinities and NaN as Base.
# - SIMDMathFunctions also had tan, asinh, acosh, atanh, log1p, expm1, cbrt, exp10 and hypot (now
#   Base's per lane, NaN where Base throws) and ^, exp2, log2, log10 (now SIMD.jl's: LLVM
#   intrinsics, the C library per lane). If SIMDMathFunctions is loaded too, its methods (for
#   Vec{N,Float64} and Vec{N,Float32}) take precedence over these.
module VecMath

using SIMD

# Double-double numbers (VectorizationBase src/special/double.jl)
struct Double{V}
  hi::V
  lo::V
end
@inline val(x::Double) = x.hi + x.lo
@inline vdouble(::Type{V}, x::Double) where {V} = Double(V(x.hi), V(x.lo)) # constant in all lanes
@inline Base.:-(x::Double) = Double(-x.hi, -x.lo)
@inline Base.flipsign(x::Double, y::Vec) = Double(flipsign(x.hi, y), flipsign(x.lo, y))
@inline SIMD.vifelse(m::Vec{N,Bool}, x::Double, y::Double) where {N} =
  Double(vifelse(m, x.hi, y.hi), vifelse(m, x.lo, y.lo))

# Whether the CPU clone of the compiled code has FMA (a compile-time constant per clone)
@inline _has_fma(::Type{T}) where {T} = Core.Intrinsics.have_fma(T)

# VectorizationBase trunclo, splitprec: x = hx + lx, hx the upper 26 (Float64) or 12 (Float32)
# significand bits. Float32: both parts have <= 12 bits, so products of parts are exact; Float64:
# lx can have 27 bits, so lx*ly can round
@inline function splitprec(x::Vec{N,Float64}) where {N}
  hx = reinterpret(Vec{N,Float64}, reinterpret(Vec{N,UInt64}, x) & 0xffff_ffff_f800_0000)
  hx, x - hx
end
@inline function splitprec(x::Vec{N,Float32}) where {N}
  hx = reinterpret(Vec{N,Float32}, reinterpret(Vec{N,UInt32}, x) & 0xffff_f000)
  hx, x - hx
end

# VectorizationBase dnormalize, scale, dadd, dsub (|x| >= |y|), dadd2 (two-sum, any order)
@inline function dnormalize(x::Double)
  r = x.hi + x.lo
  Double(r, (x.hi - r) + x.lo)
end
@inline scale(x::Double, s) = Double(s * x.hi, s * x.lo)
@inline function dadd(x, y)
  s = x + y
  Double(s, (x - s) + y)
end
@inline function dadd(x, y::Double)
  s = x + y.hi
  Double(s, ((x - s) + y.hi) + y.lo)
end
@inline function dadd(x::Double, y)
  s = x.hi + y
  Double(s, ((x.hi - s) + y) + x.lo)
end
@inline function dadd(x::Double, y::Double)
  s = x.hi + y.hi
  Double(s, (((x.hi - s) + y.hi) + y.lo) + x.lo)
end
@inline function dsub(x, y)
  s = x - y
  Double(s, (x - s) - y)
end
@inline function dsub(x::Double, y::Double)
  s = x.hi - y.hi
  Double(s, (((x.hi - s) - y.hi) - y.lo) + x.lo)
end
@inline function dadd2(x, y)
  s = x + y
  v = s - x
  Double(s, (x - (s - v)) + (y - v))
end
@inline function dadd2(x, y::Double)
  s = x + y.hi
  v = s - x
  Double(s, (x - (s - v)) + (y.hi - v) + y.lo)
end
@inline dadd2(x::Double, y) = dadd2(y, x)

# VectorizationBase dmul, dsqu, dsqrt, ddiv, drec: Val(true) with fma, Val(false) its formulas
# without FMA (sums of four and five terms grouped as its @ieee macro does)
@inline function dmul(x::Vec, y::Vec, ::Val{true})
  z = x * y
  Double(z, fma(x, y, -z))
end
@inline function dmul(x::Vec, y::Vec, ::Val{false})
  hx, lx = splitprec(x)
  hy, ly = splitprec(y)
  z = x * y
  Double(z, (((hx * hy - z) + lx * hy + hx * ly) + lx * ly))
end
@inline function dmul(x::Double, y::Vec, ::Val{true})
  z = x.hi * y
  Double(z, muladd(x.lo, y, fma(x.hi, y, -z)))
end
@inline function dmul(x::Double, y::Vec, ::Val{false})
  hx, lx = splitprec(x.hi)
  hy, ly = splitprec(y)
  z = x.hi * y
  Double(z, ((hx * hy - z) + lx * hy) + ((hx * ly + lx * ly) + x.lo * y))
end
@inline dmul(x::Vec, y::Double, fm::Val) = dmul(y, x, fm)
@inline function dmul(x::Double, y::Double, ::Val{true})
  z = x.hi * y.hi
  Double(z, muladd(x.lo, y.hi, muladd(x.hi, y.lo, fma(x.hi, y.hi, -z))))
end
@inline function dmul(x::Double, y::Double, ::Val{false})
  hx, lx = splitprec(x.hi)
  hy, ly = splitprec(y.hi)
  z = x.hi * y.hi
  Double(z, (((hx * hy - z) + lx * hy + hx * ly) + lx * ly) + x.hi * y.lo + x.lo * y.hi)
end
@inline function dsqu(x::Vec, ::Val{true})
  z = x * x
  Double(z, fma(x, x, -z))
end
@inline function dsqu(x::Vec, ::Val{false})
  hx, lx = splitprec(x)
  z = x * x
  Double(z, (hx * hx - z) + lx * (hx + hx) + lx * lx)
end
@inline function dsqu(x::Double, ::Val{true})
  z = x.hi * x.hi
  Double(z, muladd(x.hi, x.lo + x.lo, fma(x.hi, x.hi, -z)))
end
@inline function dsqu(x::Double, ::Val{false})
  hx, lx = splitprec(x.hi)
  z = x.hi * x.hi
  Double(z, ((hx * hx - z) + lx * (hx + hx)) + (lx * lx + x.hi * (x.lo + x.lo)))
end
@inline function dsqrt(x::Double, ::Val{true})
  zhi = sqrt(x.hi) # (VectorizationBase: @fastmath sqrt, the same instruction)
  Double(zhi, (x.lo + fma(-zhi, zhi, x.hi)) / (zhi + zhi))
end
@inline function dsqrt(x::Double, ::Val{false})
  c = sqrt(x.hi)
  u = dsqu(c, Val(false))
  Double(c, (((x.hi - u.hi) - u.lo) + x.lo) / (c + c))
end
@inline function ddiv(x::Double, y::Double, ::Val{true})
  invy = one(y.hi) / y.hi
  zhi = x.hi * invy
  Double(zhi, (fma(-zhi, y.hi, x.hi) + fma(-zhi, y.lo, x.lo)) * invy)
end
@inline function ddiv(x::Double, y::Double, ::Val{false})
  invy = one(y.hi) / y.hi
  c = x.hi * invy
  u = dmul(c, y.hi, Val(false))
  Double(c, ((((x.hi - u.hi) - u.lo) + x.lo) - c * y.lo) * invy)
end
# val(ddiv(x, y)) (tanh): with FMA the last product of ddiv fused into the sum (as today's code
# did)
@inline function ddiv_val(x::Double, y::Double, ::Val{true})
  invy = one(y.hi) / y.hi
  zhi = x.hi * invy
  muladd(fma(-zhi, y.hi, x.hi) + fma(-zhi, y.lo, x.lo), invy, zhi)
end
@inline ddiv_val(x::Double, y::Double, fm::Val{false}) = val(ddiv(x, y, fm))
@inline function drec(x::Double, ::Val{true})
  zhi = one(x.hi) / x.hi
  Double(zhi, muladd(-zhi, x.lo, fma(-zhi, x.hi, one(x.hi))) * zhi)
end
@inline function drec(x::Double, ::Val{false})
  c = one(x.hi) / x.hi
  u = dmul(c, x.hi, Val(false))
  Double(c, (((one(x.hi) - u.hi) - u.lo) - c * x.lo) * c)
end
# VectorizationBase fast_fma (src/special/exp.jl): without FMA, a*b + c in double-double
# rounded (twice, so not always as fma). For |c| >= |a*b| (Float64 exp): c is added first
# (VectorizationBase added it second: there as inaccurate as a muladd, 1.13 ulp in exp)
@inline fast_fma(a, b, c, ::Val{true}) = fma(a, b, c)
@inline fast_fma(a::V, b, c::V, ::Val{false}) where {V<:Vec} =
  val(dadd(c, dmul(a, V(b), Val(false))))

# Horner (SLEEFPirates' evalpoly), coefficients from the lowest order
@inline horner(x, p::Tuple{Any}) = only(p)
@inline horner(x, p::Tuple) = muladd(horner(x, Base.tail(p)), x, p[1])

# The lanes where m holds take Base's f (evaluated once per lane), out of line. m is tested
# before core(x, fm) runs, and the rare path runs the core itself, so that the common path is
# the core alone (tested after it, x stayed live through the core: spills on AVX2). The paths
# merge as one raw vector (datas: NTuple{N,VecElement}, sincos' pair as one of 2N): a merge of
# Vec structs goes through memory, and LLVM then sinks the core into the copy out of order
@inline base_lanes(core::C, x, fm, m::M, f::F) where {C,M,F} =
  vecs(any(m(x)) ? _base_lanes(core, x, fm, m, f) : datas(core(x, fm)), x)
@noinline _base_lanes(core::C, x, fm, m::M, f::F) where {C,M,F} =
  datas(merge_lanes(core(x, fm), x, m, f))
@inline datas(r::Vec) = r.data
@inline datas((a, b)::Tuple{Vec{N},Vec{N}}) where {N} =
  ntuple(i -> i <= N ? a.data[i] : b.data[i-N], Val(2N))
@inline vecs(d::NTuple{N,VecElement{T}}, ::Vec{N}) where {N,T} = Vec{N,T}(d)
@inline vecs(d::NTuple{M,VecElement{T}}, ::Vec{N}) where {M,N,T} =
  Vec{N,T}(ntuple(i -> d[i], Val(N))), Vec{N,T}(ntuple(i -> d[N+i], Val(N)))
# The same with the test after the core, where x stays live to the end anyway (sincos: sin(-0)):
# the core on the common path, so that LLVM computes identical calls once (ForwardDiff's sin and
# cos of a Dual each call sincos)
@inline base_lanes_after(r, x, m::M, f::F) where {M,F} =
  vecs(any(m(x)) ? _base_lanes_after(r, x, m, f) : datas(r), x)
@noinline _base_lanes_after(r, x, m::M, f::F) where {M,F} = datas(merge_lanes(r, x, m, f))
@inline merge_lanes(r::Vec{N}, x::Vec{N}, m::M, f::F) where {N,M,F} =
  Vec(ntuple(i -> m(x[i]) ? f(x[i]) : r[i], Val(N)))
@inline function merge_lanes(r::Tuple{Vec{N},Vec{N}}, x::Vec{N}, m::M, f::F) where {N,M,F}
  y = ntuple(i -> m(x[i]) ? f(x[i]) : (r[1][i], r[2][i]), Val(N))
  return Vec(ntuple(i -> y[i][1], Val(N))), Vec(ntuple(i -> y[i][2], Val(N)))
end

# Constants (SLEEFPirates MDPI, MDPI2, MDLN2)
MDPI(::Type{Float64}) = Double(3.141592653589793, 1.2246467991473532e-16)
MDPI(::Type{Float32}) = Double(3.1415927f0, -8.742278f-8)
MDPI2(::Type{Float64}) = Double(1.5707963267948966, 6.123233995736766e-17)
MDPI2(::Type{Float32}) = Double(1.5707964f0, -4.371139f-8)
MDLN2(::Type{Float64}) = Double(0.693147180559945286226764, 2.319046813846299558417771e-17)
MDLN2(::Type{Float32}) = Double(0.69314718246459960938f0, -1.904654323148236017f-9)


# sin, cos, sincos (SLEEFPirates src/trig.jl, u10)

# The reduction keeps <= 1 ulp up to these limits (measured with arguments near multiples of
# pi/2); beyond, Base per lane
const TRIG_LIMIT_F64 = 2.0^32
const TRIG_LIMIT_F32 = 2f0^15
@inline trig_out(x::Vec{N,Float64}) where {N} = abs(x) > TRIG_LIMIT_F64
@inline trig_out(x::Vec{N,Float32}) where {N} = abs(x) > TRIG_LIMIT_F32
@inline trig_out(x::Float64) = abs(x) > TRIG_LIMIT_F64
@inline trig_out(x::Float32) = abs(x) > TRIG_LIMIT_F32
@inline base_sin(x) = isinf(x) ? oftype(x, NaN) : sin(x)
@inline base_cos(x) = isinf(x) ? oftype(x, NaN) : cos(x)
@inline base_sincos(x) = isinf(x) ? (oftype(x, NaN), oftype(x, NaN)) : sincos(x)

# Float64: pi in four parts, the quadrant q = qh*2^24 + ql in two (exact products)
const PI_A = 3.1415926218032836914
const PI_B = 3.1786509424591713469e-08
const PI_C = 1.2246467864107188502e-16
const PI_D = 1.2736634327021899816e-24
const M_1_PI = 0.318309886183790671537767526745028724
# Float32 (SLEEFPirates PI_A(Float32), ...)
const PI_AF = 3.140625f0
const PI_BF = 0.0009670257568359375f0
const PI_CF = 6.2771141529083251953f-7
const PI_DF = 1.2154201256553420762f-10
const M_1_PIF = Float32(M_1_PI)

# The reduced argument as a Double and the quadrant (Int32: exact for every finite argument)
@inline function reduce_sin(d::Vec{N,Float64}) where {N}
  qh = trunc(d * (M_1_PI / (1 << 24)))
  ql = round(muladd(d, M_1_PI, -(qh * (1 << 24)))) # (fused before too: the quadrant at ties)
  s = dadd2(d, qh * (-PI_A * (1 << 24)))
  s = dadd2(s, ql * (-PI_A))
  s = dadd2(s, qh * (-PI_B * (1 << 24)))
  s = dadd2(s, ql * (-PI_B))
  s = dadd2(s, qh * (-PI_C * (1 << 24)))
  s = dadd2(s, ql * (-PI_C))
  s = dadd2(s, (qh * (1 << 24) + ql) * -PI_D)
  return s, unsafe_trunc(Int32, ql)
end
@inline function reduce_cos(d::Vec{N,Float64}) where {N} # d = |x|
  qh = trunc(muladd(d, M_1_PI / (1 << 23), -0.5 * (M_1_PI / (1 << 23))))
  ql = muladd(2, round(muladd(qh, -(1 << 23), muladd(d, M_1_PI, -0.5))), 1.0)
  s = dadd2(d, qh * (-PI_A * 0.5 * (1 << 24)))
  s = dadd2(s, ql * (-PI_A * 0.5))
  s = dadd2(s, qh * (-PI_B * 0.5 * (1 << 24)))
  s = dadd2(s, ql * (-PI_B * 0.5))
  s = dadd2(s, qh * (-PI_C * 0.5 * (1 << 24)))
  s = dadd2(s, ql * (-PI_C * 0.5))
  s = dadd2(s, muladd(qh, 1 << 24, ql) * (-PI_D * 0.5))
  return s, unsafe_trunc(Int32, ql)
end
@inline function reduce_sincos(d::Vec{N,Float64}) where {N}
  qh = trunc(d * ((2 * M_1_PI) / (1 << 24)))
  ql = round(muladd(d, 2 * M_1_PI, -(qh * (1 << 24))))
  s = dadd2(d, qh * (-PI_A * 0.5 * (1 << 24)))
  s = dadd2(s, ql * (-PI_A * 0.5))
  s = dadd2(s, qh * (-PI_B * 0.5 * (1 << 24)))
  s = dadd2(s, ql * (-PI_B * 0.5))
  s = dadd2(s, qh * (-PI_C * 0.5 * (1 << 24)))
  s = dadd2(s, ql * (-PI_C * 0.5))
  s = dadd2(s, (qh * (1 << 24) + ql) * (-PI_D * 0.5))
  return s, unsafe_trunc(Int32, ql)
end
# Float32: VectorizationBase dadd2(x, y) and dadd2(x::Double, y) for y = q*c, fused into each
# use of y by muladd (today's code did not fuse them: 5-10% slower). Exact, so the same with or
# without FMA: PI_AF, PI_BF, PI_CF have <= 9 significant bits and q <= 15 bits for |x| <= 2^15
# (also the 2x finer q of cos and sincos), checked below. Beyond 2^15 the cos and sincos results
# would be wrong
TRIG_LIMIT_F32 <= 2f0^15 || error("dadd2_exact needs TRIG_LIMIT_F32 <= 2^15")
@inline function dadd2_exact(x::Vec, q, c)
  s = muladd(q, c, x)
  v = s - x
  Double(s, (x - (s - v)) + muladd(q, c, -v))
end
@inline function dadd2_exact(x::Double, q, c)
  s = muladd(q, c, x.hi)
  v = muladd(q, -c, s)
  Double(s, muladd(q, c, -(s - v)) + (x.hi - v) + x.lo)
end
@inline function reduce_sin(d::Vec{N,Float32}) where {N}
  q = round(d * M_1_PIF)
  s = dadd2_exact(d, q, -PI_AF)
  s = dadd2_exact(s, q, -PI_BF)
  s = dadd2_exact(s, q, -PI_CF)
  s = dadd2(s, q * -PI_DF)
  return s, unsafe_trunc(Int32, q)
end
@inline function reduce_cos(d::Vec{N,Float32}) where {N} # d = |x|
  q = 1f0 + 2f0 * round(muladd(d, M_1_PIF, -0.5f0))
  s = dadd2_exact(d, q, PI_AF * -0.5f0)
  s = dadd2_exact(s, q, PI_BF * -0.5f0)
  s = dadd2_exact(s, q, PI_CF * -0.5f0)
  s = dadd2(s, q * PI_DF * -0.5f0)
  return s, unsafe_trunc(Int32, q)
end
@inline function reduce_sincos(d::Vec{N,Float32}) where {N}
  q = round(d * (2 * M_1_PIF))
  s = dadd2_exact(d, q, -PI_AF * 0.5f0)
  s = dadd2_exact(s, q, -PI_BF * 0.5f0)
  s = dadd2_exact(s, q, -PI_CF * 0.5f0)
  s = dadd2(s, q * (-PI_DF * 0.5f0))
  return s, unsafe_trunc(Int32, q)
end

@inline function sincos_kernel(x::Double{<:Vec{<:Any,Float64}})
  c = (0.00833333333333318056201922, -0.000198412698412046454654947,
       2.75573192104428224777379e-06, -2.5052106814843123359368e-08,
       1.60589370117277896211623e-10, -7.64292594113954471900203e-13,
       2.72052416138529567917983e-15)
  return dadd(-0.166666666666666657414808, x.hi * horner(x.hi, c))
end
@inline function sincos_kernel(x::Double{<:Vec{<:Any,Float32}})
  c = (0.00833307858556509017944336f0, -0.0001981069071916863322258f0,
       2.6083159809786593541503f-06)
  return dadd(-0.166666597127914428710938f0, x.hi * horner(x.hi, c))
end
@inline sincos_a_kernel(x::Vec{<:Any,Float64}) = horner(x, (-0.166666666666666130709393,
  0.0083333333333191845961746, -0.000198412698278911770864914, 2.75573131776846360512547e-06,
  -2.50506943502539773349318e-08, 1.58938307283228937328511e-10))
@inline sincos_a_kernel(x::Vec{<:Any,Float32}) = horner(x, (-0.166666537523269653320312f0,
  0.00833215750753879547119141f0, -0.000195169282960705459117889f0))
@inline sincos_b_kernel(x::Vec{<:Any,Float64}) = horner(x, (-0.50, 0.0416666666666665519592062,
  -0.00138888888888714019282329, 2.48015872890001867311915e-05,
  -2.75573144028847567498567e-07, 2.08757471207040055479366e-09,
  -1.13615350239097429531523e-11))
@inline sincos_b_kernel(x::Vec{<:Any,Float32}) = horner(x, (-0.5f0,
  0.0416666641831398010253906f0, -0.00138888787478208541870117f0,
  2.47990446951007470488548f-05, -2.71811842367242206819355f-07))

@inline _sin(d::Vec, fm) = base_lanes(sin_core, d, fm, trig_out, base_sin)
@inline function sin_core(d::Vec{N,T}, fm) where {N,T}
  s, q = reduce_sin(d)
  t = s
  s = dsqu(s, fm)
  w = sincos_kernel(s)
  u = val(dmul(t, dadd(one(T), dmul(w, s, fm)), fm))
  u = vifelse(q & Int32(1) != Int32(0), -u, u)
  u = vifelse(d == zero(T), d, u) # sin(-0) = -0 (SLEEF's; SLEEFPirates gives +0)
  return u
end
@inline _cos(x::Vec, fm) = base_lanes(cos_core, x, fm, trig_out, base_cos)
@inline function cos_core(x::Vec{N,T}, fm) where {N,T}
  s, q = reduce_cos(abs(x))
  t = s
  s = dsqu(s, fm)
  w = sincos_kernel(s)
  u = val(dmul(t, dadd(one(T), dmul(w, s, fm)), fm))
  u = vifelse(q & Int32(2) == Int32(0), -u, u)
  return u
end
@inline _sincos(d::Vec, fm) = base_lanes_after(sincos_core(d, fm), d, trig_out, base_sincos)
@inline function sincos_core(d::Vec{N,T}, fm) where {N,T}
  s, q = reduce_sincos(d)
  t = s
  s = dsqu(s, fm)
  sx = val(s)
  u = sincos_a_kernel(sx)
  u *= sx * t.hi
  rx = val(dadd(t, u))
  u = sincos_b_kernel(sx)
  ry = val(dadd(one(T), dmul(sx, u, fm)))
  odd = q & Int32(1) != Int32(0)
  rx, ry = vifelse(odd, ry, rx), vifelse(odd, rx, ry)
  rx = vifelse(q & Int32(2) != Int32(0), -rx, rx)
  ry = vifelse((q + Int32(1)) & Int32(2) != Int32(0), -ry, ry)
  rx = vifelse(d == zero(T), d, rx) # sin(-0) = -0 (see _sin)
  return rx, ry
end


# asin, acos, atan (SLEEFPirates src/trig.jl, u10; atan2k and atan2k_kernel in src/priv.jl)

const ATAN2K_C = (-0.333333333333317605173818, 0.199999999997977351284817,
  -0.142857142756268568062339, 0.111111108376896236538123, -0.0909090442773387574781907,
  0.0769225330296203768654095, -0.0666620884778795497194182, 0.0587946590969581003860434,
  -0.0524914210588448421068719, 0.0470843011653283988193763, -0.041848579703592507506027,
  0.0359785005035104590853656, -0.0289002344784740315686289, 0.0208024799924145797902497,
  -0.0128281333663399031014274, 0.00646262899036991172313504, -0.00251865614498713360352999,
  0.00070557664296393412389774, -0.000125620649967286867384336, 1.06298484191448746607415e-05)
@inline atan2k_kernel(x::Double{<:Vec{<:Any,Float64}}) = horner(x.hi, ATAN2K_C)
@inline atan2k_kernel(x::Double{<:Vec{<:Any,Float32}}) =
  dadd(-0.333332866430282592773438f0, x.hi * horner(x.hi, (0.199983194470405578613281f0,
    -0.142626821994781494140625f0, 0.109463557600975036621094f0,
    -0.0838950723409652709960938f0, 0.0577365085482597351074219f0,
    -0.0309564601629972457885742f0, 0.0107900900766253471374512f0,
    -0.00176397908944636583328247f0)))
# atan(y/|x|) for y >= 0 as a Double, minus pi for x < 0. The quadrant q in {-2, -1, 0, 1} as
# floats (SLEEFPirates: integer lanes, converted; the same values)
@inline function atan2k(y::Double{V}, x::Double{V}, fm) where {N,T,V<:Vec{N,T}}
  xl0 = x.hi < 0
  q = vifelse(xl0, V(-2), V(0))
  x = vifelse(xl0, -x, x)
  ygx = x.hi < y.hi
  t = x
  x = vifelse(ygx, y, x)
  y = vifelse(ygx, -t, y)
  q = vifelse(ygx, q + one(T), q)
  s = ddiv(y, x, fm)
  t = dnormalize(dsqu(s, fm))
  u = atan2k_kernel(t)
  t = dmul(t, u, fm)
  t = dmul(s, dadd(one(T), t), fm)
  T === Float64 && (t = vifelse(abs(s.hi) < 1e-200, s, t))
  return dadd(dmul(vdouble(V, MDPI2(T)), q, fm), t)
end

@inline function _asin(x::V, fm) where {N,T,V<:Vec{N,T}}
  d = atan2k(Double(abs(x), zero(V)), dsqrt(dmul(dadd(one(T), x), dsub(one(T), x), fm), fm), fm)
  u = vifelse(abs(x) == one(T), V(MDPI2(T).hi), val(d))
  return flipsign(u, x) # (SIMD.jl's by the sign bit; VectorizationBase's gave asin(+0) = -0)
end
@inline function _acos(x::V, fm) where {N,T,V<:Vec{N,T}}
  d = atan2k(dsqrt(dmul(dadd(one(T), x), dsub(one(T), x), fm), fm), Double(abs(x), zero(V)), fm)
  d = flipsign(d, x)
  d = vifelse(abs(x) == one(T), Double(zero(V), zero(V)), d)
  d = vifelse(signbit(x), dadd(vdouble(V, MDPI(T)), d), d)
  return val(d)
end
@inline function _atan(x::V, fm) where {N,T,V<:Vec{N,T}}
  u = val(atan2k(Double(abs(x), zero(V)), Double(one(V), zero(V)), fm))
  u = vifelse(abs(x) == T(Inf), V(MDPI2(T).hi), u) # (SLEEF's; commented out in SLEEFPirates)
  return flipsign(u, x)
end
# atan(y, x) (SLEEF's xatan2_u1, xatan2f_u1); zeros, infinities and NaN as Base. Both scaled up
# where min(|x|, |y|) < ATAN2_TINY (SLEEF: where |x| < 1/floatmax, by 2^53 and 2^24), so that
# the low parts in atan2k's quotient, ~ min(|x|, |y|)*eps, stay normal (with SLEEF's scaling up
# to 1.6 ulp, 1e9 ulp without FMA). Where max(|x|, |y|)*ATAN2_SCALE overflows, the quotient is
# below the smallest subnormal and the cases of infinities give the result
ATAN2_TINY(::Type{Float64}) = 2.0^-960
ATAN2_TINY(::Type{Float32}) = 2f0^-100
ATAN2_SCALE(::Type{Float64}) = 2.0^110
ATAN2_SCALE(::Type{Float32}) = 2f0^50
@inline function _atan2(y::V, x::V, fm) where {N,T,V<:Vec{N,T}}
  o = (abs(x) < ATAN2_TINY(T)) | (abs(y) < ATAN2_TINY(T))
  x = vifelse(o, x * ATAN2_SCALE(T), x)
  y = vifelse(o, y * ATAN2_SCALE(T), y)
  u = flipsign(val(atan2k(Double(abs(y), zero(V)), Double(x, zero(V)), fm)), x)
  hpi = V(T(pi)/2)
  pi_x = vifelse(signbit(x), V(T(pi)), zero(V)) # atan(+0, x)
  u = vifelse(x == zero(T), hpi, u)
  u = vifelse(isinf(x), pi_x, u)
  u = vifelse(isinf(y), vifelse(isinf(x), vifelse(signbit(x), V(3*T(pi)/4), V(T(pi)/4)), hpi), u)
  u = vifelse(y == zero(T), pi_x, u)
  return vifelse(isnan(x) | isnan(y), x + y, flipsign(u, y))
end


# exp

# Float64: SLEEF's xexp (u10; sleefsimddp.c, R_LN2, L2U, L2L of misc.h), its polynomial by Horner
# (SLEEF: Estrin). Its vmla is an fma where the CPU has one: muladd; its vfma is an fma on every
# CPU: fast_fma (as muladds without FMA: 1.13 ulp). Beyond EXP_MIN and EXP_MAX (SLEEF: Inf beyond
# log(floatmax), 0 below -1000) as Base: 0 and Inf beyond its MIN_EXP and MAX_EXP, Base per lane
# between (subnormal results, the last finite float)
const EXP_MAX = 709.782712893383996732   # log(floatmax) (rounded down: exp is finite)
const EXP_MIN = -708.396418532264106335  # log(2^-1022)
const EXP_INF = 709.7827128933841        # exp is Inf from here
const EXP_ZERO = -745.1332191019412      # exp is 0 up to here
@inline exp_out(x) = (x <= EXP_MIN) | (x >= EXP_MAX)
@inline exp_base(x) = ((EXP_ZERO < x) & (x <= EXP_MIN)) | ((EXP_MAX <= x) & (x < EXP_INF))
# (tested before exp_core runs, as base_lanes)
@noinline function exp_edge(x::V, fm) where {V<:Vec}
  res = exp_core(x, fm)
  res = vifelse(x <= EXP_ZERO, zero(V), res)
  res = vifelse(x >= EXP_INF, V(Inf), res)
  return datas(any(exp_base(x)) ? merge_lanes(res, x, exp_base, Base.exp) : res)
end
@inline _exp(x::Vec{N,Float64}, fm) where {N} =
  vecs(any(exp_out(x)) ? exp_edge(x, fm) : datas(exp_core(x, fm)), x)
@inline function exp_core(d::V, fm) where {N,V<:Vec{N,Float64}}
  u = round(d * 1.442695040888963407359924681001892137426645954152985934135449406931)
  q = unsafe_trunc(Int32, u)
  s = muladd(u, -0.69314718055966295651160180568695068359375, d)
  s = muladd(u, -0.28235290563031577122588448175013436025525412068e-12, s)
  p = horner(s, (0.1666666666666669072e+0, 0.4166666666666602598e-1, 0.8333333333314938210e-2,
    0.1388888888914497797e-2, 0.1984126989855865850e-3, 0.2480158687479686264e-4,
    0.2755723402025388239e-5, 0.2755762628169491192e-6, 0.2511210703042288022e-7,
    0.2081276378237164457e-8))
  p = fast_fma(p, s, V(0.5), fm)
  p = fast_fma(p, s, V(1.0), fm)
  p = fast_fma(p, s, V(1.0), fm)
  p = ldexp2k(p, q)
  return vifelse(isnan(d), d, p)
end

# SLEEFPirates pow2i, ldexp2k (src/priv.jl): x * 2^e as two factors
@inline pow2i(q::Vec{N,Int32}, ::Type{Float64}) where {N} =
  reinterpret(Vec{N,Float64}, convert(Vec{N,Int64}, q + Int32(1023)) << 52)
@inline pow2i(q::Vec{N,Int32}, ::Type{Float32}) where {N} =
  reinterpret(Vec{N,Float32}, (q + Int32(127)) << 0x0000_0017)
@inline function ldexp2k(x::Vec{N,T}, e::Vec{N,Int32}) where {N,T}
  eshift = e >> 1
  (x * pow2i(eshift, T)) * pow2i(e - eshift, T)
end

# Float32: SLEEF's xexpf (u10; sleefsimdsp.c, R_LN2f, L2Uf, L2Lf of misc.h). Its vmla is an fma
# where the CPU has one (helperavx2.h): muladd. ldexp2k rounds subnormal results once
@inline function _exp(d::V, fm) where {V<:Vec{<:Any,Float32}}
  q = unsafe_trunc(Int32, round(d * 1.442695f0))
  qf = convert(V, q)
  s = muladd(qf, -0.693145751953125f0, d)
  s = muladd(qf, -1.428606765330187045f-06, s)
  u = horner(s, (0.5f0, 0.166666671633720397949219f0, 0.0416664853692054748535156f0,
    0.00833336077630519866943359f0, 0.00139304355252534151077271f0,
    0.000198527617612853646278381f0))
  u = 1.0f0 + muladd(s * s, u, s)
  u = ldexp2k(u, q)
  u = vifelse(d < -104.0f0, zero(V), u)
  return vifelse(100.0f0 < d, V(Inf32), u)
end


# sinh, cosh, tanh (SLEEFPirates src/hyp.jl, u10; expk2, expk2_kernel in src/priv.jl)

@inline function expk2_kernel(s::Double{<:Vec{<:Any,Float64}}, fm)
  u = horner(s.hi, (0.4166666666666669905e-1, 0.8333333333333347095e-2,
    0.1388888888886763255e-2, 0.1984126984148071858e-3, 0.2480158735605815065e-4,
    0.2755731892386044373e-5, 0.2755724800902135303e-6, 0.2505230023782644465e-7,
    0.2092255183563157007e-8, 0.1602472219709932072e-9))
  return dadd(dmul(s, u, fm), 0.1666666666666666574e0)
end
@inline function expk2_kernel(s::Double{<:Vec{<:Any,Float32}}, fm)
  u = horner(s.hi, (0.4166637361f-1, 0.8333456703f-2, 0.1394256484f-2, 0.1980960224f-3))
  return dadd(dmul(s, u, fm), 0.166666659414234244790680580464f0)
end
L2U(::Type{Float64}) = 0.69314718055966295651160180568695068359375
L2U(::Type{Float32}) = 0.693145751953125f0
L2L(::Type{Float64}) = 0.28235290563031577122588448175013436025525412068e-12
L2L(::Type{Float32}) = 1.428606765330187045f-06
under_expk(::Type{Float64}) = -1000.0
under_expk(::Type{Float32}) = -104.0f0
# exp(d) as a Double
@inline function expk2(d::Double{V}, fm) where {N,T,V<:Vec{N,T}}
  q = round(val(d) * T(1.442695040888963407359924681001892137426645954152985934135449406931))
  qi = unsafe_trunc(Int32, q)
  s = dadd(d, -q * L2U(T))
  s = dadd(s, -q * L2L(T))
  t = expk2_kernel(s, fm)
  t = dadd(dmul(s, t, fm), T(0.5))
  t = dadd(s, dmul(dsqu(s, fm), t, fm))
  t = dadd(one(T), t)
  t = Double(ldexp2k(t.hi, qi), ldexp2k(t.lo, qi))
  return vifelse(d.hi < under_expk(T), Double(zero(V), zero(V)), t)
end

# Beyond SCH_LIMIT, the largest argument for which expk2 is finite (measured, both paths), sinh
# and cosh are finite but SLEEF's overflow: Base per lane (also beyond 710 and 89, where
# SLEEFPirates set Inf). over_th: SLEEFPirates'
SCH_LIMIT(::Type{Float64}) = 709.782712893384
SCH_LIMIT(::Type{Float32}) = prevfloat(88.72284f0)
@inline sch_out(x::Vec{N,T}) where {N,T} = abs(x) > SCH_LIMIT(T)
@inline sch_out(x::T) where {T<:Union{Float32,Float64}} = abs(x) > SCH_LIMIT(T)
over_th(::Type{Float64}) = 18.714973875
over_th(::Type{Float32}) = 18.714973875f0
# expk2 and its reciprocal before the test of base_lanes, on the common path: sinh and cosh of one
# argument then compute them once (in the cores, each behind its own test, LLVM did not share them)
@inline function _sinh(x::V, fm) where {N,T,V<:Vec{N,T}}
  u = abs(x)
  d = expk2(Double(u, zero(V)), fm)
  r = drec(d, fm)
  return base_lanes((x, fm) -> sinh_core(d, r, x), x, fm, sch_out, Base.sinh)
end
@inline function sinh_core(d, r, x::V) where {N,T,V<:Vec{N,T}}
  d = dsub(d, r)
  u = val(d) * T(0.5)
  u = flipsign(u, x)
  u = vifelse(isnan(x), V(NaN), u)
  return u
end
@inline function _cosh(x::V, fm) where {N,T,V<:Vec{N,T}}
  u = abs(x)
  d = expk2(Double(u, zero(V)), fm)
  r = drec(d, fm)
  return base_lanes((x, fm) -> cosh_core(d, r, x), x, fm, sch_out, Base.cosh)
end
@inline function cosh_core(d, r, x::V) where {N,T,V<:Vec{N,T}}
  d = dadd(d, r)
  u = val(d) * T(0.5)
  u = vifelse(isnan(x), V(NaN), u)
  return u
end
@inline function _tanh(x::V, fm) where {N,T,V<:Vec{N,T}}
  u = abs(x)
  d = expk2(Double(u, zero(V)), fm)
  e = drec(d, fm)
  u = ddiv_val(dsub(d, e), dadd(d, e), fm)
  u = vifelse(abs(x) > over_th(T), one(V), u)
  u = flipsign(u, x)
  return vifelse(isnan(x), x, u) # (commented out in SLEEFPirates: ±1)
end


# log (SLEEFPirates src/log.jl, u10 xlog_u1; splitfloat, ilogb2k, ldexp3k in src/priv.jl)

# d = m*2^e, m in [0.75, 1.5), e as floats (through Int32 lanes: AVX2 has no Int64 -> Float64
# vector conversion); SLEEFPirates' _splitfloat(d, ::False) (the AVX-512 path uses vgetmant)
@inline function splitfloat(d::Vec{N,Float64}) where {N}
  o = d < floatmin(Float64)
  d = vifelse(o, d * 1.8446744073709551616e19, d) # 2^64
  b = reinterpret(Vec{N,Int64}, d * (1.0 / 0.75))
  e = ((b >> 0x34) & 0x7ff) - 1023
  m = reinterpret(Vec{N,Float64}, reinterpret(Vec{N,Int64}, d) - (e << 0x34))
  e = convert(Vec{N,Int32}, e)
  e = vifelse(o, e - Int32(64), e)
  m, convert(Vec{N,Float64}, e)
end
@inline function splitfloat(d::Vec{N,Float32}) where {N}
  o = d < floatmin(Float32)
  d = vifelse(o, d * 1.8446744073709551616f19, d)
  e = ((reinterpret(Vec{N,Int32}, d * Float32(1.0 / 0.75)) >> 0x0000_0017) & Int32(255)) -
      Int32(127)
  m = reinterpret(Vec{N,Float32}, reinterpret(Vec{N,Int32}, d) + ((-e) << 0x0000_0017))
  e = vifelse(o, e - Int32(64), e)
  return m, convert(Vec{N,Float32}, e)
end
@inline log_kernel(x::Vec{<:Any,Float64}) = horner(x, (0.6666666666667333541,
  0.3999999999635251990, 0.2857142932794299317, 0.2222214519839380009, 0.1818605932937785996,
  0.1525629051003428716, 0.1532076988502701353))
@inline log_kernel(x::Vec{<:Any,Float32}) =
  horner(x, (0.6666694880f0, 0.3996108174f0, 0.3027294874f0))
@inline function _log(d::V, fm) where {N,T,V<:Vec{N,T}}
  m, e = splitfloat(d)
  x = ddiv(dadd2(-one(T), m), dadd2(one(T), m), fm)
  x2 = x.hi * x.hi
  t = log_kernel(x2)
  s = dmul(vdouble(V, MDLN2(T)), e, fm)
  s = dadd(s, scale(x, T(2)))
  s = dadd(s, (x2 * x.hi) * t)
  r = val(s)
  r = vifelse(isinf(d), V(Inf), r)
  r = vifelse((d < 0) | isnan(d), V(NaN), r)
  return vifelse(d == 0, V(-Inf), r)
end


# The path without FMA behind a call: compiled once per function and type, not at every call site
@noinline nofma(f::F, x) where {F} = f(x, Val(false))
@noinline nofma(f::F, y, x) where {F} = f(y, x, Val(false))

# Methods of Base's functions. The signature Vec{N,T} with T in a Union is less specific than
# SIMDMathFunctions' Vec{N,Float64} and Vec{N,Float32} (its methods are not overwritten if it is
# loaded too) and more specific than SIMD.jl's (LLVM intrinsics, per lane)
for f in (:sin, :cos, :asin, :acos, :atan, :exp, :sinh, :cosh, :tanh, :log)
  _f = Symbol(:_, f)
  @eval @inline Base.$f(x::Vec{N,T}) where {N,T<:Union{Float32,Float64}} =
    _has_fma(T) ? $_f(x, Val(true)) : nofma($_f, x)
end
@inline Base.atan(y::Vec{N,T}, x::Vec{N,T}) where {N,T<:Union{Float32,Float64}} =
  _has_fma(T) ? _atan2(y, x, Val(true)) : nofma(_atan2, y, x)
# (Float16 in the Union: SIMDMathFunctions' sincos has the signature Vec{N,<:Union{Float32,
# Float64}})
@inline Base.sincos(x::Vec{N,T}) where {N,T<:Union{Float16,Float32,Float64}} =
  T === Float16 ? (sin(x), cos(x)) :
                  _has_fma(T) ? _sincos(x, Val(true)) : nofma(_sincos, x)

# Functions that SIMDMathFunctions provided too and SIMD.jl does not have (it has exp2, log2,
# log10 and ^, LLVM intrinsics per lane): Base's per lane, NaN where Base throws a DomainError
@inline nan_domain(::typeof(tan), x) = isinf(x)
@inline nan_domain(::typeof(acosh), x) = x < 1
@inline nan_domain(::typeof(atanh), x) = abs(x) > 1
@inline nan_domain(::typeof(log1p), x) = x < -1
@inline nan_domain(f, x) = false
@noinline per_lane(f::F, x::Vec{N,T}) where {F,N,T} =
  Vec(ntuple(i -> nan_domain(f, x[i]) ? T(NaN) : f(x[i]), Val(N)))
@noinline per_lane(f::F, x::Vec{N,T}, y::Vec{N,T}) where {F,N,T} =
  Vec(ntuple(i -> f(x[i], y[i]), Val(N)))
for f in (:tan, :asinh, :acosh, :atanh, :log1p, :expm1, :cbrt, :exp10)
  @eval @inline Base.$f(x::Vec{N,T}) where {N,T<:Union{Float32,Float64}} = per_lane($f, x)
end
# (Float16: SIMDMathFunctions' hypot has the signature with Union{Float32,Float64})
const HypotT = Union{Float16,Float32,Float64}
@inline Base.hypot(x::Vec{N,T}, y::Vec{N,T}) where {N,T<:HypotT} = per_lane(hypot, x, y)
@inline Base.hypot(x::Vec{N,T}, y::T) where {N,T<:HypotT} = per_lane(hypot, x, Vec{N,T}(y))
@inline Base.hypot(x::T, y::Vec{N,T}) where {N,T<:HypotT} = per_lane(hypot, Vec{N,T}(x), y)

# Inferred (and native) code in the package image for the vector widths of launch! (64 bytes and
# half), so that the kernels compiled at run time inline them without inferring them again
for T in (Float32, Float64), N in (64 ÷ sizeof(T), 32 ÷ sizeof(T)),
    f in (sin, cos, sincos, asin, acos, atan, exp, sinh, cosh, tanh, log)
  precompile(f, (Vec{N,T},))
  f === atan && precompile(atan, (Vec{N,T}, Vec{N,T}))
end

end
