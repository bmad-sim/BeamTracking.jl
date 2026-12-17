using Test, SIMD, BeamTracking
using KernelAbstractions: CPU
const VM = BeamTracking.VecMath

# Error of y in ulps of the correctly rounded result; zeros, infinities and NaN must be exact
# (signs of zeros: "Special values")
function vm_ulps(y::T, ref::BigFloat) where {T}
  r = T(ref)
  isnan(ref) && return isnan(y) ? 0.0 : Inf
  (isinf(r) || iszero(r)) && return y == r ? 0.0 : Inf
  return Float64(abs(big(y) - ref) / eps(r))
end
# Points (deterministic, low-discrepancy) uniform in [a, b] or log-uniform in ±[a, b]
vm_frac(i, g) = (i*g) % 1
vm_uni(::Type{T}, a, b, n=2000) where {T} =
  [T(a + (b - a)*vm_frac(i, 0.6180339887498949)) for i in 1:n]
vm_log(::Type{T}, a, b, n=2000) where {T} =
  [T((-1)^i*exp(log(a) + (log(b) - log(a))*vm_frac(i, 0.7548776662466927))) for i in 1:n]
vm_specials(::Type{T}) where {T} = T[0, -0.0, nextfloat(T(0)), -nextfloat(T(0)), floatmin(T),
  -floatmin(T), prevfloat(floatmin(T)), 0.5, -0.5, 1, -1, prevfloat(T(1)), -prevfloat(T(1)),
  nextfloat(T(1)), 2, -2, 10, -10, floatmax(T), -floatmax(T), Inf, -Inf, NaN]
# f applied to xs in vectors of W lanes (the last one filled up with the last point)
function vm_lanes(f, xs::Vector{T}, ::Val{W}) where {T,W}
  n = length(xs)
  xp = [xs; fill(xs[end], cld(n, W)*W - n)]
  out = similar(xp)
  for i in 1:W:length(xp)
    v = f(Vec{W,T}(ntuple(j -> xp[i+j-1], Val(W))))
    for j in 1:W
      out[i+j-1] = v[j]
    end
  end
  return out[1:n]
end

# name => (ported function (x, fm), reference, points of type T, max ulp of T)
vm_trig(T) = [vm_uni(T, -pi, pi); vm_uni(T, -100, 100); vm_log(T, T == Float64 ? 1e-300 : 1e-40,
  1e-3); vm_log(T, 100, T == Float64 ? 2.0^32 : 2.0^15); [T(k*big(pi)/2) for k in 1:1000];
  [nextfloat(T(k*big(pi)/2)) for k in 1:1000]; vm_specials(T)]
vm_asin(T) = [vm_uni(T, -1, 1); 1 .- abs.(vm_log(T, T == Float64 ? 1e-16 : 1e-7, 0.1));
  abs.(vm_log(T, T == Float64 ? 1e-16 : 1e-7, 0.1)) .- 1; vm_log(T, 1e-30, 1e-3); vm_specials(T)]
vm_atan(T) = [vm_uni(T, -10, 10); vm_log(T, T == Float64 ? 1e-300 : 1e-38,
  T == Float64 ? 1e300 : 1e38); vm_specials(T)]
vm_exp(T) = T == Float64 ?
  [vm_uni(T, -1, 1); vm_uni(T, -708.39, 709.78); vm_uni(T, -745.1, -708.4); vm_specials(T);
   T[709.782712893384, 709.79, -746];
   # (1.09-1.12 ulp without FMA if fast_fma added c last)
   T[0.34705340370879956, -0.9863240398535591, 50.28575229868966, -245.00105860378488]] :
  [vm_uni(T, -1, 1); vm_uni(T, -103, 88.72); vm_uni(T, -103, -87.4); vm_specials(T)]
vm_sch(T) = [vm_uni(T, -1, 1); vm_uni(T, -20, 20); vm_log(T, 20, VM.SCH_LIMIT(T));
  vm_log(T, T == Float64 ? 1e-300 : 1e-38, 1e-3); vm_specials(T)]
vm_tanh(T) = [vm_uni(T, -1, 1); vm_uni(T, -20, 20); vm_log(T, 18, 1e3);
  vm_log(T, T == Float64 ? 1e-300 : 1e-38, 1e-3); vm_specials(T)]
vm_logp(T) = [vm_uni(T, 0, 4); abs.(vm_log(T, floatmin(T), floatmax(T)));
  abs.(vm_log(T, nextfloat(T(0)), floatmin(T))); 1 .+ vm_log(T, T == Float64 ? 1e-16 : 1e-7, 0.1);
  vm_specials(T)]
const VM_CASES = [
  "sin" => ((x, fm) -> VM._sin(x, fm), sin, vm_trig),
  "cos" => ((x, fm) -> VM._cos(x, fm), cos, vm_trig),
  "sincos (sin)" => ((x, fm) -> VM._sincos(x, fm)[1], sin, vm_trig),
  "sincos (cos)" => ((x, fm) -> VM._sincos(x, fm)[2], cos, vm_trig),
  "asin" => ((x, fm) -> VM._asin(x, fm), asin, vm_asin),
  "acos" => ((x, fm) -> VM._acos(x, fm), acos, vm_asin),
  "atan" => ((x, fm) -> VM._atan(x, fm), atan, vm_atan),
  "exp" => ((x, fm) -> VM._exp(x, fm), exp, vm_exp),
  "sinh" => ((x, fm) -> VM._sinh(x, fm), sinh, vm_sch),
  "cosh" => ((x, fm) -> VM._cosh(x, fm), cosh, vm_sch),
  "tanh" => ((x, fm) -> VM._tanh(x, fm), tanh, vm_tanh),
  "log" => ((x, fm) -> VM._log(x, fm), log, vm_logp)]
# atan(y, x): |y|, |x| log-uniform in [a, b] (independent sequences) in the four quadrants; x
# near ±y; |y/x| from 1e-30 to 1e30; both tiny (scaled in _atan2); one near floatmax
function vm_atan2(::Type{T}) where {T}
  a, b, t = T == Float64 ? (1e-300, 1e300, 1e-300) : (1e-38, 1e38, 1e-36)
  vm_log2(a, b) = [T((-1)^(i ÷ 2)*exp(log(a) + (log(b) - log(a))*vm_frac(i, 0.5698402909980532)))
                   for i in 1:2000]
  u, d = vm_uni(T, -10, 10), vm_log2(eps(T), 0.01)
  ys = [vm_log(T, a, b); u; u; u; vm_log(T, nextfloat(T(0)), t);
        vm_log(T, floatmax(T)/1000, floatmax(T)); vm_log2(a, b)]
  xs = [vm_log2(a, b); u .* (1 .+ d); -u .* (1 .+ d); u .* vm_log2(1e-30, 1e30);
        vm_log2(nextfloat(T(0)), t); vm_log2(a, b); vm_log2(floatmax(T)/1000, floatmax(T))]
  return ys, xs
end
# f(y, x) in vectors of W lanes (vm_lanes of the indices)
vm_lanes2(f, ys::Vector{T}, xs, w::Val{W}) where {T,W} = vm_lanes(T.(eachindex(ys)), w) do i
  f(Vec{W,T}(ntuple(j -> ys[Int(i[j])], w)), Vec{W,T}(ntuple(j -> xs[Int(i[j])], w)))
end
# The Base methods of the same
const VM_BASE = Dict("sin" => sin, "cos" => cos, "sincos (sin)" => x -> sincos(x)[1],
  "sincos (cos)" => x -> sincos(x)[2], "asin" => asin, "acos" => acos, "atan" => atan,
  "exp" => exp, "sinh" => sinh, "cosh" => cosh, "tanh" => tanh, "log" => log)
# Max ulp: SLEEF's u10 class (1 ulp), lower where less was measured (on dense sets, Float32
# exhaustively, with and without FMA): Float64 asin 0.88, acos 0.90, atan 0.87, log 0.73, cosh
# 0.53; Float32 log 0.63. Float32 tanh 1.000000019 for tiny arguments (as SLEEFPirates')
const VM_MAXULP = Dict(("tanh", Float32) => 1.001,
  ("asin", Float64) => 0.9, ("acos", Float64) => 0.92, ("atan", Float64) => 0.9,
  ("log", Float64) => 0.8, ("log", Float32) => 0.7, ("cosh", Float64) => 0.6)
vm_maxulp(name, T) = get(VM_MAXULP, (name, T), 1.0)

# Base's value, NaN where Base throws a DomainError
vm_base(f, x...) = try f(x...) catch e; e isa DomainError ? oftype(x[1], NaN) : rethrow() end
vm_same(a::Vec, b::Vec) = all(i -> isequal(a[i], b[i]), 1:length(a))

@testset "VecMath" begin
  @testset "Base methods dispatch to VecMath" begin
    for T in (Float32, Float64), f in (sin, cos, sincos, asin, acos, atan, exp, sinh, cosh, tanh,
                                       log, tan, asinh, acosh, atanh, log1p, expm1, cbrt, exp10)
      @test which(f, (Vec{8,T},)).module === VM
    end
    for T in (Float32, Float64), f in (atan, hypot)
      @test which(f, (Vec{8,T}, Vec{8,T})).module === VM
    end
    # dadd2_exact's products are exact only up to this limit
    @test VM.TRIG_LIMIT_F32 <= 2f0^15
  end

  # Val(false): the formulas without FMA (on a CPU with FMA the muladds still fuse; the CPU
  # clones without FMA were checked separately)
  @testset "Accuracy against BigFloat, with and without FMA, $T" for T in (Float64, Float32)
    W = T == Float64 ? 8 : 16
    setprecision(BigFloat, 256) do
      for (name, (f, fref, pts)) in VM_CASES
        xs = pts(T)
        refs = [vm_base(fref, big(x)) for x in xs]
        for fm in (Val(true), Val(false))
          ys = vm_lanes(x -> f(x, fm), xs, Val(W))
          err = maximum(vm_ulps(y, r) for (y, r) in zip(ys, refs))
          @test err <= vm_maxulp(name, T) || (@show name T fm err; false)
        end
      end
    end
  end

  # (isequal: the sign of a NaN from sin and sincos of NaN may differ, see vecmath.jl)
  @testset "Equal bits for every lane width, $T" for T in (Float64, Float32)
    for (name, (f, _, pts)) in VM_CASES
      xs = pts(T)
      # each path against itself: the Base methods (this CPU's path), the formulas without FMA
      for g in (VM_BASE[name], x -> f(x, Val(false)))
        y8 = vm_lanes(g, xs, Val(8))
        for W in (1, 2, 4, 16)
          @test isequal(vm_lanes(g, xs, Val(W)), y8) || (@show name T g W; false)
        end
      end
    end
  end

  @testset "Large arguments of sin, cos, sincos: Base per lane, $T" for T in (Float64, Float32)
    L = T == Float64 ? 2.0^32 : 2f0^15
    xs = T[L, nextfloat(L), -nextfloat(L), 3L, 1e3L, floatmax(T), -floatmax(T), Inf, -Inf, NaN,
           0.5, -2, prevfloat(L), 1e-20, -0.0, 100]
    v = Vec{16,T}(Tuple(xs))
    s, c = sincos(v)
    for (i, x) in enumerate(xs)
      if abs(x) > L || isnan(x)
        @test isequal(sin(v)[i], vm_base(sin, x)) && isequal(cos(v)[i], vm_base(cos, x))
        @test isequal(s[i], vm_base(sin, x)) && isequal(c[i], vm_base(cos, x))
      else
        @test all(y -> abs(y[1] - y[2](x)) <= 2eps(T),
                  ((sin(v)[i], sin), (cos(v)[i], cos), (s[i], sin), (c[i], cos)))
      end
    end
    @test isnan(sin(Vec{8,T}(Inf))[1]) && isnan(sincos(Vec{8,T}(-Inf))[2][1])
  end

  @testset "Special values, $T" for T in (Float64, Float32)
    vv(x) = Vec{8,T}(T(x))
    z = T == Float64 ? -0.0 : 0f0 # (Float32: +0 as before, -0 cost 2%)
    @test sin(vv(-0.0))[1] === z && sincos(vv(-0.0))[1][1] === z
    @test asin(vv(0))[1] === zero(T) && atan(vv(0))[1] === zero(T)
    @test sinh(vv(0))[1] === zero(T) && tanh(vv(0))[1] === zero(T)
    @test acos(vv(0))[1] === acos(zero(T)) && acos(vv(-0.0))[1] === acos(zero(T))
    @test atan(vv(Inf))[1] === atan(T(Inf)) && atan(vv(-Inf))[1] === atan(-T(Inf))
    @test isnan(tanh(vv(NaN))[1]) && isnan(sinh(vv(NaN))[1]) && isnan(exp(vv(NaN))[1])
    # Beyond SLEEF's overflow of sinh, cosh and in exp's subnormal range: Base per lane
    xs = T == Float64 ? T[709.79, 710.0, 710.47, -710.3, -709.9, 711, -745.0, -720.5] :
                        T[88.73, 88.9, 89.3, -89.2, 89.41, 90, -100.5, -90.25]
    @test vm_same(sinh(Vec{8,T}(Tuple(xs))), Vec{8,T}(Tuple(sinh.(xs))))
    @test vm_same(cosh(Vec{8,T}(Tuple(xs))), Vec{8,T}(Tuple(cosh.(xs))))
    T == Float64 && @test vm_same(exp(Vec{8,T}(Tuple(xs))), Vec{8,T}(Tuple(exp.(xs))))
  end

  @testset "atan(y, x), $T" for T in (Float64, Float32)
    W = T == Float64 ? 8 : 16
    # Zeros, infinities and NaN as Base (signs of zeros included); the other pairs by ulp below
    sv = T[0, -0.0, nextfloat(T(0)), -nextfloat(T(0)), floatmin(T), -floatmin(T), 1, -1,
           floatmax(T), -floatmax(T), Inf, -Inf, NaN]
    gy, gx = [y for y in sv for x in sv], [x for y in sv for x in sv]
    ex = .!isfinite.(gy) .| .!isfinite.(gx) .| iszero.(gy) .| iszero.(gx)
    for f in (atan, (y, x) -> VM._atan2(y, x, Val(false))), w in (Val(W), Val(1))
      @test isequal(vm_lanes2(f, gy[ex], gx[ex], w), atan.(gy[ex], gx[ex]))
    end
    ys, xs = vm_atan2(T)
    ys, xs = [ys; gy[.!ex]], [xs; gx[.!ex]]
    setprecision(BigFloat, 256) do
      refs = [atan(big(y), big(x)) for (y, x) in zip(ys, xs)]
      for fm in (Val(true), Val(false))
        zs = vm_lanes2((y, x) -> VM._atan2(y, x, fm), ys, xs, Val(W))
        err = maximum(vm_ulps(z, r) for (z, r) in zip(zs, refs))
        @test err <= 1 || (@show T fm err; false)
      end
    end
    # Equal bits for every lane width, on each path
    for f in (atan, (y, x) -> VM._atan2(y, x, Val(false)))
      z8 = vm_lanes2(f, ys, xs, Val(8))
      for w in (1, 2, 4, 16)
        @test isequal(vm_lanes2(f, ys, xs, Val(w)), z8) || (@show T f w; false)
      end
    end
  end

  # Functions not ported: Base's per lane (or SIMD.jl's LLVM intrinsics), never an exception
  @testset "Per-lane functions, $T" for T in (Float64, Float32)
    xs = T[-Inf, -3, -1, -0.5, -0.0, 0.25, 1, 1.5, 3, 40, Inf, NaN, 0.9, -0.9, 1e-30, -1e30]
    v = Vec{16,T}(Tuple(xs))
    for f in (tan, asinh, acosh, atanh, log1p, expm1, cbrt, exp10)
      @test vm_same(f(v), Vec{16,T}(Tuple(vm_base.(f, xs))))
    end
    @test vm_same(hypot(v, 2v), Vec{16,T}(Tuple(hypot.(xs, 2xs))))
    @test vm_same(hypot(v, T(2)), Vec{16,T}(Tuple(hypot.(xs, T(2)))))
    @test vm_same(hypot(T(2), v), Vec{16,T}(Tuple(hypot.(T(2), xs))))
    # (SIMD.jl's: libm per lane; Base throws for (-Inf)^1.5, libm gives Inf. Subnormal results
    # within floatmin: Windows' powf(1f-30, 1.5f0) is 0)
    for f in (exp2, log2, log10, (x -> x^T(1.5)), (x -> T(-2)^x), (x -> x^x))
      y = f(v)
      @test all(i -> !isfinite(xs[i]) ||
                     (r = vm_base(f, xs[i]); isnan(r) ? isnan(y[i]) :
                      isapprox(y[i], r; rtol=sqrt(eps(T)), atol=floatmin(T))), 1:16)
    end
  end

  @testset "gaussian_random per lane, in lane order" begin
    s1, s2 = Vec{8,Float64}(ntuple(i -> 0.1i, 8)), Vec{8,Float64}(ntuple(i -> 2.0 + i, 8))
    BeamTracking.Random.seed!(17)
    r1, r2 = BeamTracking.gaussian_random(CPU(), s1, s2)
    BeamTracking.Random.seed!(17)
    r = [(randn()*s1[i], randn()*s2[i]) for i in 1:8]
    @test ntuple(i -> r1[i], 8) == Tuple(first.(r)) && ntuple(i -> r2[i], 8) == Tuple(last.(r))
  end
end
