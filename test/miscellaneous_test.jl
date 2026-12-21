using Test
using AtomicAndPhysicalConstants
import BeamTracking as BT

@testset "Miscellaneous" begin
  # The coordinate arrays of the explicit SIMD loops (BT._LaneArray) index lanes of particles as
  # SIMD.jl does: compared on matrices, views with an offset, and a state vector
  @testset "Lanes of particles" begin
    for (T, N) in ((Float64, 8), (Float32, 16), (Float64, 2), (UInt8, 16))
      a = T.(reshape(1:(N+5)*6, N+5, 6)); x = BT.SIMD.Vec(ntuple(j -> T(100 + j), N))
      for b in (a, view(a, :, 2:5), view(vec(a), 4:N+5))
        l = BT._lane_array(b); @test l isa BT._LaneArray
        I = ndims(b) == 2 ? (3,) : ()
        for k in (1, 2, size(b, 1) - N + 1)
          r = BT.SIMD.VecRange{N}(k)
          @test l[r, I...] === b[r, I...] && (@inbounds l[r, I...]) === b[r, I...]
          c = copy(parent(b)); l[r, I...] = x; ref = copy(parent(b)); parent(b) .= c
          b[r, I...] = x; @test parent(b) == ref; parent(b) .= c
          l[r, I...] = T(7); @test all(==(T(7)), b[k:k+N-1, I...]); parent(b) .= c
        end
        @test l[2, I...] === b[2, I...] && size(l) == size(b) && eltype(l) == T
        n = size(b, 1)
        for k in (0, n - N + 2, typemax(Int) - N + 2)
          @test_throws BoundsError l[BT.SIMD.VecRange{N}(k), I...]
          @test_throws BoundsError (l[BT.SIMD.VecRange{N}(k), I...] = x)
        end
        ndims(b) == 2 && @test_throws BoundsError l[BT.SIMD.VecRange{N}(1), 0]
        ndims(b) == 2 && @test_throws BoundsError l[BT.SIMD.VecRange{N}(1), size(b, 2) + 1]
      end
    end
    @test BT._lane_array(view(zeros(5, 6), 1:2:5, :)) isa SubArray  # not contiguous: not wrapped
    @test BT._lane_array(nothing) === nothing
  end

  @test Beamlines.R_to_v(Species("He--"), -0.3) ≈ 1.4442639106654184e7

  # Energy conversions must be consistent for any charge state (|Z| != 1 included).
  @testset "Energy conversions $name" for (name, R) in (("electron", -1.0), ("proton", 1.0),
                                    ("He++", 1.0), ("He--", -0.3), ("C+6", 1.0), ("C+6", 20.0))
    sp = Species(name)
    E = Beamlines.R_to_E(sp, R)
    beta_gamma = Beamlines.R_to_beta_gamma(sp, R)
    @test Beamlines.R_to_gamma(sp, R) ≈ E/massof(sp)
    @test Beamlines.R_to_gamma(sp, R) ≈ sqrt(1 + beta_gamma^2)
    @test Beamlines.R_to_v(sp, R) ≈ BT.beta_gamma_to_v(beta_gamma)
    @test Beamlines.R_to_v(sp, R) ≈ Beamlines.E_to_v(sp, E)
    @test Beamlines.R_to_v(sp, R) < BT.C_LIGHT
    @test Beamlines.E_to_R(sp, E) ≈ R
    @test Beamlines.pc_to_R(sp, Beamlines.R_to_pc(sp, R)) ≈ R
  end

  # sincu/sinhcu to machine precision (BigFloat reference) for every argument, including where
  # the series takes over (a series to x^2 below 0.004 was off by 2e-12), and accurate derivatives
  @testset "sincu, sinhcu" begin
    xs = vcat(0.0, 10 .^ range(-12, log10(3.0), length=1001), 0.1 .+ (-3:3) .* eps(0.1), 0.004)
    xs = vcat(xs, -xs)
    ref(f, x) = x == 0 ? big(1.0) : f(big(x))/big(x)
    for T in (Float64, Float32), (f, g) in ((BT.sincu, sin), (BT.sinhcu, sinh))
      @test maximum(x -> abs(f(T(x)) - ref(g, T(x)))/ref(g, T(x)), xs) < eps(T)
    end
    dref(x) = (cos(big(x))*big(x) - sin(big(x)))/big(x)^2
    @test maximum(x -> abs(ForwardDiff.derivative(BT.sincu, x) - dref(x))/abs(dref(x)),
                  filter(!iszero, xs)) < 1e-12
    @test ForwardDiff.derivative(y -> ForwardDiff.derivative(BT.sincu, y), 0.0) ≈ -1/3
  end

  # one_sincu = 1 - sincu, one_sinhcu = 1 - sinhcu without the cancellation near 0 (BigFloat
  # reference): the series for |x| < 2, the functions above, and derivatives; for a TPS the scalar
  # part of 1 - sincu(x) of GTPSA had the cancellation (at 1e-8 all of it)
  @testset "one_sincu, one_sinhcu" begin
    xs = vcat(10 .^ range(-12, 0, length=1001)[1:end-1], 1 - 1e-12, range(1, 1.01, length=101),
              range(1, 3, length=101))
    xs = vcat(xs, -xs)
    t = vars(Val(Descriptor(1, 3)))[1]
    # (measured at these points, 10^5 in [1, 1.01] and 3*10^5 random ones in each of [1e-12, 2]
    # (log-uniform), [0.25, 2] and [2, 10]: at most 1.7 and 1.9 eps in the series; above 2, where
    # 1 - sin(x)/x and 1 - sinh(x)/x cancel by a factor 1.8 and 2.2, 0.9 and 2.6 eps, 1.3 at these
    # points). Vecs: all lanes in the series, or not
    for (f, s, c, n) in ((BT.one_sincu, sin, cos, 2), (BT.one_sinhcu, sinh, cosh, 2.5))
      ref(x) = 1 - s(big(x))/big(x)
      for T in (Float64, Float32)
        @test maximum(x -> abs(f(T(x)) - ref(T(x)))/abs(ref(T(x))), xs) < n*eps(T)
        for x4 in ((1e-3, -0.5, 1.5, 1e-8), (1e-3, -0.5, 2.5, 1e-8))
          @test all(abs.(Tuple(f(BT.SIMD.Vec(T.(x4)...))) .- ref.(T.(x4))) .<
                    n*eps(T) .* abs.(ref.(T.(x4))))
        end
      end
      dref(x) = (s(big(x)) - big(x)*c(big(x)))/big(x)^2
      @test maximum(x -> abs(ForwardDiff.derivative(f, x) - dref(x))/abs(dref(x)), xs) < 1e-15
      @test f(0.0) == 0 && ForwardDiff.derivative(f, 0.0) == 0
      for x0 in (1e-8, 1e-3, 0.5, 2.0)
        y = f(x0 + t)
        @test abs(y[0] - ref(x0)) < 2*eps(Float64)*abs(ref(x0))
        @test abs(y[1] - dref(x0)) < 1e-14*abs(dref(x0))
      end
    end
  end

  # log1p_s = log(1 + x) without the cancellation of 1 + x (BigFloat reference): floats and Vecs
  # (all lanes in the series |x| < 0.1, or log1p lane by lane), Duals, and the scalar part of a TPS
  @testset "log1p_s" begin
    xs = vcat(10 .^ range(-12, 0, length=1001), range(0.09, 0.11, length=101), 3.0, 100.0)
    xs = vcat(xs, -xs[xs .< 1], -1 + 1e-6)
    ref(x) = log1p(big(x))
    for T in (Float64, Float32)
      @test maximum(x -> abs(BT.log1p_s(T(x)) - ref(T(x)))/abs(ref(T(x))), xs) < 2*eps(T)
      for x4 in ((1e-3, -0.05, 0.09, 1e-8), (1e-3, -0.05, 0.2, 1e-8))
        v = BT.log1p_s(BT.SIMD.Vec(T.(x4)...))
        @test all(abs.(Tuple(v) .- ref.(T.(x4))) .< 2*eps(T) .* abs.(ref.(T.(x4))))
      end
    end
    @test maximum(x -> abs(ForwardDiff.derivative(BT.log1p_s, x) - 1/(1 + big(x)))*(1 + x), xs) <
          2*eps(Float64)
    t = vars(Val(Descriptor(1, 3)))[1]
    for x0 in (1e-10, 1e-3, -0.5, 2.0)
      y = BT.log1p_s(x0 + t)
      @test abs(y[0] - ref(x0)) < eps(Float64)*abs(ref(x0))
      @test all(abs(y[k] - (-1)^(k + 1)/(k*(1 + big(x0))^k)) < 4*eps(Float64)/(1 + x0)^k
                for k in 1:3)
    end
  end

  # sincos_quaternion: sin(sqrt(x))/sqrt(x) and cos(sqrt(x)) (sinh, cosh for x < 0) to within eps
  # (BigFloat reference), with the series for |x| < 1 and the functions outside, and derivatives
  # (the previous small-x branch had them 1e-8 off)
  @testset "sincos_quaternion" begin
    sq(x) = x == 0 ? (big(1.0), big(1.0)) : x > 0 ? (sin(sqrt(big(x)))/sqrt(big(x)), cos(sqrt(big(x)))) :
                                                      (sinh(sqrt(-big(x)))/sqrt(-big(x)), cosh(sqrt(-big(x))))
    rel(a, b) = abs(big(a) - b)/abs(b)
    xs = vcat(0.0, 10 .^ range(-12, 0, length=1001), 1 - 1e-12)
    xs = vcat(xs, -xs)
    for T in (Float64, Float32, Float16)
      @test maximum(x -> maximum(rel.(BT.sincos_quaternion(T(x)), sq(T(x)))), xs) < 2*eps(T)
      # outside the series: the functions
      @test all(x -> BT.sincos_quaternion(T(x)) === BT._sincos_quaternion(T(x)), (1.0, -1.0, 2.5, -30.0))
      # of x and -x together (0.55 and 0.50 eps; controls: 1/15! as 1/14! fails Float64 by 6e4 eps,
      # s(-x) with R_e - x*R_o by 2e12 and 4e3 eps)
      @test maximum(x -> maximum(rel.(BT.sincos_quaternion_pm(T(x)), (sq(T(x))..., sq(-T(x))...))),
                    filter(x -> abs(T(x)) < 1, xs)) < eps(T)
      @test all(x -> BT.sincos_quaternion_pm(T(x)) ===
                     (BT._sincos_quaternion(T(x))..., BT._sincos_quaternion(-T(x))...),
                (1.0, -2.5, 30.0))
      # in the lanes of a SIMD vector, as in the tracking kernels (0.44 and 0.22 eps; control: the
      # sign of x*R_o, 2e13 and 4e4 eps)
      xv = T.((0.3, -0.999, 1e-5, -0.7))
      pv = BT.sincos_quaternion_pm(BT.SIMD.Vec(xv))
      @test all(j -> maximum(rel.(getindex.(pv, j), (sq(xv[j])..., sq(-xv[j])...))) < eps(T), 1:4)
      # a SIMD.Vec with a lane >= 1 takes the functions in every lane: lanes below the threshold
      # of their type (those of _sincos_quaternion) take 1 - x/6, 1 - x/2 as a scalar does
      # (Float32 lanes once took the Float64 threshold 7.3e-8 and sin, cos, which differ)
      if T != Float16 # (Float16 particles are not tracked in lanes: no sinh for Vecs of Float16)
        thr = T == Float32 ? sqrt(24*eps(T)) : 7.3e-8
        xt = T.((0.9, -0.9, 0.3, -0.3, 0.05, -0.05, 0.01) .* thr)
        s, c = BT._sincos_quaternion(BT.SIMD.Vec(T(2), xt...))
        @test all(j -> (s[j+1], c[j+1]) === BT._sincos_quaternion(xt[j]), eachindex(xt))
      end
      # (the same for the constants of the number type)
      @test BT.c_light(BT.SIMD.Vec{4,T}) === T(C_LIGHT) && BT.float_type(BT.SIMD.Vec{4,T}) == T
    end
    dsq(x, k) = (h = big(1e-30); (sq(x + h)[k] - sq(x - h)[k])/(2h))
    for k in 1:2
      @test maximum(x -> rel(ForwardDiff.derivative(y -> BT.sincos_quaternion(y)[k], x), dsq(x, k)),
                    filter(x -> abs(x) > 1e-300, xs)) < 1e-14
      # of -x from sincos_quaternion_pm: -sq'(-x), 2.2e-16 (controls: without the minus the error
      # is 2; s(-x), c(-x) with R_e - x*R_o 8e-3, 2e-2)
      @test maximum(x -> rel(ForwardDiff.derivative(y -> BT.sincos_quaternion_pm(y)[k + 2], x),
                             -dsq(-x, k)), filter(x -> abs(x) > 1e-300, xs)) < 1e-14
    end
    # Float32 and Float16 (also in Vecs and first-order Duals) take a series through x^6
    # (values above): Dual{Float32} derivatives (1.0 eps; controls: c without x^5/10! 24 eps,
    # 1/9! as 1/10! 510 eps; the series through x^6 for Float64 fails its values above by 1e5 eps)
    x32 = filter(x -> 0 < abs(x) < 1, Float32.(xs))
    for k in 1:4
      @test maximum(x -> rel(ForwardDiff.derivative(y -> BT.sincos_quaternion_pm(y)[k], x),
                             k <= 2 ? dsq(x, k) : -dsq(-x, k - 2)), x32) < 2*eps(Float32)
    end
  end

  # quat_mul renormalizes the product in Float32: |q|^2 - 1 of a spin rotated 10^4 times by the
  # same rotation is below 4 eps at the end (0.3 eps, at most 1.6 eps on the way; 3546 eps without
  # the renormalization), also after 2000 turns through a bend and a quadrupole (0.2 eps, at most
  # 1.6; 961 eps without). SIMD vectors of Float32 lane by lane as single numbers; Float64 is the
  # plain product
  @testset "quat_mul renormalization" begin
    plain(q1, a2, b2, c2, d2) = ((a1, b1, c1, d1) = q1; (a1*a2 - b1*b2 - c1*c2 - d1*d2,
      a1*b2 + b1*a2 + c1*d2 - d1*c2, a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2))
    nrm(q) = sum(abs2, big.(q)) - 1
    for T in (Float32, Float64)
      q1 = BT.expq(T.((0, 2e-3, 0)), true)
      q = qp = (one(T), zero(T), zero(T), zero(T))
      for _ in 1:10^4
        q = BT.quat_mul(q1, q...)
        qp = plain(q1, qp...)
      end
      T == Float32 ? (@test abs(nrm(q)) < 4*eps(T)) : (@test q === qp)
    end
    # Duals of Float32, also nested (second derivatives), are renormalized as Float32: their values
    # are those of Float32 (before, they drifted like the plain product)
    val(x) = x isa ForwardDiff.Dual ? val(ForwardDiff.value(x)) : x
    D1 = ForwardDiff.Dual{:a,Float32,1}
    D2 = ForwardDiff.Dual{:b,D1,1}
    q132 = BT.expq(Float32.((0, 2e-3, 0)), true)
    for D in (D1, D2)
      q1d = map(D, q132)
      qd = (one(D), zero(D), zero(D), zero(D))
      q32 = (1f0, 0f0, 0f0, 0f0)
      for _ in 1:10^4
        qd = BT.quat_mul(q1d, qd...)
        q32 = BT.quat_mul(q132, q32...)
      end
      @test map(val, qd) === q32
    end
    ws = [Float32.((1e-3*i, -2e-3, 0.3*(i - 4))) for i in 1:8]
    q1s = [BT.expq(w, true) for w in ws]
    q2s = [BT.quat_mul(q, 0.6f0, 0, 0.8f0, 0) for q in reverse(q1s)]
    lanes(qs) = ntuple(k -> BT.SIMD.Vec(ntuple(i -> qs[i][k], 8)), 4)
    qv = BT.quat_mul(lanes(q1s), lanes(q2s)...)
    @test all(i -> ntuple(k -> qv[k][i], 4) === BT.quat_mul(q1s[i], q2s[i]...), 1:8)
    # The rotations of the orbit coordinates (misalignments, tilts) are the plain products, also
    # in Float32 (15 of these 40 differ when they are renormalized like the spin)
    for k in 1:20
      x, y, z = Float32.((0.1*sin(k), 0.1*cos(3k), 3*sin(5k)))
      c, s = (cos(x/2), cos(y/2), cos(z/2)), (sin(x/2), sin(y/2), sin(z/2))
      @test BT.rot_quaternion(x, y, z) ===
            plain((c[2], 0, s[2], 0), plain((c[1], s[1], 0, 0), c[3], 0, 0, s[3])...)
      @test BT.inv_rot_quaternion(x, y, z) ===
            plain((c[3], 0, 0, -s[3]), plain((c[1], -s[1], 0, 0), c[2], 0, -s[2], 0)...)
    end
    e = Species("electron")
    bl = Beamline([SBend(L=1.0, g=0.01), Quadrupole(L=0.5, Kn1=0.1)]; E_ref=18e9, species_ref=e)
    b = Bunch(Float32[1e-3 0 -1e-3 0 0 1e-4; 0 0 0 0 0 0], Float32[0.6 0.8 0 0; 1 0 0 0];
              species=e)
    for _ in 1:2000; track!(b, bl; notify=false); end
    @test maximum(i -> abs(nrm(b.coords.q[i, :])), 1:2) < 4*eps(Float32)
    # Tracking with spin: a Dual of Float32 has the values of Float32 (where both run the same
    # code: not in bends, whose series are for numbers only), a nested Dual those of the
    # first-order Dual, also in bends, with the same first derivatives: the single precision paths
    # and the lowering of the parameters to Float32 (not Float64) apply to nested Duals too
    v0 = Float32[1e-3 2e-4 -1e-3 1e-4 1e-3 1e-4; -2e-3 0 5e-4 -1e-4 0 -2e-4]
    q0 = Float32[0.6 0.8 0 0; 1 0 0 0]
    function trk(T, eles)
      v = T == Float32 ? copy(v0) :
          [D1(v0[i, k], ForwardDiff.Partials((Float32(k == 1),))) for i in 1:2, k in 1:6]
      T == D2 && (v = map(x -> D2(x, ForwardDiff.Partials((zero(D1),))), v))
      bb = Bunch(v, T.(q0); species=e)
      blb = Beamline(eles; E_ref=18e9, species_ref=e)
      for _ in 1:50; track!(bb, blb; notify=false); end
      return bb.coords
    end
    straight = [Quadrupole(L=0.5, Kn1=0.4, Ks1=0.05), Sextupole(L=0.2, Kn2=1.2),
                Solenoid(L=1.0, Ksol=0.3), RFCavity(L=0.5, voltage=1e6, rf_frequency=5e8, phi0=0.3)]
    c32, c1, c2 = trk(Float32, straight), trk(D1, straight), trk(D2, straight)
    @test map(val, c1.v) == c32.v && map(val, c1.q) == c32.q
    @test map(val, c2.v) == c32.v && map(val, c2.q) == c32.q
    bent = [SBend(L=2.0, angle=pi/20, e1=0.05, e2=0.03), straight...]
    c1, c2 = trk(D1, bent), trk(D2, bent)
    @test map(val, c2.v) == map(val, c1.v) && map(val, c2.q) == map(val, c1.q)
    @test map(x -> ForwardDiff.partials(ForwardDiff.value(x))[1], c2.v) ==
          map(x -> ForwardDiff.partials(x)[1], c1.v)
  end

  # Series of the exact bend (asin_s, sincos_s, sin_s, atan2_s) to within eps over their ranges,
  # and the functions themselves outside them and for Duals
  @testset "Bend series" begin
    grid(m) = (g = vcat(0.0, m .* 10 .^ range(-10, 0, length=501), m*(1 - 1e-12)); vcat(g, -g))
    rel(a, b) = abs(big(a) - b)/max(abs(b), big(floatmin(Float64)))
    for T in (Float64, Float32)
      @test maximum(x -> rel(BT.asin_s(T(x)), asin(big(T(x)))), grid(0.05)) < 1.5*eps(T)
      @test maximum(x -> rel(BT.sincos_s(T(x))[1], sin(big(T(x)))), grid(0.1)) < 1.5*eps(T)
      @test maximum(x -> rel(BT.sincos_s(T(x))[2], cos(big(T(x)))), grid(0.1)) < 1.5*eps(T)
      @test maximum(x -> rel(BT.sin_s(T(x)), sin(big(T(x)))), grid(0.1)) < 1.5*eps(T)
      @test maximum(r -> rel(BT.atan2_s(3*T(r), T(3)), atan(big(3*T(r))/3)), grid(0.05)) < 1.5*eps(T)
    end
    @test BT.asin_s(0.3) === asin(0.3) && BT.sincos_s(0.5) === sincos(0.5) && BT.sin_s(0.5) === sin(0.5)
    @test BT.atan2_s(0.1, -1.0) === BT.atan2(0.1, -1.0) && BT.atan2_s(0.1, 1.0) === BT.atan2(0.1, 1.0)
    d = ForwardDiff.Dual(0.01, 1.0)
    @test BT.asin_s(d) === asin(d) && BT.sincos_s(d) === sincos(d) && BT.atan2_s(d, 2d) === BT.atan2(d, 2d)
  end

  # Float16 particles are tracked one at a time, not in SIMD lanes: VecMath and SIMD.jl
  # have no sinh, atan, ... for Vecs of Float16 (a MethodError before). Elements that call
  # them: a strong quadrupole (sinh, cosh), bends (atan), spin in a solenoid and exact bends
  # (sincos, which SIMDMathFunctions lacked too). Protons: γ0² of a GeV electron overflows Float16
  @testset "Float16 Bunch of several particles" begin
    p = Species("proton"); E0 = 3e9; R = Beamlines.E_to_R(p, E0)
    he = (fringe_in=HardEdge(), fringe_out=HardEdge())
    eles = ("quadrupole" => Quadrupole(L=0.5, Kn1=80.0; he...),
            "solenoid" => Solenoid(L=1.0, Ksol=0.5; he...),
            "bend" => SBend(L=1.0, g=0.5, Kn0=0.51, e1=0.1, e2=-0.05; he...),
            "exact bend" => SBend(L=1.0, g=1.0, Kn0=1.0, e1=0.2, tracking_method=Exact(); he...))
    v0 = 1e-4 .* sin.((1:45) .* (1:6)')
    q0 = cos.((1:45) .* (1:4)'); q0 ./= sqrt.(sum(abs2, q0; dims=2))
    @testset "$name, spin $spin" for (name, ele) in eles, spin in (false, true)
      bl = Beamline([ele]; E_ref=E0, species_ref=p)
      b1 = Bunch(Float16.(v0), spin ? Float16.(q0) : nothing; species=p, p_over_q_ref=R)
      b2 = Bunch(Float16.(v0[1:1, :]), spin ? Float16.(q0[1:1, :]) : nothing; species=p,
                 p_over_q_ref=R)
      track!(b1, bl; notify=false)
      track!(b2, bl; notify=false)
      @test all(isfinite, b1.coords.v) && (!spin || all(isfinite, b1.coords.q))
      @test isequal(b1.coords.v[1:1, :], b2.coords.v) &&
            (!spin || isequal(b1.coords.q[1:1, :], b2.coords.q))
    end
  end
end
