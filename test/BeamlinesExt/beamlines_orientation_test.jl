@testset "Quadrupoles and straight dipoles in any orientation" begin
  # MatrixKick tracks an upright quadrupole plane by plane with its strength of either sign, and a
  # skew or tilted one with the coupled solution, written with functions of the strength matrix
  # (quadrupole_functions), without rotating into the magnet's frame. A straight BendKick dipole
  # without a skew component is not rotated either. Rotations made the maps non-analytic at zero
  # strength (sqrt, atan) and, by rounding (sin(π) ≠ 0), coupled the planes of upright magnets.
  e = Species("electron")
  R = Beamlines.pc_to_R(e, 1e9)
  v0 = [1e-3 1e-4 -1e-3 2e-4 1e-3 1e-4; -2e-3 0 1e-3 -1e-4 0 -2e-4; 1e-4 0 1e-4 0 0 0]
  q0 = repeat([1.0 0 0 0], 3)
  line(els) = Beamline(els; species_ref=e, p_over_q_ref=R)
  quad(; kw...) = LatElement(; L=0.5, tracking_method=MatrixKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge(), kw...)
  kicker(; kw...) = LatElement(; L=0.5, tracking_method=BendKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge(), kw...)
  function run(els; v=v0)
    b = Bunch(copy(v), repeat([1.0 0 0 0], size(v, 1)))
    track!(b, line(els))
    return b.coords.v, b.coords.q
  end
  function linear_map(el)
    b = Bunch(collect(transpose(vars(Val(D1)))); p_over_q_ref=R)
    track!(b, line([el]))
    return GTPSA.jacobian(b.coords.v)
  end

  @testset "Upright magnets do not couple the planes" begin
    # (exactly: with the rotation by π the x-y terms were 7.8e-17)
    for el in (quad(Kn1=-0.36), quad(Kn1=0.36), kicker(Kn0=-2e-3), kicker(Kn0=-1e-3, Kn1=0.2))
      M = linear_map(el)
      @test all(iszero, M[1:2, 3:4]) && all(iszero, M[3:4, 1:2])
    end
  end

  @testset "Tilts" begin
    # A quadrupole tilted by π/2 is the upright one of opposite strength (to the rounding of
    # sin(π) in the rotated strengths), orbit and spin
    for k in (0.36, -0.36)
      (va, qa), (vb, qb) = run([quad(Kn1=k, tilt1=pi/2)]), run([quad(Kn1=-k)])
      @test maximum(abs, va - vb) < 1e-17
      @test maximum(abs, qa - qb) < 1e-17
    end
    # A tilted field is the same quadrupole tilted by its alignment (rotated at its ends instead)
    for θ in (0.13, -0.7, pi/4)
      (va, qa), (vb, qb) = run([quad(Kn1=0.36, tilt1=θ)]), run([quad(Kn1=0.36, tilt=θ)])
      vc, _ = run([quad(Kn1=0.36, tilt=-θ)])
      @test maximum(abs, va - vb) < 1e-17
      @test maximum(abs, qa - qb) < 1e-15
      @test maximum(abs, va - vc) > 1e-5 # (control)
    end
  end

  @testset "The coupled solution reduces to the upright one" begin
    # Kernel level, one step: the skew solution with ks1 = 0 against the plane-by-plane one
    tilde_m = massof(e)/1e9
    gamsqr_0 = 1 + 1/tilde_m^2
    beta_0 = 1/sqrt(1 + tilde_m^2)
    a = gyromagnetic_anomaly(e)
    function kstep(k1, ks1)
      c = Coords(fill(STATE_ALIVE, 3), copy(v0), copy(q0), nothing, ())
      args = (0.0, nothing, beta_0, gamsqr_0, tilde_m, a, k1, ks1, SA[2], SA[k1],
              SA[something(ks1, 0.0)], 0.5)
      BeamTracking.launch!(c, make_kernel_call(BeamTracking.mkm_quadrupole!, args))
      return c.v, c.q
    end
    for k1 in (0.36, -0.36, 0.0, 2.5)
      (va, qa), (vb, qb) = kstep(k1, nothing), kstep(k1, 0.0)
      @test maximum(abs, va - vb) < 1e-18
      @test maximum(abs, qa - qb) < 1e-17
    end
    # Both paths are type stable, with and without spin (as the kernel tests, from Julia 1.11)
    if VERSION >= v"1.11"
      for ks1 in (nothing, 0.1), q in (nothing, copy(q0))
        c = Coords(fill(STATE_ALIVE, 3), copy(v0), q, nothing, ())
        args = (0.0, nothing, beta_0, gamsqr_0, tilde_m, a, 0.3, ks1, SA[2], SA[0.3],
                SA[something(ks1, 0.0)], 0.5)
        @test_opt BeamTracking.mkm_quadrupole!(1, c, args...)
      end
    end
  end

  @testset "Derivatives at zero strength" begin
    # Taylor series (GTPSA) and ForwardDiff against central differences (before: GTPSA ended the
    # process in sqrt(0), ForwardDiff gave NaN)
    xfin(el, p) = (b = Bunch(v0[1:1, :] .* one(p)); track!(b, line([el])); b.coords.v[1, :])
    k = prms(Val(D1_1))[1]
    for mkel in (p -> quad(Kn1=p), p -> quad(Ks1=p), p -> quad(Kn1=p, Ks1=0.1),
                 p -> quad(Kn1=0.3, tilt1=p), p -> quad(Kn1=p, tilt1=0.2), p -> kicker(Kn0=p),
                 p -> kicker(Kn0=p, Kn1=0.2))
      b = Bunch([TPS64{D1_1}(x) for x in v0[1:1, :]])
      track!(b, line([mkel(0.0 + k)]))
      dtps = [GTPSA.deriv(t, 7)[0] for t in b.coords.v[1, :]]
      ddual = ForwardDiff.derivative(p -> xfin(mkel(p), p), 0.0)
      h = 1e-5
      dcd = (xfin(mkel(h), h) - xfin(mkel(-h), h))/2h
      # (the differences have the error h² f'''/6: 1.6e-12 of 0.5 for the kicker)
      scale = maximum(abs, dtps)
      @test maximum(abs, dtps - ddual) < 1e-14*scale
      @test maximum(abs, dtps - dcd) < 1e-8*scale
    end
    # Tilts and skew dipoles with a knob at zero are rotations (a TPS knob at zero compares
    # equal to 0 with ==; before, the rotation was left out and its derivative was zero)
    for mkel in (p -> kicker(Kn0=1e-3, Ks0=p),
                 p -> LatElement(L=1.0, angle=0.02, tilt_ref=p, tracking_method=BendKick(), fringe_in=HardEdge(cylindrical_dipole=false), fringe_out=HardEdge(cylindrical_dipole=false)),
                 p -> LatElement(L=1.0, angle=0.02, tilt_ref=p, tracking_method=Exact(), fringe_in=HardEdge(cylindrical_dipole=false), fringe_out=HardEdge(cylindrical_dipole=false)))
      b = Bunch([TPS64{D1_1}(x) for x in v0[1:1, :]])
      track!(b, line([mkel(0.0 + k)]))
      dtps = [GTPSA.deriv(t, 7)[0] for t in b.coords.v[1, :]]
      ddual = ForwardDiff.derivative(p -> xfin(mkel(p), p), 0.0)
      @test maximum(abs, dtps - ddual) < 1e-12*maximum(abs, ddual)
      @test maximum(abs, ddual) > 1e-7
    end
    # A knob on the skew dipole of a bend at zero is not zero: such a bend can't be tracked
    # (before, the check compared the value only and the skew dipole was left out)
    b = Bunch([TPS64{D1_1}(x) for x in v0[1:1, :]])
    @test_throws ErrorException track!(b, line([kicker(angle=0.01, Ks0=0.0 + k)]))
  end

  @testset "quadrupole_functions" begin
    # cos√X - 1 = cm1_e I + cm1_o X and sin√X/√X = s_e I + s_o X for X² = q I, against BigFloat
    function ref(q)
      setprecision(256) do
        q == 0 && return (big(0), big(-1)/2, big(1), big(-1)/6)
        λ = sqrt(big(q))
        c(x) = x >= 0 ? cos(sqrt(x)) : cosh(sqrt(-x))
        s(x) = x > 0 ? sin(sqrt(x))/sqrt(x) : sinh(sqrt(-x))/sqrt(-x)
        ((c(λ) + c(-λ))/2 - 1, (c(λ) - c(-λ))/(2λ), (s(λ) + s(-λ))/2, (s(λ) - s(-λ))/(2λ))
      end
    end
    worst = 0.0
    for q in vcat(0.0, 10.0 .^ (-12:0.05:3))
      f, r = BeamTracking.quadrupole_functions(q), ref(q)
      for j in 1:4
        worst = max(worst, Float64(r[j] == 0 ? abs(f[j]) : abs(f[j] - r[j])/abs(r[j])))
      end
    end
    @test worst < 1e-15
    # The series (q < 16) and the closed forms (q >= 16) meet
    fs = BeamTracking.quadrupole_functions(prevfloat(16.0))
    fc = BeamTracking.quadrupole_functions(16.0)
    @test all(abs.(fs .- fc) .< 1e-15 .* abs.(fc))
  end

  @testset "Symplecticity of the coupled solution" begin
    # Off momentum; a weak skew quadrupole (series) and a strong one in one step (closed forms)
    Sm = zeros(6, 6)
    for i in 1:3
      Sm[2i-1, 2i] = 1
      Sm[2i, 2i-1] = -1
    end
    for el in (quad(Kn1=0.3, Ks1=0.4),
               LatElement(L=1.0, Kn1=3.0, Ks1=4.0, tracking_method=MatrixKick(order=2), fringe_in=HardEdge(), fringe_out=HardEdge()))
      b = Bunch(collect(transpose(vars(Val(D1)))) .+ [0 0 0 0 0 1e-2]; p_over_q_ref=R)
      track!(b, line([el]))
      M = GTPSA.jacobian(b.coords.v)
      @test maximum(abs, M'*Sm*M - Sm) < 1e-15*maximum(abs, M)^2
    end
  end

  @testset "Time dependent and batched strengths" begin
    # A time dependent strength that is constant in value tracks like the constant strength
    # (upright, coupled, tilted; straight dipoles), orbit and spin, Float64 and Float32
    for (el, el0) in ((quad(Kn1=-0.36 + 0*Time()), quad(Kn1=-0.36)),
                      (quad(Kn1=0.3, Ks1=0.2 + 0*Time()), quad(Kn1=0.3, Ks1=0.2)),
                      (quad(Kn1=0.3 + 0*Time(), tilt1=0.13), quad(Kn1=0.3, tilt1=0.13)),
                      (kicker(Kn0=-2e-3 + 0*Time()), kicker(Kn0=-2e-3)),
                      (kicker(Kn0=1e-3, Ks0=-1e-3 + 0*Time()), kicker(Kn0=1e-3, Ks0=-1e-3)))
      (va, qa), (vb, qb) = run([el]), run([el0])
      @test maximum(abs, va - vb) < 1e-17
      @test maximum(abs, qa - qb) < 1e-15
      b32 = Bunch(Float32.(v0); p_over_q_ref=Float32(R))
      b32c = Bunch(Float32.(v0); p_over_q_ref=Float32(R))
      track!(b32, line([el]))
      track!(b32c, line([el0]))
      @test maximum(abs, b32.coords.v - b32c.coords.v) < 1e-9
    end
    # A strength that changes sign from particle to particle (their times differ): the upright
    # solution with -Kn1(t) and the coupled one with Kn1(t) tilted by π/2 agree
    f = 0.36*sin(2pi*1e11*Time())
    (va, qa), (vb, qb) = run([quad(Kn1=-f)]), run([quad(Kn1=f, tilt1=pi/2)])
    vc, _ = run([quad(Kn1=f)])
    @test maximum(abs, va - vb) < 1e-17
    @test maximum(abs, qa - qb) < 1e-15
    @test maximum(abs, va - vc) > 1e-6 # (control: the strengths differ in sign)
    # Batched: straight dipoles of both signs and zero, tilts in one batch (the coupled solution
    # for every particle, also the untilted one), each particle as if tracked alone
    for (mk, vals) in ((x -> kicker(Kn0=x), [-2e-3, 0.0, 1e-3]),
                       (x -> quad(Kn1=0.3, tilt1=x), [0.0, 0.1, pi/2]))
      va, qa = run([mk(BatchParam(vals))])
      for p in 1:3
        vp, qp = run([mk(vals[p])]; v=v0[p:p, :])
        @test maximum(abs, vp[1, :] - va[p, :]) < 1e-17
        @test maximum(abs, qp[1, :] - qa[p, :]) < 1e-15
      end
    end
  end

  @testset "SIMD lanes with q = 0, small and large q" begin
    # Batched strengths: every particle as if tracked alone, orbit and spin
    vb = repeat(v0[1:1, :], 9) .* (1 .+ 0.1 .* (1:9))
    kn = [0.0, 0.3, 3.0, 0.0, -0.3, 3.0, 0.0, 0.1, -3.0]
    ks = [0.0, 0.1, 4.0, 0.2, 0.0, -4.0, 0.0, 0.0, 0.0]
    el(n, s) = LatElement(L=1.0, Kn1=n, Ks1=s, tracking_method=MatrixKick(order=2), fringe_in=HardEdge(), fringe_out=HardEdge())
    b = Bunch(copy(vb), repeat([1.0 0 0 0], 9))
    track!(b, line([el(BatchParam(kn), BatchParam(ks))]))
    for p in 1:9
      ba = Bunch(vb[p:p, :], [1.0 0 0 0])
      track!(ba, line([el(kn[p], ks[p])]))
      @test maximum(abs, ba.coords.v[1, :] - b.coords.v[p, :]) < 1e-17
      @test maximum(abs, ba.coords.q[1, :] - b.coords.q[p, :]) < 1e-17
    end
  end
end
