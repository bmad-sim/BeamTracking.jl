@testset "Symplectic" begin
  @testset "Kernels" begin
    function multipole_args(::Type{T}) where {T}
      ms = SA[1, 6]
      Kn0L = T(0.1)
      Ks0L = T(0)
      Kn5L = T(1000)
      Ks5L = T(0)
      knl = SA[Kn0L, Kn5L]
      ksl = SA[Ks0L, Ks5L]
      return ms, knl, ksl, -1
    end
    
    function mk_args(::Type{T}) where {T}
      L = T(2)
      k1 = T(0.1) 
      tilt = T(pi/4)
      mm = SA[2]
      kn = SA[k1*cos(-2*tilt)]
      ks = SA[k1*sin(-2*tilt)]
      a = T(0.00115965218046)
      p0c = T(10e6)
      mc2 = T(massof(Species("electron")))
      tilde_m = mc2/p0c
      gamsqr_0 = 1 + 1/tilde_m^2
      beta_0 = 1/sqrt(1 + tilde_m^2)
      return T(0), nothing, beta_0, gamsqr_0, tilde_m, a, kn[1], ks[1], mm, kn, ks, L
    end

    function dk_args(::Type{T}) where {T}
      L = T(2)
      mm = SA[3, 5]
      Kn2 = T(10)
      Ks2 = T(0)
      Kn4 = T(100)
      Ks4 = T(0)
      kn = SA[Kn2, Kn4]
      ks = SA[Ks2, Ks4]
      a = T(0.00115965218046)
      p0c = T(10e6)
      mc2 = T(massof(Species("electron")))
      tilde_m = mc2/p0c
      gamsqr_0 = 1 + 1/tilde_m^2
      beta_0 = 1/sqrt(1 + tilde_m^2)
      return T(0), nothing, beta_0, gamsqr_0, tilde_m, a, mm, kn, ks, L
    end

    function bk_straight_args(::Type{T}) where {T}
      L = T(2)
      mm = SA[1, 2]
      Kn0 = T(0.1)
      Ks0 = T(0)
      Kn1 = T(0.1)
      Ks1 = T(0)
      kn = SA[Kn0, Kn1]
      ks = SA[Ks0, Ks1]
      w = w_inv = SA[1.0 0.0 0.0 0.0]
      a = T(0.00115965218046)
      p0c = T(10e6)
      mc2 = T(massof(Species("electron")))
      tilde_m = mc2/p0c
      beta_0 = 1/sqrt(1 + tilde_m^2)
      params = (nothing, tilde_m, beta_0, a, T(0), w, w_inv, Kn0, mm, kn, ks, nothing)
      ker = BeamTracking.bkb_multipole!
      n_steps = 10
      ds_step = T(0.2)
      return ker, params, nothing, ds_step, n_steps, Val{false}(), L
    end

    function integrator_args(::Type{T}) where {T}
      L = T(2)
      mm = SA[3, 5]
      Kn2 = T(10)
      Ks2 = T(0)
      Kn4 = T(100)
      Ks4 = T(0)
      kn = SA[Kn2, Kn4]
      ks = SA[Ks2, Ks4]
      a = T(0.00115965218046)
      p0c = T(10e6)
      mc2 = T(massof(Species("electron")))
      tilde_m = mc2/p0c
      gamsqr_0 = 1 + 1/tilde_m^2
      beta_0 = 1/sqrt(1 + tilde_m^2)
      params = (nothing, beta_0, gamsqr_0, tilde_m, a, mm, kn, ks)
      ker = BeamTracking.dkd_multipole!
      n_steps = 1
      ds_step = T(2)
      return ker, params, nothing, ds_step, n_steps, Val{false}(), L
    end
    
    # Scalar parameters
    test_map("bmad_maps/thin_dipole.jl", make_kernel_call(BeamTracking.multipole_kick!, multipole_args(Float64)); tol=1e-14, no_scalar_allocs=true)
    test_map("bmad_maps/skew_quad_mk.jl", make_kernel_call(BeamTracking.mkm_quadrupole!, mk_args(Float64)); tol=5e-10, no_scalar_allocs=true)
    test_map("bmad_maps/sex_dec.jl", make_kernel_call(BeamTracking.dkd_multipole!, dk_args(Float64)); tol=5e-10, no_scalar_allocs=true)
    test_map("bmad_maps/sex_dec.jl", make_kernel_call(BeamTracking.order_two_integrator!, integrator_args(Float64)); tol=5e-10, no_scalar_allocs=true)
    test_map("bmad_maps/order_four.jl", make_kernel_call(BeamTracking.order_four_integrator!, integrator_args(Float64)); tol=5e-10, no_scalar_allocs=true)
    test_map("bmad_maps/order_six.jl", make_kernel_call(BeamTracking.order_six_integrator!, integrator_args(Float64)); tol=5e-9, no_scalar_allocs=true)
    test_map("bmad_maps/order_eight.jl", make_kernel_call(BeamTracking.order_eight_integrator!, integrator_args(Float64)); tol=5e-9, no_scalar_allocs=true)
    test_map("bmad_maps/straight_dipole_bk.jl", make_kernel_call(BeamTracking.order_six_integrator!, bk_straight_args(Float64)); tol=2e-6, no_scalar_allocs=true)

    # GTPSA parameters
    test_map("bmad_maps/thin_dipole.jl", make_kernel_call(BeamTracking.multipole_kick!, multipole_args(TPS64{D10})); tol=1e-14)
    test_map("bmad_maps/skew_quad_mk.jl", make_kernel_call(BeamTracking.mkm_quadrupole!, mk_args(TPS64{D10})); tol=5e-10)
    test_map("bmad_maps/sex_dec.jl", make_kernel_call(BeamTracking.dkd_multipole!, dk_args(TPS64{D10})); tol=5e-10)
    test_map("bmad_maps/sex_dec.jl", make_kernel_call(BeamTracking.order_two_integrator!, integrator_args(TPS64{D10})); tol=5e-10)
    test_map("bmad_maps/order_four.jl", make_kernel_call(BeamTracking.order_four_integrator!, integrator_args(TPS64{D10})); tol=5e-10)
    test_map("bmad_maps/order_six.jl", make_kernel_call(BeamTracking.order_six_integrator!, integrator_args(TPS64{D10})); tol=5e-9)
    test_map("bmad_maps/order_eight.jl", make_kernel_call(BeamTracking.order_eight_integrator!, integrator_args(TPS64{D10})); tol=5e-9)
    test_map("bmad_maps/straight_dipole_bk.jl", make_kernel_call(BeamTracking.order_six_integrator!, bk_straight_args(TPS64{D10})); tol=2e-6)
  end

  @testset "Float32 and Float16 integrator weights" begin
    # The substeps of one step of length 1 are the weights, which must sum to exactly 1 (else
    # every element is too short or long by the error). Rounded separately (`T.(c)`, before
    # `_weights_summing_to_one`), 11 of the 14 sums are off, by up to 1.5e-7 (Float32) and
    # 9.8e-4 (Float16)
    ws = Real[]
    record!(i, coords, s, w) = (push!(ws, w); nothing)
    for T in (Float32, Float16), (integrator, opt) in (
        (BeamTracking.order_four_integrator!, false), (BeamTracking.order_four_integrator!, true),
        (BeamTracking.order_six_integrator!, false), (BeamTracking.order_six_integrator!, true),
        (BeamTracking.order_eight_integrator!, false), (BeamTracking.order_eight_integrator!, true),
        (BeamTracking.order_ten_integrator!, false))
      empty!(ws)
      integrator(1, Bunch(zeros(T, 1, 6)).coords, record!, (), nothing, one(T), 1, Val(opt), one(T))
      @test all(w -> w isa T, ws)
      @test sum(big, ws) == 1
    end
  end

  @testset "Quadrupole and drift kernels" begin
    # exact_drift!, quadrupole_kick! (the exact drift minus the paraxial one) and the upright
    # quadrupole_matrix! against their formulas in BigFloat, off momentum and at βγ = 1/2, where
    # 1/γ_0^2 = tilde_m^2 β_0^2 = 0.8 (the kick uses it); and in Float64 against the same kernels
    # in BigFloat, within a few eps of the size of the terms (z: also s Pt^2/(2P^2), which cancels
    # in the kick). Controls: 1/(βγ)^2 for 1/γ_0^2 in the kick moves z by 0.15, k1 rel_p for
    # k1/rel_p in z of the matrix by 2e-7 (1e69 and 1e18 times the tolerances); the kick's x and y
    # from s px (1/Ps - 1/P), which cancels, are 101 eps off in Float64 (tolerance 8).
    setprecision(BigFloat, 256) do
      function kern(ker, v, args...)
        c = Coords([STATE_ALIVE], reshape(copy(v), 1, 6), nothing, nothing, ())
        ker(1, c, args...)
        return vec(c.v)
      end
      function drift_ref(v, b0, tm, L)
        x, px, y, py, z, pz = v; P = 1 + pz; Ps = sqrt(P^2 - px^2 - py^2)
        [x + L*px/Ps, px, y + L*py/Ps, py, z - P*L*(1/Ps - 1/(b0*sqrt(P^2 + tm^2))), pz]
      end
      function kick_ref(v, b0, tm, s)
        x, px, y, py, z, pz = v; P = 1 + pz; Ps = sqrt(P^2 - px^2 - py^2)
        [x + s*px*(1/Ps - 1/P), px, y + s*py*(1/Ps - 1/P), py,
         z - s*(P*(1/Ps - 1/(b0*sqrt(P^2 + tm^2))) - (px^2 + py^2)/(2P^2)), pz]
      end
      function matrix_ref(v, k1, s)  # u'' = -K u (K = ±k1/P), z' = -u'^2/2
        x, px, y, py, z, pz = v; P = 1 + pz
        function plane(u, up, K)
          w = sqrt(Complex(K)); b = up/w; c, sn, s2 = cos(w*s), sin(w*s), sin(2w*s)
          I = w^2*(u^2*(s/2 - s2/(4w)) + b^2*(s/2 + s2/(4w)) - u*b*sn^2/w)
          real(u*c + b*sn), real(w*(b*c - u*sn)), real(I)
        end
        xf, xpf, Ix = plane(x, px/P, k1/P); yf, ypf, Iy = plane(y, py/P, -k1/P)
        [xf, P*xpf, yf, P*ypf, z - (Ix + Iy)/2, pz]
      end
      tm = 2.0; b0 = 1/sqrt(1 + tm^2); g2 = 1 + 1/tm^2
      Tb, Bb, Gb = big(2), 1/sqrt(1 + big(2)^2), 1 + 1/big(2)^2
      for v in ([1e-3, 0.05, -2e-3, -0.03, 0.0, 0.2], [-2e-3, -0.04, 1e-3, 0.06, 0.0, -0.15],
                [0.0, 0.08, 0.0, -0.07, 0.0, 0.0])
        vb = big.(v); P = 1 + v[6]; pt2 = v[2]^2 + v[4]^2
        for (ker, args, argsb, ref, rtol, s) in (
            (BeamTracking.exact_drift!, (0, b0, g2, tm, 0.7), (0, Bb, Gb, Tb, big(0.7)),
             drift_ref(vb, Bb, Tb, big(0.7)), 1e-70, 0.7),
            (BeamTracking.quadrupole_kick!, (b0, g2, tm, 0.25), (Bb, Gb, Tb, big(0.25)),
             kick_ref(vb, Bb, Tb, big(0.25)), 1e-70, 0.25),
            (BeamTracking.quadrupole_matrix!, (1.3, nothing, 0.5), (big(1.3), nothing, big(0.5)),
             matrix_ref(vb, big(1.3), big(0.5)), 1e-25, 0.5),
            (BeamTracking.quadrupole_matrix!, (-2.1, nothing, 0.5), (big(-2.1), nothing, big(0.5)),
             matrix_ref(vb, big(-2.1), big(0.5)), 1e-25, 0.5))
          rb = kern(ker, vb, argsb...)
          @test maximum(abs, rb - ref) < rtol*maximum(abs, ref)
          f = kern(ker, v, args...)
          r = kern(ker, vb, map(a -> a isa Number ? big(a) : a, args)...)
          scale = max.(abs.(v), abs.(r), abs.(r - v))
          scale[5] = max(scale[5], s*pt2/(2P^2))
          @test all(abs.(f - r) .<= 8*eps()*scale)
        end
      end
    end
  end

  @testset "Multipole field and edge against exact sums" begin
    # normalized_field divides once per run of steps between two orders: by + i*bx is
    # sum_j (knl[j] + i*ksl[j])*z^(ms[j]-1)/(ms[j]-1)!, z = x + i*y, summed here in BigFloat
    # (orders 0 and `excluding` have no term); every term ~1e-3 at z, so a wrong factorial shows
    function field_exact(ms, knl, ksl, x, y, excluding)
      z = Complex{BigFloat}(x, y)
      term(j) = Complex{BigFloat}(knl[j], ksl[j])*z^(ms[j] - 1)/factorial(big(ms[j] - 1))
      js = filter(j -> ms[j] >= 1, eachindex(ms))
      w = sum((term(j) for j in js if ms[j] != excluding); init=zero(z))
      return imag(w), real(w), sum(j -> abs(term(j)), js)
    end
    for (ms, excluding) in (((3,), -1), ((4,), -1), ((2, 5, 9), -1), ((2, 5, 9), 5),
                            ((1, 2, 3, 4), 1), ((0, 3, 6), -1), ((22,), -1), ((1, 4, 22), -1)),
        T in (Float64, Float32)
      T == Float32 && maximum(ms) > 9 && continue # beyond the range of Float32
      x, y = T(3e-3), T(-2e-3)
      c = [(-1)^j*prod(1.0:ms[j]-1)/4e-3^(ms[j]-1)*1e-3 for j in eachindex(ms)]
      knl, ksl = SVector{length(ms)}(T.(c)), SVector{length(ms)}(T.(-0.7 .* reverse(c)))
      bx, by = BeamTracking.normalized_field(SVector(ms), knl, ksl, x, y, excluding)
      rx, ry, scale = field_exact(ms, knl, ksl, x, y, excluding)
      @test abs(bx - rx) < 32*eps(T)*scale && abs(by - ry) < 32*eps(T)*scale
    end
    # When every step of each run but its last (m = ms[j], or 1 at the end) divides by a power of two
    # (orders up to 3, consecutive orders, (3, 5): f = 12), the field is bitwise that of a
    # division at every step
    function field_steps(ms, knl, ksl, x, y)
      by, bx = knl[end], ksl[end]
      for m in ms[end]-1:-1:1
        by, bx = (by*x - bx*y)/m, (by*y + bx*x)/m
        j = findfirst(==(m), ms)
        isnothing(j) || (by += knl[j]; bx += ksl[j])
      end
      return bx, by
    end
    for ms in ((3,), (2, 3), (1, 2, 3), (2, 3, 4, 5), (3, 5)), T in (Float64, Float32), k in 1:20
      x, y = T(1e-3*k*sin(k)), T(-1e-3*k*cos(3k))
      s = factorial.(ms .- 1) ./ (1e-3*k) .^ (ms .- 1) # terms of similar size
      knl = SVector{length(ms)}(T.(s .* cos.(k .* ms)))
      ksl = SVector{length(ms)}(T.(s .* sin.(k .* ms)))
      @test BeamTracking.normalized_field(SVector(ms), knl, ksl, x, y, -1) ===
            field_steps(ms, knl, ksl, x, y)
    end
    # The multipole edge of order n (multipole_edge!, dividing by n! once) against the
    # transformation it implements: x -> x + Re[u*(x - i*a*y)], y -> y + Re[u*(y + i*a*x)],
    # u = (Kn + i*Ks)*z^(n+1)/(n!*4*(n+2)*rel_p), a = (n+3)/(n+1)
    for n in (3, 5), T in (Float64, Float32)
      x, px, y, py, dp = T(3e-3), T(1e-4), T(-2e-3), T(-2e-4), T(1e-3)
      kn, ks = T(2e-2*factorial(n)/4e-3^n), T(-1e-2*factorial(n)/4e-3^n)
      c = Coords([STATE_ALIVE], [x px y py T(0) dp], nothing, nothing, ())
      BeamTracking.multipole_edge!(1, c, 1 + dp, 1, false, nothing, nothing, SA[n + 1], SA[kn],
                                   SA[ks], n, nothing)
      z = Complex{BigFloat}(x, y)
      u = Complex{BigFloat}(kn, ks)*z^(n + 1)/(factorial(big(n))*4*(n + 2)*big(1 + dp))
      a = big(n + 3)/(n + 1)
      @test abs(c.v[1, 1] - x - real(u*(x - im*a*y))) < 4*eps(x)
      @test abs(c.v[1, 3] - y - real(u*(y + im*a*x))) < 4*eps(x)
    end
  end

  @testset "TPSs made by the drift and the kicks, and saved coordinates" begin
    D = Descriptor(7, 3)
    x = vars(Val(D))
    coefs(t) = [t[i] for i in 0:GTPSA.numcoefs(t)-1]
    tcoords(v=[1e-3*k + x[k] for k in 1:6]) = Coords([STATE_ALIVE], reshape(v, 1, 6), nothing, nothing, ())
    # Allocations in units of those of one TPS (two arrays before Julia 1.11)
    function made(ker, args...)
      c = tcoords()
      ker(1, c, args...)
      return (@allocations ker(1, c, args...)) / (@allocations zero(c.v[1]))
    end
    drift = (0, 0.9, 5.0, 0.5, 0.7)
    qkick = (0.9, 5.0, 0.5, 0.7)
    if Base.JLOptions().code_coverage == 0
      @test made(BeamTracking.exact_drift!, drift...) <= 6
      @test made(BeamTracking.quadrupole_kick!, qkick...) <= 5
      for (ms, excluding) in ((SA[1], -1), (SA[3], -1), (SA[1, 2, 3], 2), (SA[0, 2, 6], -1))
        kn, ks = 0.3 .* ms, 0.2 .* ms
        @test made(BeamTracking.multipole_kick!, ms, kn, ks, excluding) <= 3
      end
    end

    # The kernels write into TPSs they made: not into those of the coordinates before (which a user
    # or a callback may have stored) nor of the strengths, also of a lost particle
    ms = SA[1, 2, 3]
    kn, ks = SA[0.1 + x[7], 0.2 + x[7], 0.3 + x[7]], SA[0.3 - x[7], 0.2 - x[7], 0.1 - x[7]]
    for px in (2e-3, 2.0)
      v0 = [1e-3*k + x[k] for k in 1:6]
      v0[2] += px
      c = tcoords(copy(v0))
      stored, values = [v0; kn; ks], coefs.([v0; kn; ks])
      for (ker, args) in ((BeamTracking.exact_drift!, (0, 0.9, 5.0, 0.5, 0.7 + x[7])),
                          (BeamTracking.quadrupole_kick!, (0.9, 5.0, 0.5, 0.7 + x[7])),
                          (BeamTracking.multipole_kick!, (ms, kn, ks, -1)),
                          (BeamTracking.multipole_kick!, (ms, kn, ks, 3)),
                          (BeamTracking.exact_drift!, drift))
        ker(1, c, args...)
        append!(stored, c.v)
        append!(values, coefs.(c.v))
      end
      @test (c.state[1] == STATE_ALIVE) == (px < 1)
      @test isequal(coefs.(stored), values)
      # (and no two coordinates in the same TPS)
      @test allunique(objectid(t.m) for t in c.v)
    end

    # The coordinates a callback stores, and the initial ones, through a line
    line = Beamline([Quadrupole(L=0.5, Kn1=0.3), Drift(L=1.0), Sextupole(L=0.2, Kn2=2.0, Ks1=0.1),
                     SBend(L=1.0, g=0.01, e1=0.01, fringe_in=HardEdge()),
                     Quadrupole(L=0.5, Kn1=-0.3, Kn2=1.0, tilt=0.1, x_offset=1e-3, n_steps=2),
                     Solenoid(L=0.5, Ksol=0.1), Kicker(L=0.0, Kn0L=1e-4, Ks0L=1e-4), 
                     RFCavity(L=0.5, voltage=1e6, rf_frequency=5e8), Drift(L=1.0, n_steps=3)];
                    species_ref=Species("electron"), E_ref=1e9)
    for spin in (false, true)
      v0 = reshape([1e-3 + x[k] for k in 1:6], 1, 6)
      q0 = spin ? eltype(v0)[1 0 0 0] : nothing
      stored, values = eltype(v0)[], Vector{Float64}[]
      function store!(i, coords, p)
        for a in (coords.v, coords.q)
          isnothing(a) && continue
          append!(stored, a)
          append!(values, coefs.(a))
        end
      end
      append!(stored, v0)
      append!(values, coefs.(v0))
      b = Bunch(copy(v0), q0; species=line.species_ref, p_over_q_ref=line.p_over_q_ref, callbacks=(store!,))
      track!(b, line)
      @test length(stored) > 6*length(line.line)
      @test isequal(coefs.(stored), values)
    end
  end
end
