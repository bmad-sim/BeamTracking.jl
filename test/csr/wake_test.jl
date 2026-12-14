using .CSR: csr_kick_point, csr_kick1, s_source_calc, ddz_calc_csr,
    I_csr_calc, zbrent

@testset "Source point and kick integral" begin
  @testset "zbrent" begin
    x, ok = zbrent(x -> x^3 - 2, 0.0, 2.0, 1e-12, 1e-14)
    @test ok
    @test x ≈ cbrt(2) rtol = 1e-12
    @test !zbrent(x -> x^2 + 1, 0.0, 1.0, 1e-12, 1e-14)[2]
  end

  # Circle made of many short bends, centroid on the reference orbit;
  # kick point mid-way through the last element. For the source an
  # angle φ behind: L = 2ρ sin(φ/2), Ls = ρφ, θ_sl = θ_lk =
  # φ/2.
  rho = 10.0; L_ele = 0.1; n_ele = 80; gamma = 1e4
  geom = CSRGeometry(circle_lattice(rho, L_ele, n_ele)...)
  s_kick = L_ele / 2
  kp = csr_kick_point(geom, n_ele, s_kick, gamma)

  @testset "Source point on a circle" begin
    for dz in (1e-6, 5e-3)
      k = csr_kick1(Float64; ix_ele_source = n_ele, dz_particles = dz)
      k, _ = s_source_calc(k, geom, kp)
      @test 1 <= k.ix_ele_source <= n_ele
      # Retardation condition at the root (tolerance set by zbrent's
      # abs_tol = 1e-8 on s)
      @test abs(k.L / (2gamma^2) + k.dL - dz) < 1e-10 + 1e-6 * dz
      # Path-length excess vs the circle (spline approximation of each
      # 0.01 rad arc)
      phi = 2asin(k.L / (2rho))
      @test k.dL ≈ rho * phi - k.L rtol = 2e-3
      @test k.theta_sl ≈ phi / 2 rtol = 2e-3
      @test k.theta_lk ≈ phi / 2 rtol = 2e-3
      # Kick integral vs the circle closed form, and vs the γ → ∞
      # steady-state kernel
      I_csr = CSR.I_csr_value(k, kp)
      th = phi / 2
      I_circle = -2 * (k.dL / dz + gamma^2 * th^2 / (1 + gamma^2 *
          th^2)) / k.L
      @test I_csr ≈ I_circle rtol = 5e-3
      if gamma * phi > 100
        @test I_csr ≈ -2 / cbrt(3) * rho^(-2/3) *
            dz^(-1/3) rtol = 1e-2
      end
    end
  end

  # Default mode: path excess exact (path_excess). bmad_compat:
  # small-angle form, too large by Ls⁵/(1920ρ⁴), i.e. a relative
  # error Ls²/(80ρ²) of the excess Ls³/(24ρ²).
  @testset "Path excess on a circle: exact (default), small-angle (compat)" begin
    geom_c = CSRGeometry(circle_lattice(rho, L_ele, n_ele)...;
                         bmad_compat = true)
    kp_c = csr_kick_point(geom_c, n_ele, s_kick, gamma)
    dz = 5e-3
    for (g, p, bc) in ((geom, kp, false), (geom_c, kp_c, true))
      k = csr_kick1(Float64; ix_ele_source = n_ele, dz_particles = dz)
      k, _ = s_source_calc(k, g, p)
      phi = 2asin(k.L / (2rho))
      rel = (k.dL - (rho * phi - k.L)) / (rho * phi - k.L)
      if bc
        @test rel ≈ (rho * phi)^2 / (80rho^2) rtol = 0.1
      else
        @test abs(rel) < 1e-7
      end
    end
  end

  @testset "First-bin integral" begin
    # ∫₀ᶻ of the γ → ∞ steady-state kernel
    ss_int(dz) = -3^(2/3) * rho^(-2/3) * dz^(2/3)
    function first_bin(g, dz)
      kpg = csr_kick_point(g, n_ele, s_kick, gamma)
      k = csr_kick1(Float64; ix_ele_source = n_ele, dz_particles = dz)
      k, _ = s_source_calc(k, g, kpg)
      k = I_csr_calc(k, g, kpg)
      return k
    end
    # Source inside the kick element: Bmad's closed form
    k = first_bin(geom, 2e-8)
    @test k.ix_ele_source == n_ele
    # the 1/γ² log term is still ~2% at this z
    @test k.I_int_csr ≈ ss_int(2e-8) rtol = 3e-2
    # Source upstream of the kick element: closed form + quadrature
    dz = 6e-5
    k = first_bin(geom, dz)
    @test k.ix_ele_source < n_ele
    @test k.I_int_csr ≈ ss_int(dz) rtol = 3e-3
    # Bmad's approximation (bmad_compat) tends to 2/3 of the integral
    # in steady state
    geom_c = CSRGeometry(circle_lattice(rho, L_ele, n_ele)...;
                         bmad_compat = true)
    @test first_bin(geom_c,
                    1e-3).I_int_csr / ss_int(1e-3) ≈ 2 /
                        3 rtol = 1e-2
  end

  @testset "First bin outside the kick element: adaptive quadrature" begin
    # Rest of bin 1 (I_csr_integral, from the lag of the kick element's
    # entrance) on a short line (drift, bend, straight, reverse bend,
    # drift), γ = 100, kick 0.1 m into the reverse bend, bin 0.3 mm,
    # against quadgk (rtol 1e-12), relative to ∫|I_csr|. Measured
    # 1.1e-13. Control: 16 Simpson intervals in t (the previous rule):
    # 2.6e-2.
    g5 = CSRGeometry([0.1, 0.3, 0.2, 0.2, 0.2],
                     [0.0, 1.0, 0.0, -0.5, 0.0], zeros(6, 6))
    kp5 = csr_kick_point(g5, 4, 0.1, 100.0)
    k5 = csr_kick1(g5, kp5)
    ke = convert(typeof(k5), merge(k5, (; ix_ele_source = 4,
                                        dz_particles = 0.0)))
    ke, zz = CSR.ddz_calc_csr(ke, 0.0, g5, kp5)
    k0 = convert(typeof(ke), merge(ke, (; dz_particles = zz)))
    z1 = 3e-4
    function f5(t)
      k = convert(typeof(k0), merge(k0, (; dz_particles = t^3)))
      k, _ = s_source_calc(k, g5, kp5)
      return CSR.I_csr_value(k, kp5) * 3t^2
    end
    t0, t1 = cbrt(zz), cbrt(z1)
    ref = first(quadgk(f5, t0, t1; rtol = 1e-12, maxevals = 10^7))
    absint = first(quadgk(t -> abs(f5(t)), t0, t1; rtol = 1e-8))
    v = CSR.I_csr_integral(zz, z1, g5, kp5; k0)
    @test abs(v - ref) / absint < 1e-10
    h = (t1 - t0) / 16
    s16 = h / 3 * sum((j == 0 || j == 16 ? 1 : isodd(j) ? 4 : 2) *
                      f5(t0 + j * h) for j in 0:16)
    @test abs(s16 - ref) / absint > 1e-3
  end

  @testset "First bin at round-off level: evaluation cap" begin
    # Entrance of the first bend (drift, bend, drift, reverse bend,
    # drift, γ = 300), centroid 0.1 mm off axis at -10 µrad: bin 1 is
    # round-off (4e-14 of the bins at real kicks), so its relative
    # tolerance cannot be met. The work (measured by the allocations
    # of quadgk) stays within 5x that of real kicks (measured 2.0x),
    # and the integral equals the one with 1e5 evaluations to 1e-12 of
    # the real bins (measured 6e-14). Control: with 1e5 evaluations
    # (the previous cap) it allocates 97x as much.
    c6 = zeros(6, 6)
    c6[:, 1] = 1e-4 .- 1e-5 .* [0.0, 1.0, 1.5, 3.5, 4.0, 5.0]
    c6[:, 2] .= -1e-5
    g6 = CSRGeometry([1.0, 0.5, 2.0, 0.5, 1.0],
                     [0.0, 0.1, 0.0, -0.1, 0.0], c6)
    function bin1(ix, s)
      kp = csr_kick_point(g6, ix, s, 300.0)
      f() = CSR.csr_wake_table(g6, kp, 8.3e-5, 1; n_block = 1)[2][1]
      v = f()
      return v, @allocated(f())
    end
    real_kicks = [bin1(ix, s) for (ix, s) in ((3, 0.2), (4, 0.2),
                                              (5, 0.1))]
    top = maximum(abs ∘ first, real_kicks)
    v, bytes = bin1(2, 0.0)
    @test abs(v) < 1e-12 * top
    @test bytes < 5 * maximum(last, real_kicks)

    kp6 = csr_kick_point(g6, 2, 0.0, 300.0)
    k6 = csr_kick1(g6, kp6)
    z6 = 8.3e-5
    ke = convert(typeof(k6), merge(k6, (; ix_ele_source = 1,
                                        dz_particles = 0.0)))
    ke, zz = CSR.ddz_calc_csr(ke, 0.0, g6, kp6)
    k0 = convert(typeof(ke), merge(ke, (; dz_particles = zz)))
    function f6(t)
      k = convert(typeof(k0), merge(k0, (; dz_particles = t^3)))
      k, _ = s_source_calc(k, g6, kp6)
      return CSR.I_csr_value(k, kp6) * 3t^2
    end
    t0, t1 = cbrt(zz), cbrt(z6)
    absint = first(quadgk(t -> abs(f6(t)), t0, t1; maxevals = 1000))
    full() = first(quadgk(f6, t0, t1; atol = 1e-8absint, rtol = 0,
                          maxevals = 10^5))
    ref = full()
    I = CSR.I_csr_integral(zz, z6, g6, kp6; k0)
    @test abs(I - ref) < 1e-12 * top
    @test @allocated(full()) > 20 * bytes
  end

  @testset "Wake bins with a narrow forward-cone peak" begin
    # One bin of these tables holds a peak narrower than 1% of it:
    # bend: source on the infinite drift upstream of the lattice,
    #   θ_sl falls to 0 without reaching it;
    # chicane: source in the previous bend, peak on both sides of
    #   θ_sl = 0;
    # short line: as the chicane, γθ_sl from -4 through 0 to 9 within
    #   a third of the element.
    # Bins 2:nb against quadgk on 400 pieces per bin (no breakpoints),
    # relative to the largest. Measured: 9.6e-8, 1.0e-5, 4.8e-6.
    # Control (the previous rule): the same bin with breakpoints only
    # at the element entrances and the zeros of θ_sl: 4.7e-2, 1.1e-2, 1.1e-3.
    cases = (
      ([2.0; fill(0.15 / 16, 16)], [0.0; fill(1 / 1.5, 16)], 10,
       1e-9, 2e4, 2.5e-6, 20, 13, 1e-6, 1e-2),
      ([1.0, 0.5, 2.0, 0.5, 1.0, 0.5, 2.0, 0.5, 1.0],
       [0.0, 0.1, 0.0, -0.1, 0.0, -0.1, 0.0, 0.1, 0.0], 9, 0.5,
       3000.0, 1e-5, 65, 61, 2e-5, 5e-3),
      ([0.1, 0.3, 0.2, 0.2, 0.2], [0.0, 1.0, 0.0, -0.5, 0.0], 5, 0.1,
       100.0, 3e-4, 10, 2, 1e-5, 5e-4))
    for (L, g, ix, s, gam, dz, nb, ib, tol, ctl) in cases
      gc = CSRGeometry(L, g, zeros(length(L) + 1, 6))
      kc = csr_kick_point(gc, ix, s, gam)
      tabs = [CSR.csr_wake_table(gc, kc, dz, nb; n_block,
                                 all_bin_quadrature = true)[2]
              for n_block in (1, 3, nb)]
      @test tabs[1] == tabs[2] == tabs[3]
      k0 = csr_kick1(gc, kc)
      function fc(t)
        k = convert(typeof(k0), merge(k0, (; dz_particles = t^3)))
        k, _ = s_source_calc(k, gc, kc)
        return CSR.I_csr_value(k, kc) * 3t^2
      end
      function ref(i)
        t = range(cbrt((i - 1) * dz), cbrt(i * dz); length = 401)
        return sum(first(quadgk(fc, t[j], t[j+1]; rtol = 1e-8,
                                atol = 1e-16)) for j in 1:400)
      end
      r = ref.(2:nb)
      top = maximum(abs, r)
      @test maximum(abs, tabs[1][2:end] - r) / top < tol

      old = Float64[]
      for e in 1:ix
        at(x) = CSR.csr_lag_theta(k0, e, x, gc, kc)
        push!(old, at(0.0)[1])
        Le = gc.ele[e].L_chord
        at(0.0)[2] * at(Le)[2] < 0 || continue
        x, _ = zbrent(x -> at(x)[2], 0.0, Le, 1e-12, 1e-12)
        push!(old, at(x)[1])
      end
      z0, z1 = (ib - 1) * dz, ib * dz
      rule = ib <= 4 ? CSR.GL8 : CSR.GL4
      _, v = CSR.I_csr_gl(k0, z0, z1, sort(old), gc, kc, rule)
      @test abs(v - r[ib-1]) / top > ctl
    end
  end

  @testset "First-bin integral vanishes on a straight line" begin
    # Closed form with exact retardation; with 2γ² in the log it was
    # 1/(4γ⁴) (diagnostics/first_bin_straight.jl)
    g = CSRGeometry(fill(0.5, 4), zeros(4), zeros(5, 6))
    # source in the kick element, upstream of it
    γ = 1e3
    for dz in (1e-7, 1e-4)
      kpg = csr_kick_point(g, 3, 0.25, γ)
      k, _ = s_source_calc(csr_kick1(Float64; ix_ele_source = 3,
                                    dz_particles = dz), g, kpg)
      @test (k.ix_ele_source == 3) == (dz < 1e-6)
      # (measured ≤ 2e-9 of the bound)
      @test abs(I_csr_calc(k, g, kpg).I_int_csr) < 1e-6 / (4γ^4)
    end
  end

  @testset "Source upstream of the lattice" begin
    # Short bend: large lags put the source on the infinite upstream
    # drift (ix_ele_source = 0)
    g2 = CSRGeometry([0.2], [0.1], zeros(2, 6))
    kp2 = csr_kick_point(g2, 1, 0.1, 50.0)
    k = csr_kick1(Float64; ix_ele_source = 1, dz_particles = 1e-3)
    k, s = s_source_calc(k, g2, kp2)
    @test k.ix_ele_source == 0
    @test s < 0
    # Exact retardation Ls - βL = dz on the straight upstream line
    beta = sqrt(1 - 1 / 50.0^2)
    @test (k.L + k.dL) - beta * k.L ≈ 1e-3 rtol = 1e-8
  end
  @testset "Source fields match the returned root" begin
    # At dz = zz the root is the kick element's entrance with ddz(0)
    # == 0 exactly; zbrent returns s = 0 without evaluating there. k
    # must still describe the source at s = 0, not zbrent's last
    # evaluation. round-off level centroid angle, as from tracking
    c = zeros(3, 6); c[2, 2] = -1.7e-18
    geom = CSRGeometry([0.1, 0.1], [0.1, 0.1], c)
    kp = CSR.csr_kick_point(geom, 2, 0.1, 1e4)
    L = kp.s_chord_kick
    _, zz = CSR.ddz_calc_csr(CSR.csr_kick1(Float64;
        ix_ele_source = 2, dz_particles = 0.0), 0.0, geom, kp)
    k = CSR.csr_kick1(Float64; ix_ele_source = 2, dz_particles = zz)
    k, s = CSR.s_source_calc(k, geom, kp)
    @test k.ix_ele_source == 2 && s == 0
    @test k.L ≈ L rtol = 1e-6
    # Kick insensitive to the round-off centroid angle
    z, q, alive = gaussian_line_bunch(1e-3, 1e-9, 201)
    p = CSRSettings(n_bin = 40)
    ds = 0.1 / 2
    r0 = csr_kick!(zeros(201), z, q, alive, CSRGeometry([0.1, 0.1],
        [0.1, 0.1], zeros(3, 6)), 2, ds, 0.1, 1e4,
                   Species("electron"), p)
    r1 = csr_kick!(zeros(201), z, q, alive, geom, 2, ds, 0.1, 1e4,
                   Species("electron"), p)
    @test r1.kick_per_meter ≈ r0.kick_per_meter rtol = 1e-8
  end
  @testset "One source per lag: ddz continuous at element boundaries and lattice ends" begin
    L3 = [0.2, 0.3, 0.2]; g3 = [0.0, 1.5, 0.0]
    c3 = zeros(4, 6)
    c3[:, 1] = [0.0, 4e-4, 1.1e-3, 2e-3]; c3[:, 2] = [2e-3, 1.5e-3,
        3e-3, 3e-3]; c3[:, 6] = [0.0, 1e-3, -2e-3, 0.0]
    ddz(geom, kp, j,
        s) = last(CSR.ddz_calc_csr(CSR.csr_kick1(Float64;
            ix_ele_source = j, dz_particles = 0.0), s, geom, kp))
    for y in (0.0, 0.01), s_kick in (0.03, 0.29)
      geom = CSRGeometry(L3, g3, c3)
      kp = csr_kick_point(geom, 2, s_kick, 200.0; y_source = y)
      e = geom.ele
      # Boundaries before (source behind) and after (source ahead) the
      # kick element; the jumps are round-off
      @test abs(ddz(geom, kp, 1, e[1].L_chord) - ddz(geom, kp, 2,
          0.0)) < 1e-16
      @test abs(ddz(geom, kp, 2, e[2].L_chord) - ddz(geom, kp, 3,
          0.0)) < 1e-16
      # Lattice ends: the source on the infinite drifts sits at the
      # end for the lag of the end point
      dz0 = ddz(geom, kp, 1, 0.0)
      @test abs(last(CSR.upstream_drift_source(
          CSR.csr_kick1(Float64; ix_ele_source = 0,
                              dz_particles = dz0), geom,
          kp))) < 1e-9
      dz1 = ddz(geom, kp, 3, e[3].L_chord)
      @test abs(last(CSR.downstream_drift_source(
          CSR.csr_kick1(Float64; ix_ele_source = 4,
                              dz_particles = dz1), geom,
          kp))) < 1e-9
      # Same source whatever element the search starts from, at lags
      # around the boundary lags. Compared by floor position: at a
      # boundary the source is the end of one element or the start of
      # the next.
      zz = (ddz(geom, kp, 2, 0.0), ddz(geom, kp, 3, 0.0), dz0, dz1)
      lags = [z0 + d for z0 in zz, d in (-1e-9, -1e-12, 0.0, 1e-12,
          1e-9) if y != 0 || z0 + d >= 0]
      same = map(lags) do u
        r = [first(CSR.s_source_calc(CSR.csr_kick1(Float64;
            ix_ele_source = j, dz_particles = u), geom,
            kp)).floor_s.r for j in 0:4]
        all(x -> maximum(abs, x - r[1]) < 1e-7, r)
      end
      @test all(same)
    end
    # Bmad's formulas (compat) jump at the kick element's entrance
    geom = CSRGeometry(L3, g3, c3; bmad_compat = true)
    kp = csr_kick_point(geom, 2, 0.17, 200.0; y_source = 0.01)
    @test abs(ddz(geom, kp, 1, geom.ele[1].L_chord) - ddz(geom, kp, 2,
        0.0)) > 1e-10
  end
end
