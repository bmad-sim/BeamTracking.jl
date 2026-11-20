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
      k = I_csr_calc(k, 2, dz, geom, kp, 0.0)
      th = phi / 2
      I_circle = -2 * (k.dL / dz + gamma^2 * th^2 / (1 + gamma^2 *
          th^2)) / k.L
      @test k.I_csr ≈ I_circle rtol = 5e-3
      if gamma * phi > 100
        @test k.I_csr ≈ -2 / cbrt(3) * rho^(-2/3) *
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
      k = I_csr_calc(k, 1, dz, g, kpg, 0.0)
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

  @testset "First-bin integral vanishes on a straight line (D42)" begin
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
      @test abs(I_csr_calc(k, 1, dz, g, kpg,
                           # measured ≤ 2e-9 of it
                           0.0).I_int_csr) < 1e-6 / (4γ^4)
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
  @testset "Source fields match the returned root (V7)" begin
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
    ds = 0.1 / max(1, round(Int, 0.1 / 0.05, RoundNearestTiesAway))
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
