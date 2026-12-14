# Free-space CSR of wigglers against the literature, with wigglers
# from the papers (test/lattices/wigglers.jl), and against two
# independent computations of the same physics: the energy the orbit
# radiates to infinity (far field) and the exact Liénard–Wiechert
# field of the filament. Each tolerance is about 1.3–1.5x the
# deviation measured when the test was written (given in the
# comments, Apple M4, Julia 1.13); each test has a negative control
# that fails it by a wide margin.
include("../lattices/wigglers.jl")

@testset "Wiggler wake G(ζ) vs Wu et al. (2003)" begin
  # Wu, Raubenheimer, Stupakov, PRST-AB 6, 040701 (2003), Eq. (11):
  # the steady-state wake of a K ≫ 1 wiggler, averaged over the
  # wiggler phase, G(ζ) = I_csr/kw with ζ = γ² kw u/(K² + 2). NLC
  # damping-ring wiggler (Wu2003_NLC, PRST-AB 6, 104404, Table I), 10
  # of its 171 periods: the table reaches ζ = 7 (u = 59 µm), whose
  # sources lie within ~5 periods upstream of the kick (period 8).
  # K is the model orbit's own (K_eff = 0.9968 K at 32 pieces per
  # period). Measured: max |ΔG| 0.0070, rms 0.0022 (G from -2.4 to
  # -0.06; wu_G itself is accurate to ~1e-3).
  w = Wu2003_NLC(; n_period = 10)
  gam = w.E / massof(w.species)
  kw = 2pi / w.lambda_w
  Keff = wiggler_K_eff(w.line, w.lambda_w, 32, gam)
  dz, nb = 5e-8, 1200
  u = (1:nb) .* dz
  zs = range(0.1, 7.0; length = 70)
  Gwu = [wu_G(z) for z in zs]
  function G_err(I, K)
    zeta = @. gam^2 * kw * u / (K^2 + 2)
    return [I[argmin(abs.(zeta .- z))] / kw - g for (z, g) in zip(zs, Gwu)]
  end
  I = wiggler_avg_I_csr(w.line, w.species, w.E, w.lambda_w, 32, 8, 2048,
                        dz, nb)
  err = G_err(I, Keff)
  @test maximum(abs, err) < 0.01
  @test sqrt(sum(abs2, err) / length(err)) < 0.003
  # controls: the sinusoid's K instead of the orbit's (ζ 0.64% off:
  # max 0.024); 32 phase points (max 0.28)
  @test maximum(abs, G_err(I, w.K)) > 0.02
  I32 = wiggler_avg_I_csr(w.line, w.species, w.E, w.lambda_w, 32, 8, 32,
                          dz, nb)
  @test maximum(abs, G_err(I32, Keff)) > 0.1

  # Long range, Eqs. (19)-(21), (25): ζ G(ζ) oscillates about -1/2
  # with period π/2; its mean gives the low-frequency impedance
  # Re Z/L = π kw k/k0 (Eq. 26; Z0 k θ0²/16 in SI). 40 periods
  # (ζ up to 54, sources ~32 periods upstream), mean over 19 periods
  # of ζ from 20. Measured: -0.49943.
  w40 = Wu2003_NLC(; n_period = 40)
  dz, nb = 5e-7, 900
  u = (1:nb) .* dz
  I = wiggler_avg_I_csr(w40.line, w40.species, w40.E, w40.lambda_w, 32,
                        38, 2048, dz, nb)
  function mean_zG(K)
    zeta = @. gam^2 * kw * u / (K^2 + 2)
    sel = (zeta .>= 20) .& (zeta .< 20 + 19pi / 2)
    return sum(zeta[sel] .* I[sel]) / (kw * count(sel))
  end
  @test abs(mean_zG(Keff) + 0.5) < 8e-4
  # control: the sinusoid's K (-0.5026)
  @test abs(mean_zG(w40.K) + 0.5) > 2e-3
end

@testset "Far-field wide-angle lobe vs Stupakov & Zhou (2010)" begin
  # Stupakov & Zhou, SLAC-PUB-14332, Eq. (32) in free space (γ = ∞,
  # v_z = c) against the exact far field (farfield_ReZ): equal in the
  # lobe at ψ ≈ √(2kw/k), away from the axis; the radiation within
  # ~θ0 of the axis, which v_z = c drops, is excluded by the band.
  # θ0: the orbit's own (K_eff/γ). Measured (lobe/S&Z - 1):
  # cooler (Blednykh2022_Fig2, 20 of 158 periods), θ > 0.2 rad:
  #   k = 500: -0.14%, 1000: -0.33%;
  # KEKB (Stupakov2010_KEKB, the paper's 10 periods), θ > 0.05 rad:
  #   k = 100: +0.65%, 300: -0.21%.
  for (w, ks, cut, rtols) in (
      (Blednykh2022_Fig2(; n_period = 20), (500.0, 1000.0), 0.2,
       (0.002, 0.005)),
      (Stupakov2010_KEKB(), (100.0, 300.0), 0.05, (0.01, 0.003)))
    gam = w.E / massof(w.species)
    th = wiggler_K_eff(w.line, w.lambda_w, 32, gam) / gam
    tot, parts = farfield_ReZ(w.line, gam, ks; bands = ((cut, pi),))
    sz = [sz_ReZ(sz_F_free(k, 2pi / w.lambda_w, w.n_period), th)
          for k in ks]
    for j in eachindex(ks)
      @test abs(parts[1, j] / sz[j] - 1) < rtols[j]
      # control: all angles (+14% to +32%)
      @test tot[j] / sz[j] - 1 > 0.1
    end
  end
end

# Drift lengths after the wiggler: 1 km in elements that grow with
# the distance (the exchange after the wiggler spreads over ~2γ²/k).
# `scale` multiplies the element lengths.
function exit_drifts(scale)
  spec = ((1.0, 0.012), (9.0, 0.05), (40.0, 0.25), (150.0, 1.0),
          (800.0, 5.0))
  return [Drift(L = e * scale) for (l, e) in spec
          for _ in 1:round(Int, l / (e * scale))]
end

@testset "Wiggler CSR work vs far-field radiated energy" begin
  # The 1D free-space work on the beam over the wiggler and 1 km of
  # drift after it (frozen bunch) equals the energy radiated to
  # infinity (Re Z = (π/q²) dW/dω). Cooler wiggler (Blednykh2022_Fig2,
  # 20 of 158 periods). Window [-0.04, 0.01] m, dz = 20 µm. Measured
  # (code/far field - 1): k = 1000: +0.56%, 2000: +1.33% (both within
  # ~1% of their limits in window, bins and drift elements; k = 500
  # needs a 0.1 m window and stays +4% above: not tested).
  w = Blednykh2022_Fig2(; n_period = 20, after = exit_drifts(1.0))
  gam = w.E / massof(w.species)
  ks = (1000.0, 2000.0)
  ff, _ = farfield_ReZ(w.line, gam, ks)
  nw = 20 * 32
  r = frozen_ReZ(w.line, w.E, w.species, ks; zmin = -0.04, zmax = 0.01,
                 dz = 2e-5, checks = (nw, length(w.line.line)))
  @test abs(r[2, 1] / ff[1] - 1) < 0.007
  @test abs(r[2, 2] / ff[2] - 1) < 0.016
  # control: the work in the wiggler alone (6.3% and 11% of the total)
  @test all(r[1, :] ./ ff .< 0.2)
end

@testset "1D free-space kernel vs exact Liénard–Wiechert field" begin
  # The 1D CSR kernel (small angles, γ ≫ 1) against the exact field
  # of the same filament (image kernel at height y = 10 µm, weight
  # +1) minus that of a straight line of the same element lengths:
  # the total work over a wiggler and 1 km of drift (cooler wiggler,
  # 10 periods; coarse drift elements and a 25 mm window: both
  # kernels see the same discretization, so it need not converge).
  # Measured (LW/1D - 1) at k = 500 / 1000 / 2000: +0.35%, +0.013%,
  # -0.004%.
  w = Blednykh2022_Fig2(; n_period = 10, after = exit_drifts(4.0))
  ks = (500.0, 1000.0, 2000.0)
  rtol = (0.005, 2e-4, 6e-4)
  kw = (; zmin = -0.02, zmax = 0.005, dz = 2e-5,
        checks = (10 * 32, length(w.line.line)))
  r1 = frozen_ReZ(w.line, w.E, w.species, ks; kw...)
  rl = frozen_ReZ(w.line, w.E, w.species, ks; y_lw = 1e-5, kw...)
  @test all(abs.(rl[2, :] ./ r1[2, :] .- 1) .< rtol)
  # control: at the wiggler exit the two kernels differ (+32%, +4.5%,
  # +1.06%): they agree in the radiated total, not locally
  @test all(abs.(rl[1, :] ./ r1[1, :] .- 1) .> 10 .* rtol)
end

@testset "Wake bins at forward-cone peaks" begin
  # Cooler wiggler (20 periods + exit drifts), dz = 20 µm: across one
  # bin the source sweeps up to ~60 elements and several forward-cone
  # peaks (γθ_sl from -9 to +8). Bins 2:30 against quadgk in t =
  # u^(1/3) (rtol 1e-10), relative to the largest of them. Measured:
  # kick 160 (in the wiggler) 2.1e-7, kick 660 (in the drift after
  # it) 1.8e-6. The tables do not depend on the block count (the peak
  # search samples whole elements). Control: 8 Simpson intervals per
  # bin without breakpoints (the previous rule): 3.6e-2, 2.2e-2.
  w = Blednykh2022_Fig2(; n_period = 20, after = exit_drifts(1.0))
  bun = Bunch(zeros(1, 6), nothing, ones(1); species = w.species,
              p_over_q_ref = w.line.line[1].p_over_q_ref)
  gw = CSR.csr_setup(CSRSettings(; n_bin = 40), bun, w.line).geom
  gam = w.E / massof(w.species)
  dz, nb = 2e-5, 30
  for (ix, tol) in ((160, 3e-7), (660, 2.5e-6))
    kp = CSR.csr_kick_point(gw, ix, 0.0, gam)
    tabs = [CSR.csr_wake_table(gw, kp, dz, nb; n_block,
                               all_bin_quadrature = true)[2]
            for n_block in (1, 7, nb)]
    @test tabs[2] == tabs[1]
    @test tabs[3] == tabs[1]
    k0 = CSR.csr_kick1(gw, kp)
    function fw(t)
      k = convert(typeof(k0), merge(k0, (; dz_particles = t^3)))
      k, _ = CSR.s_source_calc(k, gw, kp)
      return CSR.I_csr_value(k, kp) * 3t^2
    end
    tb = [(cbrt((i - 1) * dz), cbrt(i * dz)) for i in 2:nb]
    ref = [first(quadgk(fw, t0, t1; rtol = 1e-10, maxevals = 10^6))
           for (t0, t1) in tb]
    sc = maximum(abs, ref)
    @test maximum(abs, tabs[1][2:end] - ref) / sc < tol
    function simpson8(t0, t1)
      h = (t1 - t0) / 8
      return h / 3 * sum((j == 0 || j == 8 ? 1 : isodd(j) ? 4 : 2) *
                         fw(t0 + j * h) for j in 0:8)
    end
    @test maximum(abs, [simpson8(t0, t1) for (t0, t1) in tb] - ref) /
          sc > 1e3 * tol
  end
end

@testset "Plate resonance vs Blednykh et al. (2022), S&Z (2010)" begin
  # Cooler wiggler between parallel plates of gap b = 15 mm
  # (Blednykh2022_Fig2: the chamber's full vertical aperture; its
  # n1 = 0 modes are the plate modes). First resonance (n2 = 1):
  # Blednykh et al., BNL-223400-2022-TECH, report 11.1 GHz (158
  # periods); Stupakov & Zhou Eq. (32) for plates gives 11.126 GHz
  # there and 11.267 GHz for 10 periods (the peak moves with the
  # number of periods). The code (10 periods, 64 image layers, dz =
  # 2 mm, window 0.72 m for the wake trailing ~1.3 L): 11.2749 GHz,
  # +0.067% (128 and 256 layers: 11.265 GHz, -0.02%). Peak height:
  # code 19.02 Ohm, S&Z 17.85 Ohm (+6.5%; converged in layers and
  # bins, cause not identified).
  w = Blednykh2022_Fig2(; n_period = 10)
  b = w.chamber.b
  gam = w.E / massof(w.species)
  th = wiggler_K_eff(w.line, w.lambda_w, 32, gam) / gam
  kw = 2pi / w.lambda_w
  ghz(k) = k * C_LIGHT / (2pi * 1e9)
  # S&Z at 158 periods vs the reported figure (3 digits)
  k158 = collect(225.0:0.05:240.0)
  f158 = ghz(parabola_peak(k158, [sz_F_plates(k, kw, 158, b)
                                  for k in k158]))
  @test abs(f158 - 11.1) < 0.05
  ks = collect(220.0:0.5:250.0)
  sz = [sz_ReZ(sz_F_plates(k, kw, 10, b), th) for k in ks]
  k_sz = parabola_peak(ks, sz)
  res(n) = frozen_ReZ(w.line, w.E, w.species, ks; zmin = -0.7,
                      zmax = 0.02, dz = 2e-3, checks = (320,),
                      n_shield_images = n, beam_chamber_height = b)[1, :]
  r = res(64)
  @test abs(parabola_peak(ks, r) / k_sz - 1) < 1e-3
  @test abs(maximum(r) / maximum(sz) - 1) < 0.08
  # control: 16 image layers (peak +4.2%, height -27%)
  r16 = res(16)
  @test abs(parabola_peak(ks, r16) / k_sz - 1) > 0.02
end
