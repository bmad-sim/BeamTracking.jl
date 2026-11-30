# CSR during tracking, stage 3: physics and equivalence checks of
# track!(bunch, bl; csr) and prepare. Ported from CSR.jl's
# effect_test.jl (floor conventions, linearity) and extended: sliced
# elements, species, number types, a time-dependent reference. The
# steady state is checked on csr_kick! (kick_test.jl), whose kicks
# track! reproduces (track_test.jl). Helpers (tr_*) from
# track_test.jl.

# max |kick difference| per recorded kick of two runs, relative to
# the largest kick of the first
function tr_kick_diff(ra, rb)
  K = maximum(p -> maximum(abs, p.kick), ra)
  return [maximum(abs, p.kick .- q.kick) / K for (p, q) in zip(ra, rb)]
end

# Per element: the kick at its entrance (csr_kick!, γ of the bunch
# there unless gamma_of is given), then track! of the element
function tr_manual(mk, pq, bunch; params, species = TR_E,
                   gamma_of = (b, bl) -> tr_gamma(b), kw...)
  bl = tr_beamline(mk(), pq)
  st = CSR.csr_setup(params, bunch, bl; kw...)
  v = bunch.coords.v
  n = size(v, 1)
  bunch.s = 0.0
  bunch.step = 0
  for (ix, ele) in enumerate(bl.line)
    if ix >= st.first_bend
      csr_kick!(view(v, :, 6), view(v, :, 5), st.q, trues(n), st.geom,
                ix, bl.line[ix].L, 0.0, gamma_of(bunch, bl), species,
                params)
    end
    track!(bunch, ele; notify = false, kw...)
  end
  return bunch
end

@testset "CSR tracking cases" begin
  @testset "Floor conventions match BeamTracking" begin
    # With no fields a particle moves on a straight floor line; its
    # floor position at each element exit, from the reference survey
    # and its coordinates, must stay on that line
    pq = tr_pq(1e3)
    line = [Drift(L = 0.3),
            SBend(L = 0.5, g_ref = 0.4),
            Drift(L = 0.2),
            Patch(L = 0.6, dx = 1e-3, dz = 0.55, dy_rot = 0.05),
            SBend(L = 0.4, g_ref = 0.3, tilt_ref = pi),
            Patch(L = 0.3, dx = -2e-3, dz = 0.3, dy_rot = -0.08),
            Drift(L = 0.5)]
    bl = tr_beamline(line, pq)
    b = Bunch(zeros(1, 6); species = TR_E, p_over_q_ref = pq)
    f0 = (; r = SVector(0.0, 0.0, 0.0), theta = 0.0, s = 0.0)
    f = f0
    fw = f0   # negative control: curvature of the other sign
    dev = 0.0
    for (i, ele) in enumerate(bl.line)
      track!(b, ele; notify = false)
      pp = ele.PatchParams
      g = isnothing(pp) ? CSR.csr_ref_curvature(ele.BendParams, i) :
          0.0
      f = CSR.csr_ref_exit(f, float(ele.L), g, pp)
      fw = CSR.csr_ref_exit(fw, float(ele.L), -g, pp)
      x, px, pz = b.coords.v[1, 1], b.coords.v[1, 2], b.coords.v[1, 6]
      cf = CSR.centroid_floor(f, x, px, pz)
      @test abs(cf.r[1]) < 1e-14
      @test abs(cf.theta) < 1e-14
      cw = CSR.centroid_floor(fw, x, px, pz)
      dev = max(dev, abs(cw.r[1]), abs(cw.theta))
    end
    @test dev > 0.1
    @test f.theta ≈ -0.4 * 0.5 + 0.05 + 0.3 * 0.4 - 0.08
    @test_throws ErrorException CSR.csr_ref_curvature(
      SBend(L = 0.4, g_ref = 0.3, tilt_ref = pi / 2).BendParams, 1)
  end

  @testset "Linear in charge" begin
    # Twice the weights, twice every kick (the kick per bin as
    # recorded)
    pq = tr_pq(100)
    mk() = [Drift(L = 0.1), SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0,
                                  n_slices = 2)]
    recs = map((1, 2)) do scale
      rec = []
      b = tr_line_bunch(1e-3, scale * 1e-9, 201, pq)
      track!(b, tr_beamline(mk(), pq); notify = false,
             csr = CSRSettings(; n_bin = 40, record = rec))
      rec
    end
    @test length(recs[1]) == 2
    for (p1, p2) in zip(recs...)
      @test p2.kick ≈ 2 .* p1.kick rtol = 1e-12
      @test !(p2.kick ≈ p1.kick)
    end
  end

  @testset "Sliced element vs pieces" begin
    # The geometry is one spline per element (as Bmad's), with nodes
    # at the element ends only: a bend in n slices is not its n
    # pieces. The difference falls with the bend angle (decision 65).
    pq = tr_pq(100)
    function diffs(g; bmad_compat = false)
      A = [Drift(L = 0.1),
           SBend(L = 0.3, g_ref = g, Kn0 = g, n_slices = 3),
           Drift(L = 0.2, n_slices = 2)]
      B = [Drift(L = 0.1),
           [SBend(L = 0.1, g_ref = g, Kn0 = g) for _ in 1:3]...,
           Drift(L = 0.1), Drift(L = 0.1)]
      ra = []
      rb = []
      for (l, r) in ((A, ra), (B, rb))
        b = tr_line_bunch(1e-3, 1e-9, 201, pq)
        track!(b, tr_beamline(l, pq); notify = false,
               csr = CSRSettings(; n_bin = 40, record = r,
                                 bmad_compat))
      end
      @test [(p.ix, p.k) for p in ra] ==
            [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2)]
      @test [(p.ix, p.k) for p in rb] ==
            [(2, 1), (3, 1), (4, 1), (5, 1), (6, 1)]
      # every slice entrance at the same place: same bins at the bend
      # entrance (nothing has been kicked before it)
      @test ra[1].bins.z_center == rb[1].bins.z_center
      d = tr_kick_diff(ra, rb)
      # (in the bend, in the drift after it)
      return maximum(d[2:3]), maximum(d[4:5])
    end
    # 2026-11-30: bend 1.9e-3, 2.1e-4, 2.3e-5; drift 2.1e-2, 1.5e-3,
    # 5.6e-4 for g = 1, 0.3, 0.1
    d1, d03, d01 = diffs(1.0), diffs(0.3), diffs(0.1)
    @test d1[1] / d03[1] > 6 && d03[1] / d01[1] > 6
    @test d1[2] / d03[2] > 2 && d03[2] / d01[2] > 2
    @test max(d01...) < 1e-3
    # Negative control: Bmad's first-bin integral (V5) depends on
    # where the kick element begins and does not converge (0.23 in
    # the bend, 0.64 in the drift at g = 0.1)
    c03, c01 = diffs(0.3; bmad_compat = true),
               diffs(0.1; bmad_compat = true)
    @test !(c03[1] / c01[1] > 6) && max(c01...) > 0.1
  end

  @testset "Species" begin
    # A positron line with positrons: the electron results (the kick
    # depends on q² and the mass)
    E = TR_E
    P = Species("positron")
    mk() = [Drift(L = 0.1), SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0,
                                  n_slices = 2), Drift(L = 0.2)]
    params = CSRSettings(; n_bin = 40)
    pq = tr_pq(100)
    pqp = Beamlines.E_to_R(P, 100 * massof(P))
    be = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    track!(be, tr_beamline(mk(), pq); notify = false, csr = params)
    bp = tr_line_bunch(1e-3, 1e-9, 201, pqp; x = 1e-4, species = P)
    track!(bp, Beamline(mk(); p_over_q_ref = pqp, species_ref = P);
           notify = false, csr = params)
    @test bp.coords.v == be.coords.v

    # Muons in the electron line (same sign, other mass): the kicks
    # of csr_kick! with the muon's mass and γ
    M = Species("muon")
    pq = tr_pq(2000)
    mk2() = [Drift(L = 0.1), SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0),
             Drift(L = 0.2)]
    gmu(b, bl) = Beamlines.R_to_E(M, b.p_over_q_ref) / massof(M)
    bm = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4, species = M)
    track!(bm, tr_beamline(mk2(), pq); notify = false, csr = params)
    @test 5 < gmu(bm, nothing) < 20
    hm = tr_manual(mk2, pq,
                   tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4,
                                 species = M);
                   params, species = M, gamma_of = gmu)
    @test hm.coords.v == bm.coords.v
    @test hm.t_ref == bm.t_ref
    # Negative control: the electron's mass and γ
    he = tr_manual(mk2, pq,
                   tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4,
                                 species = M);
                   params, species = E,
                   gamma_of = (b, bl) -> Beamlines.R_to_E(E,
                     b.p_over_q_ref) / massof(E))
    @test he.coords.v != bm.coords.v
  end

  @testset "Float32 and TPS bunches" begin
    pq = tr_pq(100)
    mk() = [Drift(L = 0.1), SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0,
                                  n_slices = 3), Drift(L = 0.2)]
    params = CSRSettings(; n_bin = 40)
    b64 = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    b0 = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    b32 = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    b32 = Bunch(Float32.(b32.coords.v), nothing,
                Float32.(b32.coords.weight); species = TR_E,
                p_over_q_ref = pq)
    track!(b64, tr_beamline(mk(), pq); notify = false, csr = params)
    track!(b0, tr_beamline(mk(), pq); notify = false)
    track!(b32, tr_beamline(mk(), pq); notify = false, csr = params)
    @test eltype(b32.coords.v) == Float32
    # Float32 rounding (2026-11-30: 3e-8) against the CSR effect on pz
    # (2.9e-4)
    effect = maximum(abs, b64.coords.v[:, 6] .- b0.coords.v[:, 6])
    @test effect > 1e-4
    @test maximum(abs, b32.coords.v .- b64.coords.v) < 1e-3 * effect
    # (negative control: Float32 without CSR is outside the bound)
    c = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    c32 = Bunch(Float32.(c.coords.v), nothing, Float32.(c.coords.weight);
                species = TR_E, p_over_q_ref = pq)
    track!(c32, tr_beamline(mk(), pq); notify = false)
    @test maximum(abs, c32.coords.v .- b64.coords.v) > 1e-3 * effect

    # TPS coordinates: the kicks are those of csr_kick! on the values
    # (decision 24: no derivatives through the kick), every
    # coefficient equal
    d = Descriptor(6, 2)
    dx = @vars(d)
    tps_bunch() = begin
      b = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
      v = [b.coords.v[i, j] + dx[j] for i in 1:201, j in 1:6]
      Bunch(v, nothing, b.coords.weight; species = TR_E,
            p_over_q_ref = pq)
    end
    mk1() = [Drift(L = 0.1), SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0),
             Drift(L = 0.2)]
    bt = tps_bunch()
    track!(bt, tr_beamline(mk1(), pq); notify = false, csr = params)
    ht = tr_manual(mk1, pq, tps_bunch(); params)
    @test all(isequal.(bt.coords.v, ht.coords.v))
    # scalar parts: the Float64 run
    bf = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    track!(bf, tr_beamline(mk1(), pq); notify = false, csr = params)
    @test maximum(abs, scalar.(bt.coords.v) .- bf.coords.v) < 1e-15
    # (negative control: without CSR)
    nt = tps_bunch()
    track!(nt, tr_beamline(mk1(), pq); notify = false)
    @test !all(isequal.(nt.coords.v, bt.coords.v))
  end

  @testset "Time-dependent reference energy" begin
    # γ is that of the bunch's reference at the kick, the one pz is
    # relative to (without the per-particle ramp, the reference of the
    # previous element; decision 63). Both ramp modes; prepared ==
    # track!, the setup rebuilt at each call (decision 66).
    pq = tr_pq(100)
    pqt = pq * (1 + 1e6 * Time())
    mk() = [Drift(L = 0.1), SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0),
            Quadrupole(L = 0.2, Kn1 = 1.0),
            SBend(L = 0.2, g_ref = -0.5, Kn0 = -0.5), Drift(L = 0.2)]
    g0 = Beamlines.R_to_E(TR_E, pq) / massof(TR_E)
    for upd in (false, true)
      kw = (; ramp_update_each_particle = upd)
      params = CSRSettings(; n_bin = 40, centroid_start = zeros(6))
      b = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
      track!(b, tr_beamline(mk(), pqt); notify = false, csr = params,
             kw...)
      @test b.p_over_q_ref isa Number
      @test b.p_over_q_ref != pq
      h = tr_manual(mk, pqt, tr_line_bunch(1e-3, 1e-9, 201, pq;
                                           x = 1e-4); params, kw...)
      @test h.coords.v == b.coords.v
      @test h.t_ref == b.t_ref
      # Negative control: γ of the reference at the start
      w = tr_manual(mk, pqt, tr_line_bunch(1e-3, 1e-9, 201, pq;
                                           x = 1e-4); params,
                    gamma_of = (b, bl) -> g0, kw...)
      @test w.coords.v != b.coords.v

      # Prepared == track! over three calls (the reference moves on,
      # and with it the centroid orbit)
      p = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
      chains = CSR.prepare(p, tr_beamline(mk(), pqt); notify = false,
                           csr = params, kw...)
      @test chains[1].kc isa CSR.CSRSetupAtCall
      @test count(c -> c.kc isa CSR.CSRSetupAtCall, chains) == 1
      # (negative control: the setup of prepare at every call)
      q = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
      frozen = CSR.prepare(q, tr_beamline(mk(), pqt); notify = false,
                           csr = params, kw...)[2:end]
      for n in 1:3
        n > 1 && track!(b, tr_beamline(mk(), pqt); notify = false,
                        csr = params, kw...)
        track!(p, chains)
        track!(q, frozen)
        @test p.coords.v == b.coords.v
        @test p.t_ref == b.t_ref
        @test p.p_over_q_ref == b.p_over_q_ref
        @test (q.coords.v == b.coords.v) == (n == 1)
      end
    end
    # Static reference: no rebuild
    pq = tr_pq(100)
    p = tr_line_bunch(1e-3, 1e-9, 201, pq)
    chains = CSR.prepare(p, tr_beamline(mk(), pq); notify = false,
                         csr = CSRSettings(; n_bin = 40))
    @test !any(c -> c.kc isa CSR.CSRSetupAtCall, chains)
  end
end
