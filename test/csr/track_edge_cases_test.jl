# CSR during tracking: ignored parameter groups, patches out of the
# plane, lost particles, too
# few live particles, shielding, KernelAbstractions launches,
# time-dependent element parameters and inference. Helpers (tr_*)
# from track_test.jl.

@testset "CSR tracking edge cases" begin
  pq = tr_pq(100)

  @testset "Ignored BendParams" begin
    # A bend whose BendParams are ignored is straight in tracking and
    # in the CSR survey: same curvatures and first bend as with a
    # drift there. Control: the same bend not ignored.
    function mk_ign(ignore)
      b1 = SBend(L = 0.3, g_ref = 1.0)
      ignore && push!(b1.ignore_params, BendParams)
      return [Drift(L = 0.1), b1, SBend(L = 0.2, g_ref = -0.5,
              Kn0 = -0.5), Drift(L = 0.2)]
    end
    mk_drift() = [Drift(L = 0.1), Drift(L = 0.3), SBend(L = 0.2,
                  g_ref = -0.5, Kn0 = -0.5), Drift(L = 0.2)]
    setup(line) = CSR.csr_setup(CSRSettings(; n_bin = 40),
      tr_line_bunch(1e-3, 1e-9, 201, pq), tr_beamline(line, pq))
    curv(st) = [e.g for e in st.geom.ele]
    si, sd, sb = setup(mk_ign(true)), setup(mk_drift()), setup(mk_ign(false))
    @test si.first_bend == sd.first_bend == 3
    @test curv(si) == curv(sd)
    @test sb.first_bend == 2
    @test curv(sb) != curv(sd)
    # (getproperty itself does not apply ignore_params)
    @test !isnothing(mk_ign(true)[2].BendParams)
    @test isnothing(CSR.csr_group(tr_beamline(mk_ign(true), pq).line[2],
                                  BendParams, Beamlines.DEFAULT_CONTEXT))
  end

  @testset "Patches out of the horizontal plane" begin
    # The survey is planar: a pitch or roll of the frame errors, as a
    # bend out of the plane does. Control: a horizontal rotation.
    mk_p(; kw...) = [Drift(L = 0.1), Patch(; kw...),
                     SBend(L = 0.3, g_ref = 1.0), Drift(L = 0.2)]
    trk(line) = track!(tr_line_bunch(1e-3, 1e-9, 201, pq),
                       tr_beamline(line, pq); notify = false,
                       csr = CSRSettings(; n_bin = 40))
    @test_throws "element 2 (patch) rotates out of the horizontal plane" trk(
      mk_p(; dz_rot = pi / 2))
    @test_throws "rotates out of the horizontal plane" trk(
      mk_p(; dx_rot = 1e-3))
    trk(mk_p(; dy_rot = 0.05, dx = 1e-3))
    @test true
  end

  @testset "Lost particles" begin
    # The centroid of the live particles, also when a lost one has
    # non-finite coordinates (NaN * 0 is NaN)
    b = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    v = b.coords.v
    v[:, 2] .= 1e-5 .* sin.(1:201)
    lost = [5, 80]
    v[5, :] .= NaN
    v[80, :] .= Inf
    b.coords.state[lost] .= BeamTracking.STATE_LOST
    w = CSR.macro_weights(b)
    alive = trues(201)
    alive[lost] .= false
    c = CSR.bunch_centroid(v, w, alive)
    ref = [sum(w[alive] .* v[alive, j]) / sum(w[alive]) for j in 1:6]
    @test all(isfinite, c)
    @test c ≈ ref rtol = 1e-14 atol = 1e-20
    # (negative control: the mean with the lost particles weighted 0)
    @test any(isnan, vec(sum(v .* (w .* alive); dims = 1)))
    @test_throws "zero total weight" CSR.bunch_centroid(v, 0 .* w,
                                                        alive)
    @test_throws "no live particles" CSR.bunch_centroid(v, w,
                                                        falses(201))

    mk_ap() = [SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0),
            Drift(L = 0.2, x1_limit = -1e-3, x2_limit = 1e-3,
                  y1_limit = -1e-3, y2_limit = 1e-3),
            SBend(L = 0.2, g_ref = -0.5, Kn0 = -0.5), Drift(L = 0.2)]
    track!(b, tr_beamline(mk_ap(), pq); notify = false,
           csr = CSRSettings(; n_bin = 40))
    @test all(isfinite, b.coords.v[alive, :])

    # Particles lost at an aperture inside the line (the entrance of
    # element 2, after its kick) leave the binned charge from element
    # 3 on
    b = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    out = 1:20
    b.coords.v[out, 1] .= 5e-3
    w = CSR.macro_weights(b)
    Q = sum(w) * E_CHARGE
    Q_live = sum(w[21:end]) * E_CHARGE
    rec = []
    track!(b, tr_beamline(mk_ap(), pq); notify = false,
           csr = CSRSettings(; n_bin = 40, record = rec))
    @test all(b.coords.state[out] .!= BeamTracking.STATE_ALIVE)
    @test all(b.coords.state[21:end] .== BeamTracking.STATE_ALIVE)
    @test [p.ix for p in rec] == [1, 2, 3, 4]
    qs = [sum(p.bins.charge) for p in rec]
    @test qs[1] ≈ Q rtol = 1e-12
    @test qs[2] ≈ Q rtol = 1e-12
    @test qs[3] ≈ Q_live rtol = 1e-12
    @test qs[4] ≈ Q_live rtol = 1e-12
    @test abs(Q_live - Q) / Q > 1e-7   # (tail particles: 6.8e-7)
  end

  @testset "Too few live particles" begin
    # The error names the element and slice. Control: n_bin live
    mk_few() = [Drift(L = 0.1), SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0,
                n_slices = 2)]
    b = tr_line_bunch(1e-3, 1e-9, 201, pq)
    b.coords.state[40:end] .= BeamTracking.STATE_LOST
    @test_throws "39 live particle(s) at the kick of element 2, " *
                 "slice 1" track!(b, tr_beamline(mk_few(), pq);
      notify = false, csr = CSRSettings(; n_bin = 40))
    b = tr_line_bunch(1e-3, 1e-9, 201, pq)
    b.coords.state[41:end] .= BeamTracking.STATE_LOST
    track!(b, tr_beamline(mk_few(), pq); notify = false,
           csr = CSRSettings(; n_bin = 40))
    @test any(!iszero, b.coords.v[1:40, 6])
  end

  @testset "Not in track!(bunch, ele)" begin
    b = tr_line_bunch(1e-3, 1e-9, 201, pq)
    ele = SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0)
    @test_throws "CSR needs the whole Beamline" track!(b, ele;
      notify = false, csr = CSRSettings(; n_bin = 40))
  end

  mk() = [Drift(L = 0.1), SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0),
          Quadrupole(L = 0.2, Kn1 = 1.0),
          SBend(L = 0.2, g_ref = -0.5, Kn0 = -0.5), Drift(L = 0.2)]

  @testset "Shielding through track! and prepare" begin
    # track! == the kicks of csr_kick! element by element == prepare;
    # images change the result
    params = CSRSettings(; n_bin = 40, n_shield_images = 2,
                         beam_chamber_height = 0.01)
    b = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    track!(b, tr_beamline(mk(), pq); notify = false, csr = params)
    h = tr_manual(mk, pq, tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4);
                  params)
    @test h.coords.v == b.coords.v
    p = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    track!(p, CSR.prepare(p, tr_beamline(mk(), pq); notify = false,
                          csr = params))
    @test p.coords.v == b.coords.v
    f = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    track!(f, tr_beamline(mk(), pq); notify = false,
           csr = CSRSettings(; n_bin = 40))
    @test maximum(abs, f.coords.v[:, 6] .- b.coords.v[:, 6]) > 1e-9
  end

  @testset "KernelAbstractions launches (use_KA)" begin
    # With use_KA the CSR kick reads the coordinates after the launches
    # before it (KernelAbstractions CPU launches return when done):
    # equal, bitwise, to its recorded kicks applied element by element
    # between plain use_KA tracking. (Not bitwise equal to the SIMD
    # loop: BeamTracking's bend gives other last bits per path once pz
    # varies, 1e-16 without CSR; the centroid, a one-particle bunch,
    # differs by 7e-16.) Kicks equal to those of the SIMD loop;
    # control: no CSR.
    function by_hand(rec; kw...)
      b = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
      for (ix, ele) in enumerate(tr_beamline(mk(), pq).line)
        for p in filter(p -> p.ix == ix, rec)
          zc = CSR.bin_centers(p.bins)
          for i in 1:201
            b.coords.v[i, 6] += CSR.csr_dpz(b.coords.v[i, 5], zc, p.kick,
                                            p.bins.dz)[1]
          end
        end
        track!(b, ele; notify = false, kw...)
      end
      return b
    end
    ra, rk = [], []
    a = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    k = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    track!(a, tr_beamline(mk(), pq); notify = false,
           csr = CSRSettings(; n_bin = 40, record = ra))
    track!(k, tr_beamline(mk(), pq); notify = false,
           csr = CSRSettings(; n_bin = 40, record = rk), use_KA = true)
    @test length(rk) == 4
    @test k.coords.v == by_hand(rk; use_KA = true).coords.v
    @test a.coords.v == by_hand(ra).coords.v
    K = maximum(p -> maximum(abs, p.kick), ra)
    @test all(maximum(abs, p.kick .- q.kick) <= 1e-12 * K
              for (p, q) in zip(ra, rk))
    p = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    track!(p, CSR.prepare(p, tr_beamline(mk(), pq); notify = false,
                          csr = CSRSettings(; n_bin = 40));
           use_KA = true)
    @test p.coords.v == k.coords.v
    n = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    track!(n, tr_beamline(mk(), pq); notify = false, use_KA = true)
    @test maximum(abs, n.coords.v .- k.coords.v) > 1e-9
  end

  @testset "Time-dependent element parameters" begin
    # A ramped bend strength moves the centroid orbit between calls:
    # prepare rebuilds the setup at each call, so prepared == track!.
    # Control: the setup of prepare at every call. Static line: no
    # rebuild.
    mkt() = [Drift(L = 0.1),
             SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0 + 1e7 * Time()),
             Drift(L = 0.2), SBend(L = 0.2, g_ref = -0.5, Kn0 = -0.5),
             Drift(L = 0.2)]
    @test CSR.csr_time_dependent(tr_beamline(mkt(), pq))
    @test !CSR.csr_time_dependent(tr_beamline(mk(), pq))
    params = CSRSettings(; n_bin = 40, centroid_start = zeros(6))
    b = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    p = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    q = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    chains = CSR.prepare(p, tr_beamline(mkt(), pq); notify = false,
                         csr = params)
    @test chains[1].kc isa CSR.CSRSetupAtCall && chains[1].kc.full
    frozen = CSR.prepare(q, tr_beamline(mkt(), pq); notify = false,
                         csr = params)[2:end]
    for n in 1:3
      track!(b, tr_beamline(mkt(), pq); notify = false, csr = params)
      track!(p, chains)
      track!(q, frozen)
      @test p.coords.v == b.coords.v
      @test (q.coords.v == b.coords.v) == (n == 1)
    end
    @test b.t_ref > 1e-9   # (the strength changed by > 1%)
    chains = CSR.prepare(p, tr_beamline(mk(), pq); notify = false,
                         csr = params)
    @test chains[1].kc isa CSR.CSRSetupAtCall && !chains[1].kc.full
  end

  @testset "No dynamic dispatch in universal! with a CSR kick" begin
    bl = tr_beamline(mk(), pq)
    b = tr_line_bunch(1e-3, 1e-9, 201, pq)
    params = CSRSettings(; n_bin = 40)
    track!(b, bl; notify = false, csr = params)
    st = CSR.csr_setup(params, b, bl)
    ele = bl.line[5]   # a drift after the bends
    up = Beamlines.deval(ele.UniversalParams, bl.context)
    blp = Beamlines.deval(ele.BeamlineParams, bl.context)
    ref = CSR.TrackReference(TR_E, pq, 1)
    c = (; st, ix = 5, k = 1, n_slices = 1)
    @test_opt target_modules = (CSR,) CSR.universal!(b,
      ele.tracking_method, ele, CSR._SliceUniversalParams(up, 1),
      nothing, nothing, nothing, nothing, nothing, nothing, blp,
      nothing, nothing, nothing, nothing, nothing, ref, Val(false),
      Val(false), Val(false), 1, b, c)
  end
end
