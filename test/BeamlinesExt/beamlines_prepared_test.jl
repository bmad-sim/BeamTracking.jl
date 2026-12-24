using Random

@testset "Prepared tracking" begin
  e = Species("electron")
  R = Beamlines.pc_to_R(e, 18e9)
  v0 = [1e-3 1e-4 -1e-3 2e-4 1e-3 1e-4; -2e-3 0 1e-3 -1e-4 0 -2e-4; 1e-4 0 1e-4 0 0 0]
  q0 = repeat([1.0 0 0 0], 3)
  # RF (the reference time grows from turn to turn), slices, a time dependent strength, a
  # misalignment, an aperture, a thin multipole and a marker (with fringe fields)
  ring(p_over_q_ref) = Beamline([
    LatElement(L=1.0, Kn1=0.3, tracking_method=MatrixKick(order=4), x_offset=1e-4, fringe_in=HardEdge(), fringe_out=HardEdge(),
               x1_limit=-0.1, x2_limit=0.1, y1_limit=-0.1, y2_limit=0.1),
    LatElement(L=2.0, n_slices=2, n_steps=2, Kn1=-0.25, tracking_method=DriftKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.5, voltage=1e6, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition,
               tracking_method=SolenoidKick(order=4)),
    LatElement(L=0.5, Kn1=0.3*(1 + 1e5*Time()), tracking_method=DriftKick(order=2), n_steps=2, fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.0, Kn2L=0.5),
    LatElement(L=0.0),
  ]; p_over_q_ref=p_over_q_ref, species_ref=e)

  # Prepared once, tracks bitwise like track!(bunch, bl) at every turn
  function test_prepared(bl, mk; turns=20, kw...)
    b1 = mk(); b2 = mk()
    chains = btbl.prepare(b2, bl; notify=false, kw...)
    for t in 1:turns
      track!(b1, bl; notify=false, kw...)
      track!(b2, chains)
    end
    @test b1.coords.v == b2.coords.v
    @test isequal(b1.coords.q, b2.coords.q)
    @test b1.coords.state == b2.coords.state
    @test b1.t_ref == b2.t_ref
    @test b1.p_over_q_ref == b2.p_over_q_ref
    return chains
  end
  bl = ring(R)
  chains = test_prepared(bl, () -> Bunch(copy(v0); p_over_q_ref=R, species=e))
  @test length(chains) == 7
  test_prepared(bl, () -> Bunch(Float32.(v0); p_over_q_ref=R, species=e))
  test_prepared(bl, () -> Bunch(copy(v0), copy(q0); p_over_q_ref=R, species=e))
  test_prepared(bl, () -> Bunch(copy(v0); p_over_q_ref=R, species=e); rf_on=false)
  # Another species than the reference (z is re-referenced to the reference species' time)
  test_prepared(bl, () -> Bunch(copy(v0); p_over_q_ref=R, species=Species("muon")))
  # A Bunch off the reference: shifted to it by the first turn only
  test_prepared(bl, () -> Bunch(copy(v0); p_over_q_ref=R*(1 + 1e-3), species=e))
  test_prepared(bl, () -> Bunch(Float32.(v0); p_over_q_ref=R*(1 + 1e-3), species=e))
  # SaganCavity (without a reference energy change, so that it can be tracked repeatedly)
  bl6 = lat2.beamlines[4]
  R6 = bl6.p_over_q_ref
  test_prepared(bl6, () -> Bunch(copy(v0), copy(q0); species=species, p_over_q_ref=R6))
  test_prepared(bl6, () -> Bunch(Float32.(v0), Float32.(q0); species=species, p_over_q_ref=R6))
  # A time dependent reference energy: its value at each element is evaluated at the call, and
  # everything computed from it (every strength without the per-particle ramp)
  ramp = ring(R*(1 + 1e3*Time()))
  test_prepared(ramp, () -> Bunch(copy(v0)))
  test_prepared(ramp, () -> Bunch(Float32.(v0)))
  test_prepared(ramp, () -> Bunch(copy(v0)); ramp_update_each_particle=true)
  test_prepared(ramp, () -> Bunch(Float32.(v0)); ramp_update_each_particle=true)
  # Unnormalized strengths (fixed fields) under a ramp: divided by the reference momentum at the
  # call, they are PreParameters when preparing (without the per-particle ramp). Unnormalized only,
  # and mixed with normalized ones, for every integrator
  fixed = Beamline([
    LatElement(L=0.5, Bn1=1.0, Bs2=2.0, tracking_method=MatrixKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.5, Kn1=-0.3, Bs2=2.0, tracking_method=MatrixKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    # (upright, negative, skew and tilted unnormalized quadrupoles, straight dipoles of both
    # signs and skew: whether a magnet is upright is decided from its stored values then)
    LatElement(L=0.5, Bn1=-1.0, tracking_method=MatrixKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.5, Bs1=0.5, Bn1=0.2, tracking_method=MatrixKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.5, Bn1=0.7, tilt1=0.2, tracking_method=MatrixKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.5, Bn0=-0.01, tracking_method=BendKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.5, Bn0=0.01, Bs0=0.005, tracking_method=BendKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.2, Kn2=1.2, Bn3=5.0, tracking_method=DriftKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=1.0, angle=0.05, Bn1=0.5, tracking_method=BendKick(order=4), fringe_in=HardEdge(cylindrical_dipole=false), fringe_out=HardEdge(cylindrical_dipole=false)),
    LatElement(L=1.0, g_ref=0.05, Bn0=0.05*R, tracking_method=BendKick(order=4), fringe_in=HardEdge(cylindrical_dipole=false), fringe_out=HardEdge(cylindrical_dipole=false)),
    LatElement(L=0.4, Ksol=0.3, Bn1=1.0, tracking_method=SolenoidKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.4, Bn1=1.0, tracking_method=SolenoidKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.5, voltage=1e6, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition, Bn1=0.5,
               tracking_method=SolenoidKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
    LatElement(L=0.0, Bn2L=1.0),
  ]; p_over_q_ref=R*(1 + 1e3*Time()), species_ref=e)
  for each in (false, true)
    test_prepared(fixed, () -> Bunch(copy(v0), copy(q0)); ramp_update_each_particle=each)
    test_prepared(fixed, () -> Bunch(Float32.(v0)); ramp_update_each_particle=each)
  end
  ibs = Beamline([LatElement(L=1.0, Kn1=0.3, tracking_method=MatrixKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge()),
                  LatElement(L=2.0, tracking_method=DriftKick(),
                             ibs_model=IBSModel.GaussianDampingOnly),
                  LatElement(L=1.0, Kn1=-0.3, tracking_method=MatrixKick(order=4), fringe_in=HardEdge(), fringe_out=HardEdge())];
                 p_over_q_ref=R, species_ref=e)
  vi = randn(MersenneTwister(1), 20, 6) .* [1e-4 1e-5 1e-5 1e-6 1e-3 1e-4]
  test_prepared(ibs, () -> Bunch(copy(vi); p_over_q_ref=R, species=e))
  # IBS and a time dependent reference energy (the statistics use the reference at the call)
  ibs_ramp = Beamline([LatElement(L=2.0, tracking_method=DriftKick(), ibs_model=IBSModel.GaussianDampingOnly)];
                      p_over_q_ref=R*(1 + 1e3*Time()), species_ref=e)
  test_prepared(ibs_ramp, () -> Bunch(copy(vi)))

  # Several turns in one call, and with use_cpu_multithreading the particles in chunks, each tracked
  # through all turns by one task: bitwise like one call per turn. n_chunks makes the chunks also
  # with one thread (CI). Chunks are multiples of 16 Float64 (32 Float32) rows: 45, 301 and 1001
  # particles in three chunks, the last of 13, 77 and 329 (Float32: 301 and 1001, the last of 45
  # and 297); the last of 45 and 301 (Float32: both) has SIMD lanes, native ones and single
  # particles. before_turn is called per chunk and turn, with the Bunch at the beginning of the turn
  vc = randn(MersenneTwister(2), 1001, 6) .* [1e-4 1e-5 1e-4 1e-5 1e-3 1e-4]
  qc = repeat([1.0 0 0 0], 1001)
  function test_chunks(bl, mk, ranges; turns=3, kw...)
    local b1, b2, chains # (not those of the testset)
    N = last(last(ranges))
    b0 = mk(N); b1 = mk(N); b2 = mk(N)
    chains = btbl.prepare(b0, bl; notify=false, kw...)
    # (b1 and b2 get their reference from the Beamline as b0, when not given)
    foreach(b -> btbl.prepare(b, bl; notify=false, kw...), (b1, b2))
    calls1 = []
    for t in 1:turns
      push!(calls1, (t, 1:N, b0.t_ref, b0.p_over_q_ref))
      track!(b0, chains)
    end
    calls2 = []
    track!(b1, chains; n_turns=turns,
           before_turn=(b, t, r) -> push!(calls2, (t, r, b.t_ref, b.p_over_q_ref)))
    calls3 = []
    lk = ReentrantLock()
    track!(b2, chains; n_turns=turns, use_cpu_multithreading=true, n_chunks=3,
           before_turn=(b, t, r) -> lock(() -> push!(calls3, (t, r, b.t_ref, b.p_over_q_ref)), lk))
    @test isequal(calls1, calls2)
    @test sort(calls3; by=c -> (c[1], first(c[2]))) ==
          [(t, r, calls1[t][3], calls1[t][4]) for t in 1:turns for r in ranges]
    for b in (b1, b2)
      @test b0.coords.v == b.coords.v
      @test isequal(b0.coords.q, b.coords.q)
      @test b0.coords.state == b.coords.state
      @test (b0.t_ref, b0.p_over_q_ref, b0.s, b0.step) == (b.t_ref, b.p_over_q_ref, b.s, b.step)
    end
    return chains
  end
  r45 = [1:16, 17:32, 33:45]
  r301 = [1:112, 113:224, 225:301]
  r1001 = [1:336, 337:672, 673:1001]
  r301f = [1:128, 129:256, 257:301]
  r1001f = [1:352, 353:704, 705:1001]
  cbl = test_chunks(bl, n -> Bunch(vc[1:n,:]; p_over_q_ref=R, species=e), r301)
  test_chunks(bl, n -> Bunch(vc[1:n,:]; p_over_q_ref=R, species=e), r1001)
  test_chunks(bl, n -> Bunch(vc[1:n,:]; p_over_q_ref=R, species=e), r45)
  test_chunks(bl, n -> Bunch(Float32.(vc[1:n,:]); p_over_q_ref=R, species=e), r301f)
  test_chunks(bl, n -> Bunch(vc[1:n,:], qc[1:n,:]; p_over_q_ref=R, species=e), r301)
  test_chunks(bl, n -> Bunch(vc[1:n,:], qc[1:n,:]; p_over_q_ref=R, species=e), r1001)
  test_chunks(bl, n -> Bunch(Float32.(vc[1:n,:]), Float32.(qc[1:n,:]); p_over_q_ref=R, species=e),
              r1001f)
  test_chunks(bl, n -> Bunch(vc[1:n,:]; p_over_q_ref=R, species=Species("muon")), r301)
  test_chunks(ramp, n -> Bunch(vc[1:n,:]), r301)
  test_chunks(ramp, n -> Bunch(Float32.(vc[1:n,:])), r1001f; ramp_update_each_particle=true)
  test_chunks(ramp, n -> Bunch(vc[1:n,:], qc[1:n,:]), r301; ramp_update_each_particle=true)
  # Particles lost at the aperture (x beyond ±0.1) in every chunk: each chunk writes the state in
  # its own copy, whose rows are copied back
  vl = copy(vc); vl[:, 1] .= 0.15 .* sin.(1:1001)
  test_chunks(bl, n -> Bunch(vl[1:n,:]; p_over_q_ref=R, species=e), r301)
  # (and before_turn sees the current state of its rows)
  nlost(b, r) = count(!=(BeamTracking.STATE_ALIVE), view(b.coords.state, r))
  lost1, lost3, lk3 = [], [], ReentrantLock()
  b301 = Bunch(vl[1:301,:]; p_over_q_ref=R, species=e)
  track!(b301, cbl; n_turns=3,
         before_turn=(b, t, r) -> append!(lost1, [(t, c, nlost(b, c)) for c in r301]))
  track!(Bunch(vl[1:301,:]; p_over_q_ref=R, species=e), cbl; n_turns=3,
         use_cpu_multithreading=true, n_chunks=3,
         before_turn=(b, t, r) -> lock(() -> push!(lost3, (t, r, nlost(b, r))), lk3))
  @test all(r -> 0 < nlost(b301, r) < length(r), r301)
  @test sort(lost3) == sort(lost1) && any(l -> l[3] > 0, lost1)
  # One chunk (n_chunks=1, or fewer particles than a chunk) is tracked as without threads
  b1 = Bunch(vc[1:301,:]; p_over_q_ref=R, species=e)
  b2 = Bunch(vc[1:301,:]; p_over_q_ref=R, species=e)
  track!(b1, cbl; n_turns=2)
  track!(b2, cbl; n_turns=2, use_cpu_multithreading=true, n_chunks=1,
         before_turn=(b, t, r) -> @test(r == 1:301 && b === b2))
  @test b1.coords.v == b2.coords.v && b1.t_ref == b2.t_ref
  # TPS coordinates are tracked serially, also with several chunks (GTPSA before v2 is not
  # thread-safe: in chunks on 4 threads the process aborted)
  dt = Descriptor(6, 2)
  mkt = () -> (Z = vars(Val(dt));
                Bunch([Z[j] + 1e-4*i for i in 1:6, j in 1:6]; p_over_q_ref=R, species=e))
  b1 = mkt(); b2 = mkt()
  ct = btbl.prepare(b1, bl; notify=false)
  track!(b1, ct; n_turns=2)
  track!(b2, ct; n_turns=2, use_cpu_multithreading=true, n_chunks=3,
         before_turn=(b, t, r) -> @test(r == 1:6 && b === b2))
  coefs = b -> [[t[k] for k in 0:GTPSA.numcoefs(t)-1] for t in b.coords.v]
  @test isequal(coefs(b1), coefs(b2))
  @test b1.t_ref == b2.t_ref && b1.coords.state == b2.coords.state
  # (and per launch, through the Beamline)
  b1 = mkt(); b2 = mkt()
  track!(b1, bl; notify=false)
  track!(b2, bl; notify=false, use_cpu_multithreading=true)
  @test isequal(coefs(b1), coefs(b2))
  # With IBS (the statistics of the whole Bunch) and several chunks each launch is threaded
  # instead
  test_chunks(ibs, n -> Bunch(vc[1:n,:]; p_over_q_ref=R, species=e), [1:301])
  # Negative control: in one turn, chunks of one shared Bunch (whose reference time each chunk
  # advances: the later chunks see the RF and the time dependent quadrupole at later times)
  b1 = Bunch(vc[1:301,:]; p_over_q_ref=R, species=e)
  b2 = Bunch(vc[1:301,:]; p_over_q_ref=R, species=e)
  track!(b1, cbl)
  opts = Ref(BeamTracking.LaunchOptions(b2.coords))
  for r in r301, pc in cbl
    btbl.run!(b2, pc, opts, r)
  end
  @test b1.coords.v[1:112,:] == b2.coords.v[1:112,:]
  @test b1.coords.v[113:224,:] != b2.coords.v[113:224,:] &&
        b1.coords.v[225:301,:] != b2.coords.v[225:301,:]
end
