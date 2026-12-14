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
end
