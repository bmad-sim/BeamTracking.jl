@testset "Beamlines Context test" begin
    # get sample data
  ele1 = Drift(L = 5)
  ele2 = Drift(L = 6)
  bl1 = Beamline([ele1], E_ref=18e9, species_ref=Species("electron"))
  bl2 = Beamline([ele2], E_ref=18e9, species_ref=Species("electron"))
  b01 = Bunch(collect(transpose(vars(Val(D1)))), nothing, p_over_q_ref=bl1.p_over_q_ref, species=Species("electron"))
  b02 = Bunch(collect(transpose(vars(Val(D1)))), nothing, p_over_q_ref=bl1.p_over_q_ref, species=Species("electron"))
  track!(b01, bl1)
  track!(b02, bl2)
  v1 = GTPSA.jacobian(b01.coords.v)
  v2 = GTPSA.jacobian(b02.coords.v)

  # Now use contexts: the Beamline's own, with values tried temporarily (push!/pop!, withvalues)
  ele = Drift(L=DefExpr(c -> c.L))
  bl = Beamline([ele], E_ref=18e9, species_ref=Species("electron"), context=Context(L = 5))
  newbunch() = Bunch(collect(transpose(vars(Val(D1)))), nothing, p_over_q_ref=bl1.p_over_q_ref,
                     species=Species("electron"))
  jac(bunch) = GTPSA.jacobian(bunch.coords.v)
  b0 = newbunch(); track!(b0, bl)
  @test jac(b0) ≈ v1
  push!(bl.context; L = 6)
  b0 = newbunch(); track!(b0, bl)
  @test jac(b0) ≈ v2
  pop!(bl.context)
  b0 = newbunch(); track!(b0, bl)
  @test jac(b0) ≈ v1
  withvalues(bl.context; L = 6) do
    b0 = newbunch(); track!(b0, bl)
    @test jac(b0) ≈ v2
  end
  @test bl.context.L == 5

  # An element that is not in a Beamline uses DEFAULT_CONTEXT
  elef = Drift(L=DefExpr(c -> c.Lfree))
  withvalues(DEFAULT_CONTEXT; Lfree = 6) do
    b0 = newbunch(); track!(b0, elef)
    @test jac(b0) ≈ v2
  end
end

@testset "withvalues: each task tracks with its own values" begin
  qf = Quadrupole(Kn1=0.36, L=0.5)
  qd = Quadrupole(Kn1=DefExpr(() -> -qf.Kn1), L=0.5) # (captures the element)
  d = Drift(L=DefExpr(c -> c.l))
  ring = Beamline([qf, d, qd, d]; species_ref=Species("electron"), E_ref=5e9, context=Context(l=1.0))
  v0 = [1e-3 1e-4 -1e-3 2e-4 0.0 1e-3]
  bunch() = Bunch(copy(v0); species=ring.species_ref, p_over_q_ref=ring.p_over_q_ref)
  function track_both()
    a, b = bunch(), bunch()
    track!(a, ring)
    chains = Base.get_extension(BeamTracking, :BeamTrackingBeamlinesExt).prepare(b, ring)
    return a.coords.v, b, chains
  end
  xs = 0.30:0.01:0.37
  # With the values set in the elements
  expected = map(xs) do x
    qf.Kn1 = x; ring.context.l = 1 + x
    first(track_both())
  end
  qf.Kn1 = 0.36; ring.context.l = 1.0
  now = first(track_both())
  results = fetch.([Threads.@spawn begin
    v, b, chains = withvalues(qf => (; Kn1=x), ring.context => (; l=1 + x)) do
      yield()
      track_both()
    end
    track!(b, chains) # (prepared chains keep the values)
    v, b.coords.v
  end for x in xs])
  @test all(isequal(r, (e, e)) for (r, e) in zip(results, expected))
  @test allunique(expected) && isequal(first(track_both()), now) && !(now in expected)
end
