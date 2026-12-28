const btbl = Base.get_extension(BeamTracking, :BeamTrackingBeamlinesExt)

@testset "BeamlinesUtils" begin
  @test btbl.rf_phi0_calc(RFParams(phi0 = 0.1), Species("electron")) ≈ 0.1 + pi
  @test btbl.rf_phi0_calc(RFParams(phi0 = 0.1, zero_phase = PhaseRef.Accelerating), Species("positron")) ≈ 0.1
  @test btbl.rf_phi0_calc(RFParams(phi0 = 0.1, zero_phase = PhaseRef.BelowTransition), Species("positron")) ≈ 0.1 - 0.5*pi
  @test btbl.rf_phi0_calc(RFParams(phi0 = 0.1, zero_phase = PhaseRef.AboveTransition), Species("electron")) ≈ 0.1 + 0.5*pi + pi
end

@testset "BeamlinesReference" begin
  e = Species("electron")
  p = Species("positron")
  R = Beamlines.E_to_R(e, 1e9) # Signed: negative for electrons
  v0 = [1e-3 2e-4 -5e-4 1e-4 1e-3 1e-3]

  # Species and energy unset in the Bunch are inherited from the Beamline
  b = Bunch(copy(v0))
  ref = btbl.resolve_reference!(b, e, R, false)
  @test b.species == e && b.p_over_q_ref ≈ R
  @test ref.species_ref == e && ref.p_over_q_ref ≈ R && ref.field_scale == 1

  # ... and unset in the Beamline are inherited from the Bunch
  b = Bunch(copy(v0); species=e, p_over_q_ref=1.1*R)
  ref = btbl.resolve_reference!(b, nothing, nothing, false)
  @test ref.species_ref == e && ref.p_over_q_ref == 1.1*R && b.p_over_q_ref == 1.1*R

  # Both set but different: the Bunch keeps its energy here, and is ramped when tracking
  b = Bunch(copy(v0); species=e, p_over_q_ref=1.1*R)
  ref = btbl.resolve_reference!(b, e, R, false)
  @test ref.p_over_q_ref == R && b.p_over_q_ref == 1.1*R

  # Errors
  @test_throws ErrorException btbl.resolve_reference!(Bunch(copy(v0)), nothing, R, false)                         # No species
  @test_throws ErrorException track!(Bunch(copy(v0); species=e), Beamline([Drift(L=1.0)]); notify=false)          # No energy
  @test_throws ErrorException btbl.resolve_reference!(Bunch(copy(v0); species=e, p_over_q_ref=-R), e, R, false)   # Wrong sign
  @test_throws ErrorException btbl.resolve_reference!(Bunch(copy(v0); species=p, p_over_q_ref=-R), e, nothing, false) # Fields have no physical value

  # Opposite charge: same magnetic rigidity magnitude, normalized strengths flip sign
  b = Bunch(copy(v0); species=p)
  ref = btbl.resolve_reference!(b, e, R, false)
  @test ref.field_scale == -1 && ref.p_over_q_ref == -R && b.p_over_q_ref == -R
  kn, ks = btbl.get_strengths(LatElement(L=2.0, Kn1=0.3).BMultipoleParams, 2.0, -R, -1)
  @test kn[1] ≈ -0.3
  kn, ks = btbl.get_strengths(LatElement(L=2.0, Bn1=0.3).BMultipoleParams, 2.0, -R, -1)
  @test kn[1] ≈ 0.3/(-R)

  # A positron through a Beamline designed for electrons (fields held fixed) is the same as
  # a positron through a Beamline designed for positrons with the same fields
  bl_e = Beamline([Quadrupole(L=0.5, Kn1=0.3), Drift(L=1.0), SBend(L=1.0, g=0.01, Kn0=0.01)]; species_ref=e, p_over_q_ref=R)
  bl_p = Beamline([Quadrupole(L=0.5, Kn1=-0.3), Drift(L=1.0), SBend(L=1.0, g=0.01, Kn0=-0.01)]; species_ref=p, p_over_q_ref=-R)
  b1 = Bunch(copy(v0); species=p); track!(b1, bl_e; notify=false)
  b2 = Bunch(copy(v0); species=p); track!(b2, bl_p; notify=false)
  @test b1.coords.v ≈ b2.coords.v
  @test b1.t_ref ≈ b2.t_ref

  # Different mass: a proton through a Beamline designed for deuterons at the same rigidity sees
  # the same fields, but z and t_ref are referenced to the deuteron (design) clock
  d = Species("deuteron")
  pr = Species("proton")
  R_d = Beamlines.E_to_R(d, 3e9)
  bl_d = Beamline([Quadrupole(L=0.5, Kn1=0.3), Drift(L=1.0)]; species_ref=d, p_over_q_ref=R_d)
  bl_pr = Beamline([Quadrupole(L=0.5, Kn1=0.3), Drift(L=1.0)]; species_ref=pr, p_over_q_ref=R_d)
  b1 = Bunch(copy(v0); species=pr); track!(b1, bl_d; notify=false)
  b2 = Bunch(copy(v0); species=pr); track!(b2, bl_pr; notify=false)
  @test b1.coords.v[:, [1,2,3,4,6]] ≈ b2.coords.v[:, [1,2,3,4,6]]
  t_d = 1.5/Beamlines.R_to_v(d, R_d)
  t_pr = 1.5/Beamlines.R_to_v(pr, R_d)
  @test b1.t_ref ≈ t_d && b2.t_ref ≈ t_pr
  beta = (1 + v0[6])/sqrt((1 + v0[6])^2 + 1/Beamlines.R_to_beta_gamma(pr, R_d)^2)
  @test b1.coords.v[1,5] ≈ b2.coords.v[1,5] + beta*C_LIGHT*(t_d - t_pr)

  # Normalized custom fields (Implicit potentials, RK4 fields) are normalized by the Beamline 
  # p_over_q_ref, so they track like the physical fields (R times the normalized ones), also for 
  # a Bunch with the opposite charge sign (and not like the field with the opposite sign)
  potential(x, y, s, t, k) = ((0.0, -k*y/2, k*x/2, -k*x^2*cos(s)), (0.0, 0.0, 0.0, 0.0, 0.0, -k/2, 0.0, 0.0, k/2, 0.0, 0.0, 0.0, -2*k*x*cos(s), 0.0, k*x^2*sin(s), 0.0))
  field(x, y, s, t, k) = (k*x*sin(s), k*y*cos(s), 0.0*x, k*y*sin(s), k*x*cos(s), 0.0*x)
  scaled(f, a) = (x, y, s, t, k) -> map(c -> c isa Tuple ? map(z -> a*z, c) : a*c, f(x, y, s, t, k))
  R0 = -10.0
  implicit_ele(f, nrm) = LatElement(L=1.2, four_potential=f, four_potential_params=0.1, four_potential_normalized=nrm, tracking_method=Implicit(), n_steps=5)
  rk4_ele(f, nrm) = LatElement(L=1.2, em_field=f, em_field_params=0.02, em_field_normalized=nrm, tracking_method=RK4(), n_steps=8)
  v1 = 1e-3 .* [1.0 0.2 -0.5 0.1 0.3 0.2; -0.3 0.1 0.8 -0.2 0.0 -0.1]
  for (mk, f) in ((implicit_ele, potential), (rk4_ele, field)), sp in (e, Species("positron"))
    function trk(ele)
      b = Bunch(copy(v1); species=sp, p_over_q_ref=(sp == e ? R0 : -R0))
      track!(b, Beamline([ele]; p_over_q_ref=R0, species_ref=e); notify=false)
      return b.coords.v
    end
    v_normalized = trk(mk(f, true))
    @test v_normalized ≈ trk(mk(scaled(f, R0), false)) atol=1e-18
    @test maximum(abs.(v_normalized .- trk(mk(scaled(f, -R0), false)))) > 1e-6
  end
end

@testset "Differentiable element length" begin
  # A Dual or TPS element length (with a Bunch t_ref of the same type, as the reference time 
  # depends on it) gives the derivative of the tracking with respect to it
  e = Species("electron")
  R = Beamlines.E_to_R(e, 10e9)
  v0 = [1e-3 2e-3 -1e-3 1e-3 0 1e-3]
  function trk(L; kw...)
    bl = Beamline([Quadrupole(L=L, Kn1=0.3; kw...), Drift(L=L)]; p_over_q_ref=R, species_ref=e)
    b = Bunch(v0 .+ zero(L); species=e, p_over_q_ref=R, t_ref=zero(L))
    track!(b, bl)
    return b.coords.v
  end
  h = 1e-6
  for n_slices in (1, 2)
    dual = ForwardDiff.derivative(L -> trk(L; n_slices), 1.0)
    @test dual ≈ (trk(1.0 + h; n_slices) .- trk(1.0 - h; n_slices)) ./ (2h) rtol=1e-7
  end
  d = Descriptor(1, 1)
  tps = trk(1.0 + TPS64(vars(Val(d))[1]))
  @test GTPSA.scalar.(tps) == trk(1.0)
  @test [t[1] for t in tps] ≈ ForwardDiff.derivative(trk, 1.0) rtol=1e-12
end

@testset "RF phase convention" begin
  # Same convention for every cavity tracking method: Accelerating accelerates the reference 
  # particle, and at the zero crossings a late particle (z < 0) loses energy above transition 
  # and gains energy below transition (the stable crossings)
  for spn in ("electron", "positron", "proton"), tm in (SaganCavity(), SolenoidKick(), DriftKick())
    sp = Species(spn)
    R = Beamlines.E_to_R(sp, 10e9)
    dpz = map((PhaseRef.Accelerating, PhaseRef.AboveTransition, PhaseRef.BelowTransition)) do zp
      bl = Beamline([Drift(L = 0.5), RFCavity(L = 0.1, voltage = 5e6, rf_frequency = 5e8, zero_phase = zp, tracking_method = tm)]; 
                    p_over_q_ref = R, species_ref = sp)
      b = Bunch([0 0 0 0 0 0.0; 0 0 0 0 -0.02 0]; species = sp, p_over_q_ref = R)
      track!(b, bl.line[2]; notify = false)
      b.coords.v[:, 6]
    end
    @test dpz[1][1] ≈ 5e6/10e9 rtol = 2e-2
    @test dpz[2][2] < -1e-5
    @test dpz[3][2] > 1e-5
  end
end

@testset "RF phase in Float32" begin
  # The constant RF phase enters cavity_kick! by its sine and cosine, computed in Float64, so in
  # Float32 the energy kick near a zero crossing is accurate to its rounding also with a phase
  # offset (pi: the other zero crossing, 2pi: the same machine as 0). The errors below are
  # 3.2 and 1.5 eps32*max|dpz| (1.5 with phi0 = 0); with sincos(omega*(phi0/omega + t)) in Float32
  # (before Dec 2026) they were 62 and 112 (the error grew as eps32*phi0)
  e = Species("electron")
  zs = [1e-5, -3e-5, 1e-4, -2e-4, 5e-4, -1e-3, 2e-3, 3.3e-4, -7.7e-4]
  for tm in (DriftKick(), SolenoidKick()), phi0 in (pi, 2pi)
    bl = Beamline([RFCavity(L=4.0, voltage=3.3e6, rf_frequency=5.9e8, phi0=phi0,
                            zero_phase=PhaseRef.AboveTransition, tracking_method=tm)];
                  E_ref=18e9, species_ref=e)
    pz64, pz32 = map((Float64, Float32)) do T
      v = zeros(T, length(zs), 6)
      v[:, 5] .= zs
      b = Bunch(v; species=e, p_over_q_ref=bl.p_over_q_ref)
      track!(b, bl)
      b.coords.v[:, 6]
    end
    @test maximum(abs.(pz32 .- pz64)) < 8*eps(Float32)*maximum(abs.(pz64))
  end
end

@testset "Time dependent RF phase" begin
  # A time dependent phi0 = 0.3 + 0*t tracks as phi0 = 0.3, with SIMD and a negative species_ref
  # (rf_phi0_calc added an Irrational pi, which the SIMD.Vec times could not take: MethodError
  # before Dec 2026). Not bitwise: the sine and cosine of the phase are then those of SIMD.Vec,
  # which can differ from Base's in the last bit
  e = Species("electron")
  v = [1e-3 0 -1e-3 0 1e-3 0; -1e-3 1e-4 0 0 -2e-3 1e-4; 0 0 0 0 5e-4 0; 2e-4 0 0 1e-5 1e-4 0]
  for tm in (DriftKick(), SolenoidKick())
    bl(phi0) = Beamline([RFCavity(L=0.5, voltage=2e6, rf_frequency=5e8, phi0=phi0,
                                  tracking_method=tm)]; E_ref=1e9, species_ref=e)
    b0 = Bunch(copy(v); species=e, p_over_q_ref=bl(0.3).p_over_q_ref)
    track!(b0, bl(0.3); use_explicit_SIMD=true)
    b = Bunch(copy(v); species=e, p_over_q_ref=bl(0.3).p_over_q_ref)
    track!(b, bl(0.3 + 0*Time()); use_explicit_SIMD=true)
    @test b.coords.v ≈ b0.coords.v rtol=4eps()
  end
end

@testset "Numbers next to TPSs with another current Descriptor" begin
  # A TPS in one place next to numbers in the others: the numbers become TPSs of its Descriptor d1. They
  # became ones of the current Descriptor (the last one made), an error if that is not d1
  e = Species("electron")
  R = Beamlines.E_to_R(e, 5e9)
  d1 = Descriptor(7, 2)
  x = vars(d1)
  k, o = x[7], one(x[7])
  coefs(t::TPS) = [t[i] for i in 0:GTPSA.numcoefs(t)-1]
  coefs(t) = t
  # Two elements: the second one starts with the reference momentum that the first one leaves
  lines = (
    (L, m) -> [Drift(L=L), Quadrupole(L=L, Kn1=0.3 + m, Kn2L=0.1, tilt2=0.1)],
    (L, m) -> [SBend(L=L, g=0.1, Kn0=0.1 + m, e1=0.05, tracking_method=Exact(), fringe_in=HardEdge()), Solenoid(L=L, Bsol=0.1 + m, Ks1=0.1)],
    (L, m) -> [LatElement(L=L, En0=1e5*(1 + m), tracking_method=Exact()), Quadrupole(L=L, Bn1=1.0 + m, tracking_method=MatrixKick(), n_slices=2)],
    (L, m) -> [RFCavity(L=L, voltage=1e6, rf_frequency=5e8, Kn1=0.1 + m, tracking_method=SaganCavity(n_cells=2)), Multipole(L=0.0, Kn0L=1e-3 + m)],
  )
  # The TPS in: a strength, the length, the reference momentum of the Bunch, of the line, of both; ramps
  for line in lines, (L, m, pb, pl) in ((0.5, k, R, R), (0.5 + k, 0.0, R, R), (0.5, 0.0, R*(1 + k), 1.001*R), (0.5, 0.0, R*o, R*(1 + k)),
                                         (0.5, 0.0, R*(1 + k), R*(1 + k)), (0.5, 0.0, R*(1 + k), R*(1 + 1e5*Time()))), prepared in (false, true)
    # (a SaganCavity does not support a time dependent energy gain)
    line === last(lines) && pl isa TimeDependentParam && continue
    function run()
      # (behind another Beamline, which the energy gain of the SaganCavity is relative to)
      bl = Branch([Beamline([Marker()]; species_ref=e, p_over_q_ref=R), Beamline(line(L, m); species_ref=e, p_over_q_ref=pl)]).beamlines[2]
      b = Bunch(reshape(1e-3*o .+ x[1:6], 1, 6); species=e, p_over_q_ref=pb, t_ref=0.0*o)
      prepared ? track!(b, btbl.prepare(b, bl; notify=false)) : track!(b, bl; notify=false)
      return coefs.(b.coords.v), coefs(b.p_over_q_ref), coefs(b.t_ref), b.coords.state
    end
    GTPSA.desc_current = d1
    expected = run()
    Descriptor(2, 1)
    @test isequal(run(), expected)
  end
end

@testset "TPS strengths next to numbers, of any Descriptor" begin
  # A DefExpr that is a TPS next to a number of another order (needs Beamlines 0.15.1), or a length that is a TPS: the
  # numbers become TPSs of its Descriptor, not of the current one (d2, with which the TPSs cannot be combined)
  d1 = Descriptor(3, 2)
  x = 0.1 + vars(d1)[1]
  c = Context(k=x)
  co(v) = [[t[i] for i in 0:GTPSA.numcoefs(t)-1] for v in v for t in v]
  for (q, L) in ((LatElement(Kn1=DefExpr(c -> c.k), Kn2=0.1, tilt2=0.3), 0.5), (LatElement(Kn1=0.2, Ks2L=0.1), x)),
      (f, args) in ((btbl.get_strengths, (10.0, 1.0)), (btbl.get_integrated_strengths, (10.0, 1.0)), (btbl.get_strengths, (x, 1.0)))
    bm = Beamlines.deval(q.BMultipoleParams, c)
    d2 = Descriptor(2, 1)
    r = f(bm, L, args...)
    @test GTPSA.desc_current == d2 && all(t -> GTPSA.getdesc(t) == d1, Iterators.flatten(r))
    GTPSA.desc_current = d1 # (the numbers were converted right with it)
    @test isequal(co(r), co(f(bm, L, args...)))
  end
  for (e, L) in ((LatElement(En1=DefExpr(c -> c.k), En2=0.1, etilt2=0.3), 0.5), (LatElement(En1=0.2, Es2L=0.1), x))
    em = Beamlines.deval(e.EMultipoleParams, c)
    d2 = Descriptor(2, 1)
    r = btbl.get_e_strengths(em, L)
    @test GTPSA.desc_current == d2 && all(t -> GTPSA.getdesc(t) == d1, Iterators.flatten(r))
  end
end
