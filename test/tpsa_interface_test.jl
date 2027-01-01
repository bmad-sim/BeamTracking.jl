# Tracking with the TPSs of another TPSA library, without the supertypes of TPSAInterface (wrapped_tpsa.jl): the same as with GTPSA, bitwise
include("wrapped_tpsa.jl")

@testset "TPSs of another TPSA library" begin
  Re = WrappedTPSA.Re
  @test !(Re <: BeamTracking.TPSAInterface.AbstractTPS)
  d = Descriptor(6, 3; np=1, po=1)
  x = vars(d)
  k = only(prms(d))
  coefs(t::TPS64) = [t[i] for i in 0:GTPSA.numcoefs(t)-1]
  coefs(t) = coefs(t.t)
  # w: the type of the coordinates, p: of a parameter
  function track(make, w, p; spin, t_ref=0.0)
    bl = Beamline([make(p)]; species_ref=Species("electron"), E_ref=5e9)
    v = permutedims([w(a) for a in [1e-3, 1e-4, 2e-3, -1e-4, 1e-3, 1e-4] .+ x])
    b = Bunch(; v, species=Species("electron"), p_over_q_ref=bl.p_over_q_ref, spin, t_ref)
    track!(b, bl)
    return coefs.(spin ? [vec(b.coords.v); vec(b.coords.q)] : vec(b.coords.v))
  end
  for make in (p -> Quadrupole(L=0.5, Kn1=p(0.3), Ks1=0.1), p -> Sextupole(L=0.5, Kn2=p(0.3)), p -> Multipole(Kn2L=p(0.3), Kn4L=2.0),
               p -> SBend(L=1.0, g=0.1, Kn0=0.1, Kn1=p(0.3), e1=0.05), p -> SBend(L=1.0, g=0.1, tracking_method=Exact()),
               p -> Solenoid(L=0.5, Ksol=p(0.3)), p -> RFCavity(L=0.5, voltage=p(1e6), rf_frequency=5e8), p -> Patch(dx=1e-3, dy_rot=1e-3),
               p -> Quadrupole(L=0.5, Kn1=p(0.3), x_offset=1e-3, y_rot=1e-3, tilt=0.1, tracking_method=DriftKick())), spin in (false, true)
    @test track(make, identity, identity; spin) == track(make, Re, identity; spin)                      # numbers as parameters
    @test track(make, identity, a -> a + k*a; spin) == track(make, Re, a -> Re(a + k*a); spin)          # TPSs
  end
  # A length (then the reference time is a TPS too)
  for make in (p -> Drift(L=p(0.5)), p -> Quadrupole(L=p(0.5), Kn1=0.3))
    @test track(make, identity, a -> a + k*a; spin=true, t_ref=0*k) == track(make, Re, a -> Re(a + k*a); spin=true, t_ref=Re(0*k))
  end
end
