@testset "Hard-edge fringe models" begin
  # The edge of every tracking method is Beamlines' HardEdge(moment, max_bmultipole) of each end:
  # Forest's exact dipole edge for Kn0 (horizontal poles) and Ks0 (vertical poles), the term of
  # the moment alpha of the dipole fringe field, the multipole edges of orders 1 to max_bmultipole,
  # and the face angles e1, e2 of BendParams, in the frame of the body
  e = Species("electron")
  R = Beamlines.pc_to_R(e, 10e6)
  tilde_m = massof(e)/10e6
  a = gyromagnetic_anomaly(e)
  v0 = [0.01 0.02 0.03 0.04 0.0 0.06;
        1e-3 1e-4 5e-4 -1e-4 0.0 1e-3;
        -2e-3 3e-3 1e-3 -2e-3 1e-3 -1e-2]
  line(els) = Beamline(els; p_over_q_ref=R, species_ref=e)
  function run(els; v=v0)
    b = Bunch(copy(v), repeat([1.0 0 0 0], size(v, 1)); p_over_q_ref=R, species=e)
    track!(b, line(els))
    return b
  end
  maxd(b1, b2) = max(maximum(abs, b1.coords.v - b2.coords.v),
                     maximum(abs, b1.coords.q - b2.coords.q))
  ends(f) = (; fringe_in=f, fringe_out=f)

  @testset "Edge maps to second order in the coordinates" begin
    # The hard-edge limit of the dipole fringe fields psi = b y - b''(alpha x^2 y + beta y^3),
    # beta = (1 - 2 alpha)/6 (alpha = 0: field independent of x; 1/8: one cylindrical harmonic),
    # to first order in the field (from the integrals of the Lorentz force along straight lines;
    # the same as tracking through tanh fringes of decreasing length), at the entrance of a normal
    # dipole k: dx = k (alpha x^2 + (1 - 2 alpha) y^2/2), dy = -2 alpha k x y,
    # dpx = 2 alpha k (y py - x px), dpy = -(1 - 2 alpha) k px y + 2 alpha k x py. At the exit
    # the same with -k. A skew dipole (vertical poles) is the normal one in the frame x' = -y,
    # y' = x. To second order in the coordinates there are no other terms (z changes at third
    # order)
    D2 = Descriptor(6, 2)
    x, px, y, py, z, pz = @vars(D2)
    function edge(kn, ks, alpha, sgn)
      c = Coords(fill(STATE_ALIVE, 1), collect(transpose(@vars(D2))), nothing, nothing, ())
      BeamTracking.fringe!(1, c, a, tilde_m, 1.0, nothing, nothing, kn, ks, SA[1], SA[kn], SA[ks],
                           alpha, 2, Val(sgn))
      return c.v[1, 1:5]
    end
    function expected(kn, ks, alpha, sgn)
      k = sgn*kn
      dn = [k*(alpha*x^2 + (1 - 2alpha)*y^2/2), 2alpha*k*(y*py - x*px), -2alpha*k*x*y,
            -(1 - 2alpha)*k*px*y + 2alpha*k*x*py]
      k = sgn*ks
      ds = [2alpha*k*x*y, (1 - 2alpha)*k*x*py - 2alpha*k*y*px,
            -k*(alpha*y^2 + (1 - 2alpha)*x^2/2), 2alpha*k*(y*py - x*px)]
      return [x + dn[1] + ds[1], px + dn[2] + ds[2], y + dn[3] + ds[3], py + dn[4] + ds[4], z]
    end
    coefs(t) = [t[i] for i in 0:GTPSA.numcoefs(t)-1]
    dist(m1, m2) = maximum(maximum(abs, coefs(m1[j]) - coefs(m2[j])) for j in 1:5)
    for sgn in (1, -1), alpha in (0.0, 1/8, 0.3), (kn, ks) in ((0.5, 0.0), (0.0, 0.5), (-0.4, 0.3))
      @test dist(edge(kn, ks, alpha, sgn), expected(kn, ks, alpha, sgn)) < 1e-15
      # (controls: the shape of the other sign, the edge of the other end)
      @test dist(edge(kn, ks, -alpha, sgn), expected(kn, ks, alpha, sgn)) > 0.1 || alpha == 0
      @test dist(edge(kn, ks, alpha, -sgn), expected(kn, ks, alpha, sgn)) > 0.1
    end
  end

  @testset "Straight dipole edge against Xsuite" begin
    # alpha = 0 is Forest's exact dipole edge: the effect of both edges (BothEnds - NoEnd) of a
    # straight dipole as Xsuite 0.118.0 computes it (Bend, angle = 0, edge model 'full'),
    # x px y py
    cases = (([0.01 0.02 0.03 0.04 0.0 0.06],
              [-1.7563675337790505e-04 0.0 -5.4178299888504866e-05 -5.6889821951439795e-04]),
             ([1e-3 1e-4 5e-4 -1e-4 0.0 1e-3],
              [4.377474757677469e-09 0.0 -4.998246588101482e-09 -4.016315781911332e-06]))
    for (v, dv_expected) in cases
      dv = map((HardEdge(moment=0), HardEdge(), nothing)) do f
        el = LatElement(L=1.0, Kn0=0.1, tracking_method=BendKick(order=2); ends(f)...)
        run([el]; v).coords.v[:, 1:4]
      end
      scale = maximum(abs, dv_expected)
      @test maximum(abs, dv[1] - dv[3] - dv_expected) < 1e-13*scale + 1e-16
      @test maximum(abs, dv[2] - dv[3] - dv_expected) > 0.1*scale # (control: alpha = 1/8)
    end
  end

  @testset "Defaults, BendParams and orientation" begin
    # A LatElement has no edge, the element kinds HardEdge() (moment = 1/8), SBend
    # HardEdge(moment = 0)
    @test run([LatElement(L=1.0, Kn1=0.3, tracking_method=MatrixKick())]).coords.v ==
          run([LatElement(L=1.0, Kn1=0.3, tracking_method=MatrixKick(),
                          fringe_at=Fringe.NoEnd)]).coords.v
    @test run([Quadrupole(L=1.0, Kn1=0.3)]).coords.v ==
          run([LatElement(L=1.0, Kn1=0.3, tracking_method=MatrixKick();
                          ends(HardEdge(moment=1/8, max_bmultipole=2))...)]).coords.v
    @test run([SBend(L=1.0, g_ref=0.1, Kn0=0.1)]).coords.v ==
          run([LatElement(L=1.0, g_ref=0.1, Kn0=0.1, tracking_method=BendKick();
                          ends(HardEdge(moment=0))...)]).coords.v

    # The edge does not depend on BendParams: g_ref = 0 tracks bitwise as no BendParams, also
    # with DriftKick and MatrixKick (before, BendParams chose the bend edge, else the straight one)
    for tm in (BendKick(order=4), DriftKick(order=4), MatrixKick(order=4)),
        f in (HardEdge(moment=0), HardEdge(moment=0.3))
      b1 = run([SBend(L=1.0, g_ref=0.0, Kn0=0.1, Kn1=0.2, Kn2=0.5, tracking_method=tm; ends(f)...)])
      b2 = run([LatElement(L=1.0, Kn0=0.1, Kn1=0.2, Kn2=0.5, tracking_method=tm; ends(f)...)])
      @test b1.coords.v == b2.coords.v
      @test b1.coords.q == b2.coords.q
    end

    # The skew dipole (vertical poles) is the normal one rolled by -π/2 (by tilt_ref with
    # g_ref = 0, or by an alignment tilt), with the same alpha, orbit and spin (to the rounding of
    # cos(π/2))
    for f in (HardEdge(moment=0), HardEdge(moment=0.3)), k in (0.1, -0.07)
      kw = (; L=1.0, tracking_method=DriftKick(order=6), n_steps=4, ends(f)...)
      bs = run([LatElement(; kw..., Ks0=k)])
      for t in (-pi/2, -pi/2 + 2pi)
        @test maxd(bs, run([SBend(; kw..., g_ref=0.0, tilt_ref=t, Kn0=k)])) < 3e-15
        @test maxd(bs, run([LatElement(; kw..., tilt=t, Kn0=k)])) < 3e-15
      end
      @test maxd(bs, run([LatElement(; kw..., tilt=pi/2, Kn0=k)])) > 1e-3 # (control)
    end

    # DriftKick and MatrixKick track a straight magnet with BendParams in the frame rolled by
    # tilt_ref, as BendKick does (to the integration error), with face angles of any size and
    # sign and different at the two ends; -tilt_ref is the control
    kw = (; L=1.0, g_ref=0.0, Kn0=0.02, Kn1=0.2, Ks2=0.7, e1=0.4, e2=-0.6, n_steps=40,
          ends(HardEdge(moment=0.2))...)
    for t in (0.3, 2.3, -1.1)
      bb = run([SBend(; kw..., tilt_ref=t, tracking_method=BendKick(order=8))])
      @test maxd(bb, run([SBend(; kw..., tilt_ref=t, tracking_method=DriftKick(order=8))])) < 3e-13
      @test maxd(bb, run([SBend(; kw..., tilt_ref=t, tracking_method=MatrixKick(order=8))])) < 3e-13
      @test maxd(bb, run([SBend(; kw..., tilt_ref=-t, tracking_method=DriftKick(order=8))])) > 1e-4
    end
    curved = (; L=1.0, g_ref=0.01, Kn0=0.01)
    @test_throws ErrorException run([SBend(; curved..., tracking_method=DriftKick())])
    @test_throws ErrorException run([SBend(; curved..., tracking_method=MatrixKick())])

    # A bend rolled by tilt_ref with g_ref = 0 is the same as rolled by an alignment tilt (edges
    # in the body frame), also with face angles and multipoles
    for t in (0.7, -2.9)
      kwb = (; L=2.0, g_ref=0.0, Kn0=0.05, Kn1=-0.1, Kn3=30.0, e1=-0.3, e2=0.5,
             tracking_method=BendKick(order=6), ends(HardEdge(moment=0.3, max_bmultipole=3))...)
      @test maxd(run([SBend(; kwb..., tilt_ref=t)]), run([SBend(; kwb..., tilt=t)])) < 1e-14
    end
  end

  @testset "Ends, slices and max_bmultipole" begin
    # Each end has its own model: an element in two slices is its two halves, the first with the
    # entrance model, the second with the exit model
    fin = HardEdge(moment=0.3, max_bmultipole=1)
    fout = HardEdge(moment=-0.2, max_bmultipole=4)
    kw = (; Kn0=0.05, Ks0=-0.03, Kn1=0.3, Ks2=-2.0, Kn3=40.0, Ks4=-300.0,
          tracking_method=DriftKick(order=4), n_steps=3)
    b1 = run([LatElement(; L=1.0, n_slices=2, fringe_in=fin, fringe_out=fout, kw...)])
    b2 = run([LatElement(; L=0.5, fringe_in=fin, kw...),
              LatElement(; L=0.5, fringe_out=fout, kw...)])
    @test b1.coords.v == b2.coords.v
    @test b1.coords.q == b2.coords.q
    b3 = run([LatElement(; L=0.5, fringe_in=fout, kw...),
              LatElement(; L=0.5, fringe_out=fin, kw...)])
    @test maxd(b1, b3) > 1e-6 # (control: the models swapped)

    # fringe_at says which ends are included: an end it leaves out has no edge, and setting it
    # keeps the models, so turning the ends on again gives the edges back
    el = LatElement(; L=1.0, n_slices=2, fringe_in=fin, fringe_out=fout, kw...)
    for (fa, fi, fo) in ((Fringe.EntranceEnd, fin, nothing), (Fringe.ExitEnd, nothing, fout),
                         (Fringe.NoEnd, nothing, nothing))
      el.fringe_at = fa
      b4 = run([LatElement(; L=1.0, n_slices=2, fringe_in=fi, fringe_out=fo, kw...)])
      @test run([el]).coords.v == b4.coords.v
      @test run([el]).coords.q == b4.coords.q
    end
    el.fringe_at = Fringe.BothEnds
    @test run([el]).coords.v == b1.coords.v
    @test run([el]).coords.q == b1.coords.q

    # Multipoles above max_bmultipole have no edge
    oct(f) = run([LatElement(L=0.5, Kn3=50.0, Ks3=20.0, tracking_method=DriftKick(order=4);
                             ends(f)...)])
    @test oct(HardEdge(max_bmultipole=2)).coords.v == oct(nothing).coords.v
    @test oct(HardEdge(max_bmultipole=3)).coords.v == oct(HardEdge(max_bmultipole=10)).coords.v
    @test maximum(abs, oct(HardEdge(max_bmultipole=3)).coords.v - oct(nothing).coords.v) > 1e-7

    # max_bmultipole = -1 is the solenoid edge alone, 0 adds the dipole edges, 1 the quadrupole's
    mag(f; kw...) = run([LatElement(; L=0.5, Kn0=0.05, Ks0=-0.03, Kn1=0.3,
                                    tracking_method=SolenoidKick(), ends(f)..., kw...)])
    @test mag(HardEdge(max_bmultipole=-1)).coords.v == mag(nothing).coords.v
    @test mag(HardEdge(max_bmultipole=-1)).coords.q == mag(nothing).coords.q
    @test maxd(mag(HardEdge(max_bmultipole=0)), mag(nothing)) > 1e-6
    @test maxd(mag(HardEdge(max_bmultipole=1)), mag(HardEdge(max_bmultipole=0))) > 1e-6
    sol(f) = run([LatElement(L=0.5, Ksol=0.2, tracking_method=SolenoidKick(); ends(f)...)])
    @test sol(HardEdge(max_bmultipole=-1)).coords.v == sol(HardEdge()).coords.v
    @test sol(HardEdge(max_bmultipole=-1)).coords.q == sol(HardEdge()).coords.q
    @test maxd(sol(HardEdge(max_bmultipole=-1)), sol(nothing)) > 1e-6
    @test maxd(mag(HardEdge(max_bmultipole=-1); Ksol=0.2), mag(nothing; Ksol=0.2)) > 1e-6
    # Each end by its own model
    skw = (; Ksol=0.2, Kn0=0.05, tracking_method=SolenoidKick())
    fs, fa = HardEdge(max_bmultipole=-1), HardEdge()
    b5 = run([LatElement(; L=0.5, n_slices=2, fringe_in=fs, fringe_out=fa, skw...)])
    @test b5.coords.v == run([LatElement(; L=0.25, fringe_in=fs, skw...),
                              LatElement(; L=0.25, fringe_out=fa, skw...)]).coords.v
    @test maxd(b5, run([LatElement(; L=0.5, n_slices=2, fringe_in=fa, fringe_out=fs, skw...)])) >
          1e-6 # (control: the models swapped)
    # Without the dipole edges, the face and its wedge stay: the entrance is the face (polar_Y!)
    # and the wedge with the dipole field (exact_wedge!), nothing else (no multipoles here)
    eb, kb = 0.1, 0.05
    bend(f) = run([SBend(; L=0.5, g_ref=kb, Kn0=kb, e1=eb, tracking_method=BendKick(order=4),
                         fringe_in=f, fringe_out=nothing)])
    bw = Bunch(copy(v0), repeat([1.0 0 0 0], size(v0, 1)); p_over_q_ref=R, species=e)
    for i in 1:size(v0, 1)
      BeamTracking.polar_Y!(i, bw.coords, eb, tilde_m, 1/sqrt(1 + tilde_m^2), a)
      BeamTracking.exact_wedge!(i, bw.coords, -eb, kb, tilde_m, 1/sqrt(1 + tilde_m^2), a)
    end
    track!(bw, line([SBend(; L=0.5, g_ref=kb, Kn0=kb, tracking_method=BendKick(order=4),
                           fringe_at=Fringe.NoEnd)]))
    @test maxd(bend(HardEdge(max_bmultipole=-1)), bw) < 1e-15
    @test maxd(bend(HardEdge(max_bmultipole=0)), bw) > 1e-6 # (control: the dipole edge)
    @test maxd(bend(nothing), bw) > 1e-6 # (control: no face)

    # The multipole edges of any order roll with the magnet: an alignment tilt of the magnet is
    # the same as its field rotated (the strengths of order n by (n + 1) tilt), orbit and spin.
    # (Not so for a dipole with alpha != 0: its poles are horizontal (Kn0) or vertical (Ks0) in
    # the body frame, so tilt0 rotates its field between fixed poles; roll it with tilt_ref or
    # tilt)
    for n in (1, 2, 3, 4, 6, 10), t in (0.3, -1.2)
      k = 1e-2*factorial(n)/0.03^n # kicks of ~1e-3 at r = 0.03
      kw = (; L=0.3, tracking_method=DriftKick(order=4),
            ends(HardEdge(moment=0.25, max_bmultipole=n))...)
      kwn = Dict(Symbol("Kn$n") => k)
      kwr = Dict(Symbol("Kn$n") => k, Symbol("tilt$n") => t)
      v = v0[1:1, :]
      b1 = run([LatElement(; kw..., kwn..., tilt=t)]; v)
      b2 = run([LatElement(; kw..., kwr...)]; v)
      b3 = run([LatElement(; kw..., kwn..., tilt=-t)]; v)
      @test maxd(b1, b2) < 1e-15
      @test maxd(b1, b3) > 1e-5 # (control)
    end
  end

  @testset "Symplectic edges in extreme geometries" begin
    # Every edge map is exactly symplectic: a magnet with strong multipoles of every order, both
    # dipoles, large and different face angles, a rolled body frame and a misalignment, around
    # an orbit with large angles and an energy offset
    D1x = Descriptor(6, 1)
    S = zeros(6, 6)
    for i in 1:3
      S[2i-1, 2i] = 1
      S[2i, 2i-1] = -1
    end
    vbig = [0.02 0.1 -0.03 0.08 0.01 0.05]
    kws = ((; L=0.5, g_ref=0.0, tilt_ref=2.3, Kn0=0.3, Ks0=-0.2, Kn1=2.0, Ks1=-1.0, Kn2=30.0,
              Ks3=-400.0, Kn5=1e6, e1=0.7, e2=-0.4, tracking_method=DriftKick(order=2),
              ends(HardEdge(moment=0.37, max_bmultipole=5))...),
           (; L=0.5, g_ref=0.4, tilt_ref=-0.8, Kn0=0.5, Kn1=-3.0, Ks2=20.0, Kn4=5e3, e1=-0.9,
              e2=0.6, tracking_method=BendKick(order=2),
              ends(HardEdge(moment=-0.1, max_bmultipole=4))...),
           (; L=0.5, Ksol=2.0, Kn1=1.0, Ks2=10.0, tracking_method=SolenoidKick(order=2),
              ends(HardEdge(max_bmultipole=6))...))
    for kw in kws, al in ((;), (; x_offset=3e-3, y_rot=-2e-3, tilt=0.4))
      b = Bunch(vbig .+ collect(transpose(@vars(D1x))); p_over_q_ref=R, species=e)
      track!(b, line([LatElement(; kw..., al...)]))
      @test all(==(STATE_ALIVE), b.coords.state)
      M = GTPSA.jacobian(b.coords.v)
      @test maximum(abs, M'*S*M - S) < 1e-13*maximum(abs, M)^2
    end
  end

  @testset "Zero field and derivatives at zero field" begin
    # Without a field the edges are the identity, also with face angles (the field-free wedge
    # undoes the face): to the rounding (before: Inf for e1 != 0 with Kn0 = 0 and multipoles)
    for tm in (BendKick(order=4), DriftKick(order=4))
      kw = (; L=1.0, g_ref=0.0, Kn0=0.0, Kn1=0.0, tracking_method=tm, n_steps=1)
      b1 = run([SBend(; kw..., e1=0.4, e2=-0.7)])
      b2 = run([SBend(; kw..., ends(nothing)...)])
      @test all(isfinite, b1.coords.v)
      @test maxd(b1, b2) < 1e-15
    end
    # Taylor series (GTPSA) and ForwardDiff against central differences: in the dipole strength
    # at zero field with face angles, in a face angle at zero, in the skew dipole with alpha
    k = @params(D1_1)[1]
    function xfin(el, p)
      b = Bunch(v0[2:2, :] .* one(p); p_over_q_ref=R, species=e)
      track!(b, line([el]))
      return b.coords.v[1, :]
    end
    for mkel in (p -> SBend(L=1.0, g_ref=0.01, Kn0=p, Kn1=0.1, e1=0.05, e2=-0.03),
                 p -> SBend(L=1.0, g_ref=0.0, Kn0=p, e1=0.2, e2=0.1,
                            tracking_method=DriftKick(order=4)),
                 p -> SBend(L=1.0, g_ref=0.01, Kn0=0.05, e1=p, e2=-0.03),
                 p -> SBend(L=1.0, g_ref=0.01, Kn0=0.05, e1=0.05, e2=p, tracking_method=Exact()),
                 p -> LatElement(L=0.5, Ks0=p, tracking_method=DriftKick(order=4);
                                 ends(HardEdge(moment=0.3))...))
      b = Bunch([TPS64{D1_1}(x) for x in v0[2:2, :]]; p_over_q_ref=R, species=e)
      track!(b, line([mkel(0.0 + k)]))
      @test all(isfinite, [t[0] for t in b.coords.v])
      dtps = [GTPSA.deriv(t, 7)[0] for t in b.coords.v[1, :]]
      ddual = ForwardDiff.derivative(p -> xfin(mkel(p), p), 0.0)
      h = 1e-4
      dcd = (xfin(mkel(h), h) - xfin(mkel(-h), h))/2h
      scale = maximum(abs, dcd)
      @test scale > 1e-5
      @test maximum(abs, ddual - dtps) < 1e-13*scale
      @test maximum(abs, dtps - dcd) < 1e-6*scale # (the error of the differences, of order h^2)
    end
  end

  @testset "Particles at the limits" begin
    # Particles for which an edge has no solution (no forward momentum, a square root or a
    # denominator of the edge maps out of its domain) are lost with finite coordinates; the
    # others in the same Bunch track as alone
    good = [1e-3 1e-4 5e-4 -1e-4 0.0 1e-3]
    bad = [0.0 0.8 0.0 0.7 0.0 0.0;  # px^2 + py^2 > (1 + δ)^2
           0.0 0.6 1.0 0.6 0.0 0.0;  # Forest's square root: 1 + 2 k x' y' y/(ps (1 + y'^2)) < 0
           1.0 0.0 1.0 0.0 0.0 0.0]  # the point transformation: its Jacobian 1 - 25^2
    for el in (LatElement(L=0.2, Kn0=-0.5, Kn2=100.0, tracking_method=DriftKick(order=2);
                          ends(HardEdge(moment=0.3))...),
               SBend(L=0.2, g_ref=0.0, Kn0=-0.5, Kn2=100.0, e1=0.6, e2=-0.5,
                     tracking_method=BendKick(order=2)))
      b = run([el]; v=vcat(good, bad))
      @test all(isfinite, b.coords.v)
      @test b.coords.state[1] == STATE_ALIVE
      @test all(!=(STATE_ALIVE), b.coords.state[2:end])
      # (the bend body picks a series by all SIMD lanes: the last bits depend on the other
      # particles)
      @test maximum(abs, b.coords.v[1:1, :] - run([el]; v=good).coords.v) < 1e-15
    end
  end

  @testset "Each edge map loses the particles outside its domain" begin
    # One edge alone (entrance and exit), each bad particle above lost by the step named there
    # (the square root of Forest's edge has sgn*k: the opposite field at the exit)
    edge!(c, sgn, Kn0, mm, kn) = BeamTracking.fringe!(1, c, a, tilde_m, 1.0, nothing, nothing, Kn0,
      nothing, mm, kn, SA[0.0], 0.0, 2, Val(sgn))
    for (bad, f!) in (([0.0 0.8 0.0 0.7 0.0 0.0], (c, sgn) -> edge!(c, sgn, -0.5, SA[1], SA[-0.5])),
                      ([0.0 0.6 1.0 0.6 0.0 0.0],
                       (c, sgn) -> edge!(c, sgn, -0.5*sgn, SA[1], SA[-0.5*sgn])),
                      ([1.0 0.0 1.0 0.0 0.0 0.0],
                       (c, sgn) -> edge!(c, sgn, nothing, SA[3], SA[100.0])))
      for sgn in (1, -1)
        c = Coords(fill(STATE_ALIVE, 1), copy(bad), nothing, nothing, ())
        f!(c, sgn)
        @test c.state[1] != STATE_ALIVE
        @test c.v == bad # (the coordinates of a lost particle are left as they were)
      end
    end
  end

  @testset "Number types" begin
    # 32-bit coordinates (no 64-bit constants in the edges), SIMD lanes against single particles
    el = SBend(L=0.5, g_ref=0.0, tilt_ref=0.4, Kn0=0.1, Ks0=0.05, Kn1=0.3, Ks2=-2.0, Kn3=40.0,
               e1=0.3, e2=-0.2, tracking_method=DriftKick(order=4);
               ends(HardEdge(moment=0.3, max_bmultipole=3))...)
    vm = repeat(v0[2:3, :], 9) .* (1 .+ 0.1 .* (1:18))
    b64 = run([el]; v=vm)
    b32 = Bunch(Float32.(vm), Float32.(repeat([1.0 0 0 0], 18)); p_over_q_ref=R, species=e)
    track!(b32, line([el]))
    @test eltype(b32.coords.v) == Float32
    @test maximum(abs, b32.coords.v - b64.coords.v) < 1e-5*maximum(abs, b64.coords.v)
    for i in (1, 7, 18)
      bi = run([el]; v=vm[i:i, :])
      @test bi.coords.v[1, :] == b64.coords.v[i, :]
      @test bi.coords.q[1, :] == b64.coords.q[i, :]
    end

    # A thin dipole whose strength is a Taylor series (a corrector as a knob): no edges for zero
    # length, and no strengths computed for them (dividing a Taylor series by L = 0 aborts GTPSA)
    D = Descriptor(6, 1, 1, 1)
    bt = Bunch(collect(transpose(@vars(D))); p_over_q_ref=R, species=e)
    track!(bt, line([Multipole(L=0.0, Kn0L=1e-3 + @params(D)[1])]))
    @test bt.coords.v[1, 2][0] == -1e-3
    @test bt.coords.v[1, 2][params=(1 => 1,)] == -1
  end

  @testset "Edge integrals" begin
    # Not implemented: an error, unless the element has no edge model
    el = SBend(L=1.0, g_ref=0.01, Kn0=0.01, edge1_int=0.05)
    @test_throws ErrorException run([el])
    el.fringe_at = Fringe.NoEnd
    @test all(isfinite, run([el]).coords.v)
  end
end
