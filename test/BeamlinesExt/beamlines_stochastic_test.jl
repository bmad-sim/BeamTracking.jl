using Random 

@testset "Stochastic radiation" begin
  Random.seed!(0)

  # Here just check that they don't bug out
  p_over_q_ref = Beamlines.E_to_R(Species("electron"), 18e9)
  bend = SBend(g = 0.01, L = 2.0, 
  tracking_method = BendKick(order = 2), n_steps = 1, 
  rad_damping = true, rad_fluctuations = true)
  line = Beamline([bend], species_ref = Species("electron"), p_over_q_ref = p_over_q_ref)

  v0 = [0.01 0.02 0.03 0.04 0.05 0.06]
  b0 = Bunch(copy(v0), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  bend.tracking_method = BendKick(order = 2); bend.n_steps = 2
  bend.rad_damping = true; bend.rad_fluctuations = true
  b0 = Bunch(copy(v0), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  bend.tracking_method = BendKick(order = 4); bend.n_steps = 1
  bend.rad_damping = true; bend.rad_fluctuations = true
  b0 = Bunch(copy(v0), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  bend.tracking_method = BendKick(order = 4); bend.n_steps = 2
  bend.rad_damping = true; bend.rad_fluctuations = true
  b0 = Bunch(copy(v0), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  bend.tracking_method = BendKick(order = 6); bend.n_steps = 1
  bend.rad_damping = true; bend.rad_fluctuations = true
  b0 = Bunch(copy(v0), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  bend.tracking_method = BendKick(order = 6); bend.n_steps = 2
  bend.rad_damping = true; bend.rad_fluctuations = true
  b0 = Bunch(copy(v0), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  bend.tracking_method = BendKick(order = 8); bend.n_steps = 1
  bend.rad_damping = true; bend.rad_fluctuations = true
  b0 = Bunch(copy(v0), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  bend.tracking_method = BendKick(order = 8); bend.n_steps = 2
  bend.rad_damping = true; bend.rad_fluctuations = true
  b0 = Bunch(copy(v0), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  # Now just check SIMD , if it doesn't bug out
  bend.tracking_method = BendKick(order = 8); bend.n_steps = 2
  bend.rad_damping = true; bend.rad_fluctuations = true
  b0 = Bunch(rand(10,6), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  # Track TPSA make sure no errors, and equivalent with fluctuations on vs. off
  bend.tracking_method = BendKick(order = 2); bend.n_steps = 1
  bend.rad_damping = true; bend.rad_fluctuations = true
  b0 = Bunch(vars(D1), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b0, line)

  # Track TPSA make sure no errors
  bend.tracking_method = BendKick(order = 2); bend.n_steps = 1
  bend.rad_damping = true; bend.rad_fluctuations = false
  b02 = Bunch(vars(D1), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
  track!(b02, line)

  @test norm(normTPS.(b0.coords.v - b02.coords.v)) == 0

  # A tilted bend acts as rotating into the bend frame, tracking the untilted bend and rotating
  # back. With the same random numbers this holds for the radiation fluctuations as well.
  function dipole(x, y, s, t, p)
    g, Kn0 = p
    potential = (0.0, 0.0, 0.0, -Kn0*(x + g*x^2/2))
    jac = (0.0,            0.0, 0.0, 0.0,
           0.0,            0.0, 0.0, 0.0,
           0.0,            0.0, 0.0, 0.0,
           -Kn0*(1 + g*x), 0.0, 0.0, 0.0)
    return potential, jac
  end
  function rot(v, a)
    c = cos(a)
    s = sin(a)
    return [c*v[1]+s*v[3] c*v[2]+s*v[4] -s*v[1]+c*v[3] -s*v[2]+c*v[4] v[5] v[6]]
  end
  function track_seeded(kw, v)
    tm = haskey(kw, :four_potential) ? Implicit(order = 2) : haskey(kw, :En0) ? Exact() : BendKick(order = 2)
    line = Beamline([LatElement(; L = 2.0, tracking_method = tm, n_steps = 2, rad_damping = true, rad_fluctuations = true, fringe_in=HardEdge(cylindrical_dipole=false), fringe_out=HardEdge(cylindrical_dipole=false), kw...)],
                    species_ref = Species("electron"), p_over_q_ref = p_over_q_ref)
    b = Bunch(copy(v), species = line.species_ref, p_over_q_ref = line.p_over_q_ref)
    Random.seed!(1)
    track!(b, line)
    return b.coords.v
  end
  tilt = 0.4
  for kw in ((g = 0.01,), (g = 0.01, Kn1 = 0.1),
             (g_ref = 0.01, four_potential = dipole, four_potential_params = (0.01, 0.01), four_potential_normalized = true))
    @test track_seeded((; tilt_ref = tilt, kw...), v0) ≈ rot(track_seeded(kw, rot(v0, tilt)), -tilt) atol=1e-14
  end
  # A separator whose field components (En0, Es0) rotate its field by the same angle
  E = 1e7
  @test track_seeded((En0 = E*cos(tilt), Es0 = -E*sin(tilt)), v0) ≈ rot(track_seeded((En0 = E,), rot(v0, tilt)), -tilt) atol=1e-14
end

# The textbook quantum excitation (Sands): per length, the variance of the relative energy kicks
# grows by 55/(24√3) r_e ħc/(mc²) γ^5 |g|^3, with |g| = c|B|/P. Integrated over an element at a
# fixed reference energy, it is the variance of pz after one pass of particles that start on the
# axis (fluctuations only; an accelerating cavity: see below). For N particles the relative
# statistical error of a variance is sqrt(2/N); the tolerances are 5 times that
@testset "Stochastic radiation: SaganCavity" begin
  e = Species("electron")
  mc2 = massof(e)
  C_q = 55/(24*sqrt(3))*R_ELECTRON*H_BAR*C_LIGHT/mc2
  sample_var(x) = (m = sum(x)/length(x); sum(abs2, x .- m)/(length(x) - 1))
  N = 40_000
  Bn0 = 0.05
  L = 2.0
  E0 = 1e9
  P(E) = sqrt(E^2 - mc2^2)
  # Without acceleration: 4 cells in Float64 and Float32, with spin, a positron Bunch on the
  # electron line (the fixed field Bn0 bends it the other way with the same |g|), one kick in the
  # center (n_cells = 0), no active length (L_active = 0). Accelerating on crest by
  # dE_ref = voltage with 4 cells. SaganCavity needs a voltage: 1 V without acceleration (a kick
  # of at most 1 eV: lost in the rounding of the squared energy in Float32, at most 1e-9 of pz in
  # Float64), and the reference before the cavity (a Branch)
  cavity(dE; kw...) = Branch([Marker(E_ref = E0, species_ref = e),
                              RFCavity(; dE_ref = dE, kw...)]).beamlines[2].line[1]
  cases = ((0.0, Float64, SaganCavity(n_cells = 4), e, false),
           (0.0, Float32, SaganCavity(n_cells = 4), e, false),
           (0.0, Float64, SaganCavity(n_cells = 4), e, true),
           (0.0, Float64, SaganCavity(n_cells = 4), Species("positron"), false),
           (0.0, Float64, SaganCavity(n_cells = 0), e, false),
           (0.0, Float64, SaganCavity(n_cells = 4, L_active = 0.0), e, false),
           (2e8, Float64, SaganCavity(n_cells = 4), e, false))
  for (dE, T, tm, sp, spin) in cases
    kw = (L = L, voltage = max(dE, 1.0), rf_frequency = 1e9, Bn0 = Bn0, rad_fluctuations = true,
          tracking_method = tm)
    ele = cavity(dE; kw...)
    q = spin ? repeat(T[1 0 0 0], N) : nothing
    b = Bunch(zeros(T, N, 6), q; species = sp,
              p_over_q_ref = (sp == e ? 1 : -1)*Beamlines.E_to_R(e, ele.E_ref - ele.dE_ref))
    Random.seed!(2)
    track!(b, ele; notify = false)
    @test all(==(STATE_ALIVE), b.coords.state)
    spin && @test all(x -> isapprox(x, 1; rtol = 1e-6), sum(abs2, b.coords.q; dims = 2))
    # The kicks of the 4 cells are relative to the reference of each, E_k = E0 + dE(k - 1/2)/4
    # (the field Bn0 is fixed: |g| = c Bn0/P_k), and the reference shifts that follow rescale them
    # by P_k/P1 to the exit reference P1 (without acceleration all cells are the same)
    expected = sum(1:4) do k
      E = E0 + dE*(k - 1/2)/4
      C_q*(E/mc2)^5*(C_LIGHT*Bn0/P(E))^3*L/4*(P(E)/P(E0 + dE))^2
    end
    @test sample_var(Float64.(b.coords.v[:, 6])) ≈ expected rtol = 5*sqrt(2/N)
  end

  # A thin cavity (L = 0) has no radiation: it runs with the fluctuations on
  ele = cavity(0.0; L = 0.0, voltage = 1e6, rf_frequency = 1e9, Kn1L = 0.01,
               rad_fluctuations = true, tracking_method = SaganCavity())
  b = Bunch(fill(1e-3, 10, 6); species = e, p_over_q_ref = Beamlines.E_to_R(e, E0))
  track!(b, ele; notify = false)
  @test all(==(STATE_ALIVE), b.coords.state) && all(isfinite, b.coords.v)

  # TPS coordinates get no fluctuations, as with the other tracking methods
  bs = map((true, false)) do fluct
    ele = cavity(0.0; L = L, voltage = 1.0, rf_frequency = 1e9, Bn0 = Bn0,
                 rad_fluctuations = fluct, tracking_method = SaganCavity(n_cells = 4))
    b = Bunch(vars(D1); species = e, p_over_q_ref = Beamlines.E_to_R(e, E0))
    track!(b, ele; notify = false)
    b
  end
  @test norm(normTPS.(bs[1].coords.v - bs[2].coords.v)) == 0
end

# Radiation in Float32 (before the fix mc2^7 and E_ref^5 overflowed: the fluctuations were NaN and
# every particle was lost; mc2^4 was subnormal for protons: their damping 13% off at 1 TeV, NaN at
# 7.5 TeV where E_ref^3 overflowed)
@testset "Radiation in Float32" begin
  # Fluctuations of electrons in a bend: the variance of the quantum excitation (see above) in
  # both precisions, which agree with each other within statistics
  e = Species("electron")
  mc2 = massof(e)
  C_q = 55/(24*sqrt(3))*R_ELECTRON*H_BAR*C_LIGHT/mc2
  sample_var(x) = (m = sum(x)/length(x); sum(abs2, x .- m)/(length(x) - 1))
  N = 40_000
  g = 0.01
  L = 2.0
  for E in (1e9, 18e9)
    var_pz = map((Float64, Float32)) do T
      line = Beamline([SBend(L = L, g = g, tracking_method = BendKick(), n_steps = 2,
                             rad_fluctuations = true)]; species_ref = e, E_ref = E)
      b = Bunch(zeros(T, N, 6); species = e, p_over_q_ref = line.p_over_q_ref)
      Random.seed!(3)
      track!(b, line)
      @test all(==(STATE_ALIVE), b.coords.state)
      sample_var(Float64.(b.coords.v[:, 6]))
    end
    @test var_pz[1] ≈ C_q*(E/mc2)^5*g^3*L rtol = 5*sqrt(2/N)
    @test var_pz[2] ≈ C_q*(E/mc2)^5*g^3*L rtol = 5*sqrt(2/N)
    @test var_pz[2] ≈ var_pz[1] rtol = 5*sqrt(4/N)
  end

  # Damping of protons: the energy loss of the Larmor formula, -(2/3) r_p γ^3 g^2 L in pz (β = 1),
  # and Float32 agrees with Float64 to its rounding
  p = Species("proton")
  for E in (1e12, 7.5e12)
    pz = map((Float64, Float32)) do T
      line = Beamline([SBend(L = L, g = g, tracking_method = BendKick(), rad_damping = true)];
                      species_ref = p, E_ref = E)
      b = Bunch(zeros(T, 1, 6); species = p, p_over_q_ref = line.p_over_q_ref)
      track!(b, line)
      Float64(b.coords.v[1, 6])
    end
    @test pz[1] ≈ -2/3*R_PROTON*(E/massof(p))^3*g^2*L rtol = 1e-4
    @test pz[2] ≈ pz[1] rtol = 1e-5
  end
end
