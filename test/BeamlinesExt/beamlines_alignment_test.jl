include("../lattices/alignment_lat.jl")

v1 = [0.1  0.2  0.3  0.4  0.5  0.6]
drift_out = [0.3603778219616477 0.20000000000000004 0.8207556439232953 0.4 0.5565025848905005 0.6]
# From Tao (Bmad), see bend1 in alignment_lat.jl. (The values before Dec 2026 were BeamTracking's own,
# with the bend rolled by tilt_ref twice: 0.035 off)
bend1_out = [0.48015757939321635 0.2932887775609349 0.9026001818793608 0.4330985008722781 0.41673269127380547 0.6]
kicker1_out = [0.35583409051960385 0.19007681187771291 0.8203003409845823 0.399362770761857 0.5571770838946251 0.6]

@testset "BeamlinesAlignment" begin
  b1 = Bunch(deepcopy(v1), species=Species("electron"))
  track!(b1, bline_drift1)
  @test b1.coords.v ≈ drift_out

  b2 = Bunch(deepcopy(v1), species=Species("electron"))
  track!(b2, bline_drift2)
  @test b2.coords.v ≈ drift_out

  b3 = Bunch(deepcopy(v1), species=Species("electron"))
  track!(b3, bline_bend1)
  @test b3.coords.v ≈ bend1_out

  b4 = Bunch(deepcopy(v1), species=Species("electron"))
  track!(b4, bline_bend2)
  @test b4.coords.v ≈ drift_out

  b5 = Bunch(deepcopy(v1), species=Species("electron"))
  track!(b5, bline_kicker1)
  @test b5.coords.v ≈ kicker1_out
end

# A bend with tilt_ref: its body frame is rolled by tilt_ref (PALS), with or without misalignment.
# The roll is part of the branch <-> body transform, at the ends of every slice
@testset "Bends rolled by tilt_ref" begin
  e = Species("electron")
  R = Beamlines.pc_to_R(e, 1e9)
  bl(els) = Beamline(els; p_over_q_ref=R, species_ref=e)
  function run(els, v=[1e-3 2e-3 -1e-3 1e-3 0 1e-3; -2e-3 -1e-3 3e-3 -2e-3 0 -2e-3]; callbacks=(),
               spin=true)
    q = spin ? repeat([0.6 0.8 0 0], size(v, 1)) : nothing
    b = Bunch(copy(v), q; species=e, p_over_q_ref=R, callbacks=callbacks)
    track!(b, bl(els))
    return b.coords.v, b.coords.q
  end
  mis = (x_offset=1e-3, y_offset=-2e-3, z_offset=3e-3, tilt=0.01)

  # Tao (Bmad): sbend L = 2, g = 0.05, fringe_type = none, offsets as mis, roll = 0.01 (with no
  # pitch Bmad's rotation is about the chord midpoint, as PALS), p0c = 1 GeV, the two particles of run
  tao = Dict(0.7 => [0.005938539263063044 0.0027126305904030903 0.0004897245804331984 0.00029315062034618853 -0.00025407364656964684 0.001;
                     -0.0032794098718402307 -0.0005016399141380464 -0.0017029899031531658 -0.002887061835983899 0.00015098951379743496 -0.002],
             -2.3 => [0.003977529635500048 0.0011761011706860494 0.001352291946022681 0.0015779136138451874 0.00017719609803085005 0.001;
                      -0.004819396733105848 -0.0016137557479649343 -0.0004219159584629261 -0.0011866617841508277 -0.00013940093833154877 -0.002])
  for (t, v_tao) in tao
    v, _ = run([SBend(; L=2.0, g_ref=0.05, Kn0=0.05, tilt_ref=t, fringe_at=Fringe.NoEnd, mis...)])
    @test isapprox(v, v_tao; atol=2e-12)
  end

  for t in (0.7, -2.3)
    kw = (; L=2.0, g_ref=0.05, Kn0=0.051, e1=0.05, e2=-0.03, tilt_ref=t, tracking_method=BendKick())
    # An all-zero misalignment is no misalignment (with tilt_ref rolled twice: 0.06 off)
    a = run([SBend(; kw..., n_slices=3, x_offset=0.0)])
    b = run([SBend(; kw..., n_slices=3)])
    @test maximum(maximum(abs.(x - y)) for (x, y) in zip(a, b)) < 1e-15
    # Sliced (every slice rolled in and out) as in pieces, each rolled by tilt_ref, and as unsliced
    f = HardEdge(cylindrical_dipole=false)
    pieces = [SBend(; kw..., L=2/3, e1=(j == 1 ? 0.05 : 0.0), e2=(j == 3 ? -0.03 : 0.0),
                    fringe_in=(j == 1 ? f : nothing), fringe_out=(j == 3 ? f : nothing))
              for j in 1:3]
    c = run(pieces)
    @test maximum(maximum(abs.(x - y)) for (x, y) in zip(b, c)) < 1e-15
    d = run([SBend(; kw...)])
    @test maximum(maximum(abs.(x - y)) for (x, y) in zip(b, d)) < 1e-15
    # RK4 tracks the body in the rolled frame too (before Dec 2026 its fields were in the branch
    # frame: 0.064 off)
    v_rk, _ = run([SBend(; L=2.0, g_ref=0.05, Kn0=0.051, tilt_ref=t, fringe_at=Fringe.NoEnd, n_steps=1000,
                         tracking_method=RK4())]; spin=false)
    v_bk, _ = run([SBend(; L=2.0, g_ref=0.05, Kn0=0.051, tilt_ref=t, fringe_at=Fringe.NoEnd)]; spin=false)
    @test isapprox(v_rk, v_bk; atol=1e-12)
  end

  # Callbacks inside a sliced rolled bend: out of the body frame into the branch frame they give,
  # at every step, the exit coordinates of the bend ending there. Inside a slice the body frame is
  # rolled: x = cos(tilt_ref) x_branch + sin(tilt_ref) y_branch (PALS); at the end of a slice the
  # particles are back in the branch frame (as for misaligned elements). One particle: the callback
  # copies all coordinates, and several particles are tracked together only if they fill a SIMD
  # Vec (2 Float64 on aarch64, not on x86 with AVX2, where each was tracked alone)
  v1 = [1e-3 2e-3 -1e-3 1e-3 0 1e-3]
  t = 0.7
  kw = (; g_ref=0.05, Kn0=0.051, tilt_ref=t, tracking_method=BendKick())
  body = []
  branch = []
  function save!(i, coords, p)
    push!(body, copy(coords.v))
    transforms_out!(i, coords, p)
    push!(branch, (copy(coords.v), copy(coords.q)))
    transforms_in!(i, coords, p)
  end
  run([SBend(; kw..., L=2.0, n_steps=2, n_slices=3)], v1; callbacks=(save!,))
  @test length(branch) == 6
  for k in 1:6
    truth = run([SBend(; kw..., L=k/3,
                       fringe_out=(k == 6 ? HardEdge(cylindrical_dipole=false) : nothing))], v1)
    @test maximum(maximum(abs.(x - y)) for (x, y) in zip(branch[k], truth)) < 1e-15
    if isodd(k)
      @test isapprox(body[k][:, 1], cos(t)*branch[k][1][:, 1] + sin(t)*branch[k][1][:, 3]; atol=1e-17)
      @test isapprox(body[k][:, 3], cos(t)*branch[k][1][:, 3] - sin(t)*branch[k][1][:, 1]; atol=1e-17)
    else
      @test body[k] == branch[k][1]
    end
  end
end
