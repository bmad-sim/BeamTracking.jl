using BeamTracking, Test

vb1 = [0.1, 0.02, 0.3, 0.04, 0.5, 1.0]
#vb1 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

vb_enter = [0.468708701219246 -0.4107542862969568 -0.020974284442189777 -0.012491528016560245 0.3122804736708073 1.0]
vb_exit = [0.2844630476007121 0.4561941199192202 0.6505229270974507 0.12545318931731098 0.6649315742931098 1.0]

mb1 = [0.7795026833308324 0.19782649363730898 0.6677967519481864 0.16947714578196643 0.0 0.0
       0.0 0.7420536588862164 0.0 0.6312806710917351 0.0 -0.22547967012470824
      -0.6480433147492329 -0.16446400945553863 0.761757701205682 0.19332307412568508 0.0 0.0
       0.0 -0.6505231550546304 0.0 0.7593396395753476 0.0 -0.014931058480573176
       0.16608603526829568 0.04215023078413794 0.16194844012435772 0.04110016905000967 1.0 0.0
       0.0 0.0 0.0 0.0 0.0 1.0]

mb2 = [0.7910911969373638 -0.11822479832460202 -0.6571488189550684 0.09820775011906083 0.0 0.0
       0.0 0.7418420300649371 0.0 -0.6286784493570435 0.0 0.23331054357477307
       0.6470958680569295 -0.09670538465588693 0.7635746268969941 -0.11411257844881306 0.0 0.0
       0.0 0.6384452766450651 0.0 0.7685754330096183 0.0 0.04098087973291845
      -0.21108847511918374 0.031546163699239335 0.12202778820795342 -0.01823646971010954 1.0 0.0
       0.0 0.0 0.0 0.0 0.0 1.0]


vs1 = [0.1  0.02  0.3  0.04   0.5  0.3
      0.5  0.06  0.6  0.07  -0.4 -0.1]

vs_enter = [-0.3165959808234934 0.04754745605909551 -0.18236536347877394 0.05158049064876938 -0.09246402200390502 0.3
            0.12459790840631677 0.08022476563661293 0.1335585205366428 0.0765632835356387 -1.0072270672604062 -0.1]

vs_exit = [0.4642308021396079 -0.007202272574320878 0.7750188504234871 0.027587793397562316 1.1046174611916189 0.3
          0.8241548285801633 0.039944172668196574 1.0565996679665617 0.06281213996499757 0.21752162316101464 -0.1]


ms1 = [
  0.9997499770794925 0.5866010204862417 0.030196943370503864 0.01771798769973302 0.0 0.0
  0.0 0.9993441318056852 0.0 0.029994000439983615 0.0 0.020289557983054828; 
 -0.03000150030254883 -0.017603311925051535 0.9995940132331024 0.5865095090548349 0.0 0.0
  0.0 -0.03018939465051038 0.0 0.9995000566637778 0.0 0.009393464735686361
 -0.020002667093402426 -0.011736519328275472 -0.010002333746735214 -0.005868846529228098 1.0 0.0
  0.0 0.0 0.0 0.0 0.0 1.0]

ms2 = [
  0.9997499770794925 -0.5996250016312417 -0.030001500302548834 0.01799414861744492 0.0 0.0
  0.0 0.9993441318056852 0.0 -0.030189394650510383 0.0 -0.019997666768331163
  0.030196943370503868 -0.01811137047553758 0.9995940132331024 -0.599531458421649 0.0 0.0
  0.0 0.02999400043998362 0.0 0.9995000566637778 0.0 -0.009999833334166661
  0.020294631294188712 -0.012172211654790323 0.009395813528561451 -0.00563537367497487 1.0 0.0
  0.0 0.0 0.0 0.0 0.0 1.0]

# track_alignment_straight! args: (x_off, y_off, z_off, x_rot, y_rot, tilt, ele_orient, L)
# track_alignment_bend! args: (x_off, y_off, z_off, x_rot, y_rot, tilt, g_ref, tilt_ref, ele_orient, L)

@testset "AlignmentKernel" begin
  # bend tests
  mid_r, q_mis, q_roll, st, ct = BeamTracking.coord_alignment_bend_mid(0.1, 0.2, 0.3, -0.1, 0.2,
                                                                        0.3, 0.15, 0.4, 3.0)
  bunch = Bunch(copy(vb1))
  BeamTracking.launch!(bunch.coords, make_kernel_call(BeamTracking.track_coord_bend_transform_at_s!,
    (mid_r, q_mis, q_roll, st, ct, 0.15, 3.0, 0, Val{true}())))
  @test bunch.coords.v ≈ vb_enter
  test_matrix(mb1, make_kernel_call(BeamTracking.track_coord_bend_transform_at_s!,
    (mid_r, q_mis, q_roll, st, ct, 0.15, 3.0, 0, Val{true}())))

  mid_r, q_mis, q_roll, st, ct = BeamTracking.coord_alignment_bend_mid(0.1, 0.2, 0.3, -0.1, 0.2,
                                                                        0.3, 0.15, 0.4, 3.0)
  bunch = Bunch(copy(vb1))
  BeamTracking.launch!(bunch.coords, make_kernel_call(BeamTracking.track_coord_bend_transform_at_s!,
    (mid_r, q_mis, q_roll, st, ct, 0.15, 3.0, 3.0, Val{false}())))
  @test bunch.coords.v ≈ vb_exit
  test_matrix(mb2, make_kernel_call(BeamTracking.track_coord_bend_transform_at_s!,
    (mid_r, q_mis, q_roll, st, ct, 0.15, 3.0, 3.0, Val{false}())))

  # Straight tests

  bunch = Bunch(copy(vs1))
  BeamTracking.launch!(bunch.coords, make_kernel_call(BeamTracking.track_alignment_straight_at_s!,
                                                      (0.4, 0.5, 0.6, 0.01, -0.02, 0.03, +1, 2.0, 0, Val{true}())))
  @test bunch.coords.v ≈ vs_enter

  bunch = Bunch(copy(vs1))
  BeamTracking.launch!(bunch.coords, make_kernel_call(BeamTracking.track_alignment_straight_at_s!,
                                                      (0.4, 0.5, 0.6, 0.01, -0.02, 0.03, +1, 3.0, 3.0, Val{false}())))
  @test bunch.coords.v ≈ vs_exit

  test_matrix(ms1, make_kernel_call(BeamTracking.track_alignment_straight_at_s!, 
                                                      (0.4, 0.5, 0.6, 0.01, -0.02, 0.03, +1, 2.0, 0, Val{true}())))
  test_matrix(ms2, make_kernel_call(BeamTracking.track_alignment_straight_at_s!, 
                                                      (0.4, 0.5, 0.6, 0.01, -0.02, 0.03, +1, 3.0, 3.0, Val{false}())))
end


@testset "Bend alignment in Float32" begin
  # The alignment transform at a face or slice end of a bend sums terms of the size of L and of
  # the arc angle that cancel to the misalignment; evaluated as such, Float32 lost up to 500 eps
  # here. Float32 vs Float64, with the s-independent part computed in Float64 and lowered to
  # Float32 as in the Beamlines extension.
  v64 = [1e-3 -2e-3 5e-4 1e-3 -1e-3 1e-2]
  for tilt_ref in (0.0, 0.3), L in (4.0, -2.0), (s, in) in ((0.0, true), (L, false), (L/3, true))
    mid = BeamTracking.coord_alignment_bend_mid(1e-3, -7e-4, 5e-4, 1e-4, -2e-4, 1e-3, 0.01,
                                                tilt_ref, L)
    b64 = Bunch(copy(v64))
    BeamTracking.launch!(b64.coords, make_kernel_call(BeamTracking.track_coord_bend_transform_at_s!,
      (mid..., 0.01, L, s, Val{in}())))
    b32 = Bunch(Float32.(v64))
    BeamTracking.launch!(b32.coords, make_kernel_call(BeamTracking.track_coord_bend_transform_at_s!,
      (map(x -> Float32.(x), mid)..., 0.01f0, Float32(L), Float32(s), Val{in}())))
    for j in 1:6
      @test abs(b32.coords.v[j] - b64.coords.v[j]) <= 4*eps(Float32)*max(abs(b64.coords.v[j]), 1e-3)
    end
  end
end
