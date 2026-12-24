v1 = [ 
       0.0  0.0  6.0  0.0  0.0  0.0
       1.9  0.8  4.0  0.0  0.0  0.0
       2.1 -0.8  4.0  0.0  0.0  0.0
       0.0  0.0  4.0  0.0  0.0  0.0
       0.0  0.0  2.0  0.0  0.0  0.0
       1.5  0.0 -6.0  0.0  0.0  0.0
     ]

v2 = [ 
       1.9  0.0  4.9  0.0  0.0  0.0
       1.8  0.9  4.2  0.0  0.0  0.0
     ]

m_unit = [
        1.0 0.0 0.0 0.0 0.0 0.0
        0.0 1.0 0.0 0.0 0.0 0.0
        0.0 0.0 1.0 0.0 0.0 0.0
        0.0 0.0 0.0 1.0 0.0 0.0
        0.0 0.0 0.0 0.0 1.0 0.0
        0.0 0.0 0.0 0.0 0.0 1.0
     ]

@testset "ApertureKernel" begin
  bunch = Bunch(copy(v1))
  BeamTracking.launch!(bunch.coords, make_kernel_call(BeamTracking.track_aperture_rectangular!, (1.0, 2.0, 3.0, 5.0)))
  @test bunch.coords.state == [STATE_LOST_POS_Y, STATE_ALIVE, STATE_LOST_POS_X, STATE_LOST_NEG_X, STATE_LOST_NEG_Y, STATE_LOST_NEG_Y]

  bunch = Bunch(copy(v2))
  BeamTracking.launch!(bunch.coords, make_kernel_call(BeamTracking.track_aperture_elliptical!, (1.0, 2.0, 3.0, 5.0)))
  @test bunch.coords.state == [STATE_LOST_POS_Y, STATE_ALIVE]

  test_matrix(m_unit, make_kernel_call(BeamTracking.track_aperture_rectangular!, (1.0, 2.0, 3.0, 5.0)))
  test_matrix(m_unit, make_kernel_call(BeamTracking.track_aperture_elliptical!, (1.0, 2.0, 3.0, 5.0)))

  # Particles exactly on the aperture are not lost, whatever their derivatives (which Duals compare
  # when the values are equal)
  edge = [1.0 0.0 4.0 0.0 0.0 0.0
          2.0 0.0 4.0 0.0 0.0 0.0
          1.5 0.0 3.0 0.0 0.0 0.0
          1.5 0.0 5.0 0.0 0.0 0.0]
  for ker in (BeamTracking.track_aperture_rectangular!, BeamTracking.track_aperture_elliptical!), p in (0.0, 1.0, -1.0)
    d1 = ForwardDiff.Dual{:a}.(edge, p)
    d2 = ForwardDiff.Dual{:b}.(d1, ForwardDiff.Dual{:a}(p, 0.0))
    for v in (edge, d1, d2)
      bunch = Bunch(copy(v))
      BeamTracking.launch!(bunch.coords, make_kernel_call(ker, (1.0, 2.0, 3.0, 5.0)))
      @test all(==(STATE_ALIVE), bunch.coords.state)
    end
  end
end