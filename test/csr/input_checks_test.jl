# Input checks: γ > 1 at the kick point and in the kick coefficient
# (also Dual and TPS γ); equal input lengths and finite z of the live
# particles in the binning (a lost particle may have any z). Uses
# kernel_test_bunch (kernels_test.jl), included before this file.

@testset "Input checks" begin
  L3 = [0.2, 0.3, 0.2]
  c3 = zeros(4, 6)
  c3[:, 1] = [0.0, 4e-4, 1.1e-3, 2e-3]
  c3[:, 2] = [2e-3, 1.5e-3, 3e-3, 3e-3]
  c3[:, 6] = [0.0, 1e-3, -2e-3, 0.0]

  @testset "γ > 1" begin
    geom = CSRGeometry(L3, [0.0, 1.5, 0.0], c3)
    electron = Species("electron")
    for g in (1.0, NaN)
      @test_throws "gamma must be > 1" csr_kick_point(geom, 3, 0.1, g)
      @test_throws "gamma must be > 1" csr_kick_coef(electron, g,
          0.01)
      @test_throws "gamma must be > 1" csr_kick_coef(electron, g,
          0.01; bmad_compat = true)
    end
    # Dual gamma: the check uses the scalarized value
    @test_throws "gamma must be > 1" csr_kick_point(geom, 3, 0.1,
        ForwardDiff.Dual(1.0, 1.0))
    @test csr_kick_point(geom, 3, 0.1, 1.0001) isa NamedTuple
  end

  @testset "Binning inputs" begin
    geom = CSRGeometry(L3, [0.0, 1.5, 0.0], c3)
    z, q, alive = kernel_test_bunch(1e-3, 1e-9, 400)
    params = CSRSettings(n_bin = 40)
    e = Species("electron")
    @test_throws "equal lengths" csr_bin_particles(z, q[1:end-1],
        alive, params)
    z2 = copy(z)
    z2[findfirst(alive)] = NaN
    @test_throws "non-finite" csr_bin_particles(z2, q, alive, params)
    z2[findfirst(alive)] = Inf
    @test_throws "non-finite" csr_bin_particles(z2, q, alive, params)
    z3 = copy(z)
    a3 = copy(alive)
    z3[1] = NaN
    a3[1] = false
    @test csr_bin_particles(z3, q, a3, params) isa CSR.CSRBins
  end

  # Keep last: Descriptor(...) changes GTPSA.desc_current.
  @testset "TPS cases" begin
    d = Descriptor(1, 1)
    x = @vars(d)
    geom = CSRGeometry(L3, [0.0, 1.5, 0.0], c3)
    @test_throws "gamma must be > 1" csr_kick_point(geom, 3, 0.1,
        1.0 + x[1])
    @test csr_kick_point(geom, 3, 0.1, 200.0 + x[1]) isa NamedTuple
  end
end
