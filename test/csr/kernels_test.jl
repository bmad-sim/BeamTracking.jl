# Kernels and tables: the wake table does not depend on how the lags
# are split into blocks, sources upstream of the lattice, Fortran
# nint, element types of the particles, isbits work structs.

# Gaussian bunch on a jittered grid (deterministic), so that particles
# do not sit on bin-aligned positions.
function kernel_test_bunch(sigma, Q, n)
  z = collect(range(-6sigma, 6sigma;
                    length = n)) .+ 0.37 * (12sigma / n) .* sin.(1:n)
  w = gaussian.(z, sigma) .* (1 .+ 0.2 .* cos.(3 .* (1:n)))
  alive = fill(true, n)
  alive[3:97:end] .= false
  return z, Q .* w ./ sum(w), alive
end

maxrel(a, b) = maximum(abs, a .- b) / maximum(abs, b)

@testset "Kernels and tables" begin
  electron = Species("electron")
  sigma = 1e-3; Q = 1e-9
  z, q, alive = kernel_test_bunch(sigma, Q, 5001)
  params = CSRSettings(n_bin = 120, particle_bin_span = 2)

  # off-axis centroid (c3 ≠ 0): drift-bend-drift
  L3 = [0.2, 0.3, 0.2]
  g3 = [0.0, 1.5, 0.0]
  c3 = zeros(4, 6)
  c3[:, 1] = [0.0, 4e-4, 1.1e-3, 2e-3]
  c3[:, 2] = [2e-3, 1.5e-3, 3e-3, 3e-3]
  rho = 10.0; L_ele = 0.1; n_ele = 80

  @testset "Wake table independent of the lag blocking" begin
    # One block = one warm-started walk over all lags (as Bmad); one
    # lag per block = every search starts in the kick element. The
    # drift after a reverse bend has forward-cone peaks in its bins:
    # with the peak search sampling only the part of an element inside
    # a block's lag range, its tables differed by 5e-5.
    for (L, g, cen, ix, s_kick) in ((circle_lattice(rho, L_ele,
        n_ele)..., n_ele, 0.05), (L3, g3, c3, 3, 0.0),
        ([0.1, 0.3, 0.2, 0.2, 0.2], [0.0, 1.0, 0.0, -0.5, 0.0],
         zeros(6, 6), 5, 0.1))
      geom = CSRGeometry(L, g, cen)
      kp = CSR.csr_kick_point(geom, ix, s_kick, 200.0)
      dz = 12sigma / 100
      tables = [CSR.csr_wake_table(geom, kp, dz, 120; n_block)
                for n_block in (1, 7, 120)]
      @test tables[2] == tables[1]
      @test tables[3] == tables[1]
      tables = [CSR.csr_wake_table(geom, kp, dz, 120; n_block,
          all_bin_quadrature = true) for n_block in (1, 7, 120)]
      @test tables[2] == tables[1]
      @test tables[3] == tables[1]
      # a table of lag 1 only
      one = CSR.csr_wake_table(geom, kp, dz, 1;
                               all_bin_quadrature = true)
      @test only.(one) == first.(tables[1])
    end
  end

  @testset "Sources upstream of the lattice are reached" begin
    geom = CSRGeometry([0.05, 0.05], [2.0, 2.0], zeros(3, 6))
    r = csr_kick!(zeros(length(z)), z, q, alive, geom, 1, 0.05, 0.03,
                  50.0, electron, params)
    @test any(<(0), r.s_source)
  end

  @testset "Fortran nint" begin
    for x in (0.5, -0.5, 1.5, 2.4999999999999996, -2.5,
              0.49999999999999994, 3.0, -0.0)
      @test CSR.nint(big(x)) == CSR.nint(x) ==
          round(Int, x, RoundNearestTiesAway)
    end
  end

  @testset "Generic element types" begin
    geom = CSRGeometry(L3, g3, c3)
    ds = L3[2] / 3
    pzr = zeros(length(z))
    ref = csr_kick!(pzr, z, q, alive, geom, 2, ds, 0.17, 200.0,
                    electron, params)

    # Float32 particles (Float32 grid and tables)
    z32, q32 = Float32.(z), Float32.(q)
    pz32 = zeros(Float32, length(z))
    r32 = csr_kick!(pz32, z32, q32, alive, geom, 2, ds, 0.17, 200.0,
                    electron, params)
    @test eltype(r32.charge_per_meter) == Float32
    @test maxrel(r32.kick_per_meter, ref.kick_per_meter) < 1e-3

    # BigFloat particles (deposit without atomics)
    zb, qb = big.(z), big.(q)
    pzb = zeros(BigFloat, length(z))
    rb = csr_kick!(pzb, zb, qb, alive, geom, 2, ds, 0.17, 200.0,
                   electron, params)
    @test eltype(rb.charge_per_meter) == BigFloat
    @test maxrel(rb.charge_per_meter, ref.charge_per_meter) < 1e-12
    @test maxrel(Float64.(pzb), pzr) < 1e-10
  end

  @testset "Work struct and geometry types are isbits (GPU-ready)" begin
    for T in (Float64, Float32)
      @test isbitstype(typeof(CSR.csr_kick1(T)))
      gT = CSRGeometry(T[0.2, 0.3, 0.2], T[0.0, 1.5, 0.0], zeros(T, 4, 6))
      @test isbitstype(typeof(CSR.csr_kick_point(gT, 2, T(0.1), T(200))))
      @test isbitstype(CSRElementInfo{T})
    end
    k = CSR.csr_kick1(Float64; ix_ele_source = 3, dz_particles = 1e-3)
    # updates keep the field types (L = 2 is stored as 2.0)
    k2 = convert(typeof(k), merge(k, (; L = 2, ix_ele_source = 1)))
    @test k2.L === 2.0 && k2.ix_ele_source == 1 && k2.dz_particles ==
        1e-3 && k.L == 0
  end
end
