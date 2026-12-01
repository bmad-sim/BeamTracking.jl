using .CSR: triangle_overlap

@testset "Binning" begin
  @testset "triangle_overlap" begin
    dz = 0.1
    for zp in (1.0, 1.05)
      @test sum(triangle_overlap(zp, 2dz, k * dz,
                                 (k + 1) *
                                 dz) for k in 0:40) ≈ 1 atol = 1e-14
      @test sum(triangle_overlap(zp, 3dz, k * dz,
                                 (k + 1) *
                                 dz) for k in 0:40) ≈ 1 atol = 1e-14
    end
    @test triangle_overlap(1.0, 0.2, 2.0, 3.0) == 0
  end

  @testset "csr_bin_particles" begin
    params = CSRSettings(n_bin = 30, particle_bin_span = 2)
    z, q, alive = gaussian_line_bunch(1e-3, 1e-9, 1001)
    alive[1:10] .= false
    bins = csr_bin_particles(z, q, alive, params)
    @test sum(bins.charge) ≈ sum(q[alive]) rtol = 1e-12
    @test sum(bins.n_particle) ≈ count(alive) rtol = 1e-12
    @test bins.charge[1] == 0
    @test bins.charge[end] == 0
    zl, zr = extrema(z[alive])
    @test bins.dz ≈ 1.0000001 * (zr - zl) / (30 - 2 - 3)
    @test (bins.z0_edge[1] + bins.z0_edge[end] + bins.dz) /
        2 ≈ (zl + zr) / 2
    @test bins.edge_dcharge_density_dz[1] == 0
    @test bins.edge_dcharge_density_dz[5] ≈ (bins.charge[5] -
        bins.charge[4]) / bins.dz^2

    @test_throws ErrorException csr_bin_particles(zeros(5), ones(5),
        fill(true, 5), params)
    @test_throws "no live particles" csr_bin_particles(z, q,
        fill(false, length(z)), params)

    # Float32 particles keep a Float32 grid (GPUs without Float64,
    # e.g. Metal)
    b32 = csr_bin_particles(Float32.(z), Float32.(q), alive, params)
    @test b32.dz isa Float32
    @test eltype(b32.z0_edge) == eltype(b32.charge) == Float32
    @test b32.z0_edge ≈ bins.z0_edge rtol = 1e-5
    @test sum(b32.charge) ≈ sum(q[alive]) rtol = 1e-5
  end

  @testset "CPU deposit: chunk order, independent of threads" begin
    # The bins equal a serial deposit of each chunk of DEPOSIT_CHUNK
    # particles, summed in chunk order: bitwise at any thread count
    # (the suite runs at -t 1 and -t 8). One chunk: the serial
    # deposit itself.
    C = CSR.DEPOSIT_CHUNK
    params = CSRSettings(n_bin = 50, particle_bin_span = 2)
    function serial(z, q, alive, b, ranges)
      ch, np = zero(b.charge), zero(b.n_particle)
      for r in ranges
        c, p, o = zero(ch), zero(np), zeros(Int32, 1)
        for i in r
          alive[i] && CSR.deposit_particle!(CSR.PlainAdd(), c, p, o,
              z[i], q[i], b.z0_edge[1], b.dz, 2 * b.dz, 2)
        end
        ch .+= c
        np .+= p
      end
      return ch, np
    end
    for n in (C - 1, 3C + 17)
      z, q, alive = gaussian_line_bunch(1e-3, 1e-9, n)
      # (shuffled, so that every chunk spans the bunch)
      perm = sortperm(sin.(1:n))
      z, q = z[perm] .+ 1e-6 .* sin.(1:n), q[perm]
      alive[2:7:n] .= false
      b = csr_bin_particles(z, q, alive, params)
      chunks = [(c - 1) * C + 1:min(c * C, n) for c in 1:cld(n, C)]
      ch, np = serial(z, q, alive, b, chunks)
      @test b.charge == ch && b.n_particle == np
      # Negative control: one serial pass over all particles sums in
      # another order (several chunks only)
      ch1, _ = serial(z, q, alive, b, [1:n])
      @test (b.charge == ch1) == (n < C)
      @test b.charge ≈ ch1 rtol = 1e-13
    end
  end

  @testset "CSRSettings" begin
    @test_throws ErrorException CSRSettings(n_bin = 5,
        particle_bin_span = 2)
    @test CSRSettings(n_bin = 6, particle_bin_span = 2).n_bin == 6
  end
end
