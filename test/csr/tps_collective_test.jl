# Number types of the kick's inputs: Dual and TPS coordinates, charges,
# geometry and scalars give the Float64 kick bitwise (they are
# scalarized at the entry points, csr_binned_kick, CSRGeometry,
# csr_kick_point). The kick on Dual and TPS bunches in tracking:
# track_cases_test.jl.

@testset "Number types (Dual, TPS)" begin
  electron = Species("electron")
  L3 = [0.2, 0.3, 0.2]
  g3 = [0.0, 1.5, 0.0]
  c3 = zeros(4, 6)
  c3[:, 1] = [0.0, 4e-4, 1.1e-3, 2e-3]
  c3[:, 2] = [2e-3, 1.5e-3, 3e-3, 3e-3]
  c3[:, 6] = [0.0, 1e-3, -2e-3, 0.0]
  n = 400
  z, q, alive = kernel_test_bunch(1e-3, 1e-9, n)
  geom0 = CSRGeometry(L3, g3, c3)
  ds0 = L3[2] / 3
  p = CSRSettings(n_bin = 40)
  pzb = 1e-4 .* sin.(1:n)
  function kick(zv, qv, gv, ds, s, gamma; kw...)
    pz = copy(pzb)
    csr_kick!(pz, zv, qv, alive, gv, 2, ds, s, gamma, electron, p;
              kw...)
    return pz
  end
  bits(x) = reinterpret(UInt64, Float64.(x))

  @testset "Zero-length element: L_chord == 0" begin
    L = [0.3, 0.0, 0.3]
    g64 = [1.0, 0.0, 1.0]
    c64 = zeros(4, 6)
    # rows 2 and 3 equal: element 2's chord is exactly zero
    c64[:, 1] .= [1e-4, 2e-4, 2e-4, 3e-4]
    g0 = CSRGeometry(L, g64, c64)
    @test g0.ele[2].L_chord == 0
  end

  @testset "Dual and TPS coordinates, charges and geometry" begin
    D = ForwardDiff.Dual
    v1 = @vars(Descriptor(2, 1))
    wraps = (
      dual = x -> D{:a}(x, 1.0, 0.5),
      nested = x -> D{:b}(D{:a}(x, 1.0), D{:a}(0.25, 0.5)),
      tps = x -> x + 0.1 * v1[1] + 0.2 * v1[2])
    ref = kick(z, q, geom0, ds0, 0.17, 200.0)
    @test ref != pzb
    for w in wraps, which in (:z, :q, :geom, :all)
      on(k) = which in (k, :all)
      gv = on(:geom) ? CSRGeometry(w.(L3), w.(g3), c3) : geom0
      r = kick(on(:z) ? w.(z) : z, on(:q) ? w.(q) : q, gv, ds0, 0.17,
               200.0)
      @test bits(r) == bits(ref)
    end
  end

  @testset "Dual scalars, centroid and reference exits; inference" begin
    dd(x) = ForwardDiff.Dual{:a}(x, 1.0)
    ref = kick(z, q, geom0, ds0, 0.17, 200.0; kick_factor = 0.5)
    @test kick(z, q, geom0, dd(ds0), dd(0.17), dd(200.0);
               kick_factor = dd(0.5)) == ref
    re = CSR.planar_survey(L3, g3)
    reD = [(; r = dd.(f.r), theta = dd(f.theta), s = dd(f.s))
           for f in re]
    gc = CSRGeometry(L3, g3, dd.(c3))
    g4 = CSRGeometry(L3, g3, reD, dd.(c3))
    for gv in (gc, g4)
      @test kick(z, q, gv, ds0, 0.17, 200.0; kick_factor = 0.5) == ref
    end
    # (the diagnostics of the kick, as tracking passes them on)
    sr(a...; kw...) = CSR.csr_step_result(CSR.csr_binned_kick(a...;
                                                              kw...))
    @inferred sr(z, q, alive, geom0, 2, dd(ds0), dd(0.17), dd(200.0),
                 electron, p; kick_factor = dd(0.5))
    @inferred CSRGeometry(dd.(L3), dd.(g3), dd.(c3))
    @inferred CSRGeometry(L3, g3, reD, dd.(c3))
    @inferred CSR.csr_kick_point(gc, 2, dd(0.17), dd(200.0);
                                 kick_factor = dd(0.5))
  end
end
