@testset "Symplectic" begin
  @testset "Kernels" begin
    function multipole_args(::Type{T}) where {T}
      ms = SA[1, 6]
      Kn0L = T(0.1)
      Ks0L = T(0)
      Kn5L = T(1000)
      Ks5L = T(0)
      knl = SA[Kn0L, Kn5L]
      ksl = SA[Ks0L, Ks5L]
      return ms, knl, ksl, -1
    end
    
    function mk_args(::Type{T}) where {T}
      L = T(2)
      k1 = T(0.1) 
      tilt = T(pi/4)
      mm = SA[2]
      kn = SA[k1*cos(-2*tilt)]
      ks = SA[k1*sin(-2*tilt)]
      a = T(0.00115965218046)
      p0c = T(10e6)
      mc2 = T(massof(Species("electron")))
      tilde_m = mc2/p0c
      gamsqr_0 = 1 + 1/tilde_m^2
      beta_0 = 1/sqrt(1 + tilde_m^2)
      return T(0), nothing, beta_0, gamsqr_0, tilde_m, a, kn[1], ks[1], mm, kn, ks, L
    end

    function dk_args(::Type{T}) where {T}
      L = T(2)
      mm = SA[3, 5]
      Kn2 = T(10)
      Ks2 = T(0)
      Kn4 = T(100)
      Ks4 = T(0)
      kn = SA[Kn2, Kn4]
      ks = SA[Ks2, Ks4]
      a = T(0.00115965218046)
      p0c = T(10e6)
      mc2 = T(massof(Species("electron")))
      tilde_m = mc2/p0c
      gamsqr_0 = 1 + 1/tilde_m^2
      beta_0 = 1/sqrt(1 + tilde_m^2)
      return T(0), nothing, beta_0, gamsqr_0, tilde_m, a, mm, kn, ks, L
    end

    function bk_straight_args(::Type{T}) where {T}
      L = T(2)
      mm = SA[1, 2]
      Kn0 = T(0.1)
      Ks0 = T(0)
      Kn1 = T(0.1)
      Ks1 = T(0)
      kn = SA[Kn0, Kn1]
      ks = SA[Ks0, Ks1]
      w = w_inv = SA[1.0 0.0 0.0 0.0]
      a = T(0.00115965218046)
      p0c = T(10e6)
      mc2 = T(massof(Species("electron")))
      tilde_m = mc2/p0c
      beta_0 = 1/sqrt(1 + tilde_m^2)
      params = (nothing, tilde_m, beta_0, a, T(0), w, w_inv, Kn0, mm, kn, ks)
      ker = BeamTracking.bkb_multipole!
      n_steps = 10
      ds_step = T(0.2)
      return ker, params, nothing, ds_step, n_steps, Val{false}(), L
    end

    function integrator_args(::Type{T}) where {T}
      L = T(2)
      mm = SA[3, 5]
      Kn2 = T(10)
      Ks2 = T(0)
      Kn4 = T(100)
      Ks4 = T(0)
      kn = SA[Kn2, Kn4]
      ks = SA[Ks2, Ks4]
      a = T(0.00115965218046)
      p0c = T(10e6)
      mc2 = T(massof(Species("electron")))
      tilde_m = mc2/p0c
      gamsqr_0 = 1 + 1/tilde_m^2
      beta_0 = 1/sqrt(1 + tilde_m^2)
      params = (nothing, beta_0, gamsqr_0, tilde_m, a, mm, kn, ks)
      ker = BeamTracking.dkd_multipole!
      n_steps = 1
      ds_step = T(2)
      return ker, params, nothing, ds_step, n_steps, Val{false}(), L
    end
    
    # Scalar parameters
    test_map("bmad_maps/thin_dipole.jl", make_kernel_call(BeamTracking.multipole_kick!, multipole_args(Float64)); tol=1e-14, no_scalar_allocs=true)
    test_map("bmad_maps/skew_quad_mk.jl", make_kernel_call(BeamTracking.mkm_quadrupole!, mk_args(Float64)); tol=5e-10, no_scalar_allocs=true)
    test_map("bmad_maps/sex_dec.jl", make_kernel_call(BeamTracking.dkd_multipole!, dk_args(Float64)); tol=5e-10, no_scalar_allocs=true)
    test_map("bmad_maps/sex_dec.jl", make_kernel_call(BeamTracking.order_two_integrator!, integrator_args(Float64)); tol=5e-10, no_scalar_allocs=true)
    test_map("bmad_maps/order_four.jl", make_kernel_call(BeamTracking.order_four_integrator!, integrator_args(Float64)); tol=5e-10, no_scalar_allocs=true)
    test_map("bmad_maps/order_six.jl", make_kernel_call(BeamTracking.order_six_integrator!, integrator_args(Float64)); tol=5e-9, no_scalar_allocs=true)
    test_map("bmad_maps/order_eight.jl", make_kernel_call(BeamTracking.order_eight_integrator!, integrator_args(Float64)); tol=5e-9, no_scalar_allocs=true)
    test_map("bmad_maps/straight_dipole_bk.jl", make_kernel_call(BeamTracking.order_six_integrator!, bk_straight_args(Float64)); tol=2e-6, no_scalar_allocs=true)

    # GTPSA parameters
    test_map("bmad_maps/thin_dipole.jl", make_kernel_call(BeamTracking.multipole_kick!, multipole_args(TPS64{D10})); tol=1e-14)
    test_map("bmad_maps/skew_quad_mk.jl", make_kernel_call(BeamTracking.mkm_quadrupole!, mk_args(TPS64{D10})); tol=5e-10)
    test_map("bmad_maps/sex_dec.jl", make_kernel_call(BeamTracking.dkd_multipole!, dk_args(TPS64{D10})); tol=5e-10)
    test_map("bmad_maps/sex_dec.jl", make_kernel_call(BeamTracking.order_two_integrator!, integrator_args(TPS64{D10})); tol=5e-10)
    test_map("bmad_maps/order_four.jl", make_kernel_call(BeamTracking.order_four_integrator!, integrator_args(TPS64{D10})); tol=5e-10)
    test_map("bmad_maps/order_six.jl", make_kernel_call(BeamTracking.order_six_integrator!, integrator_args(TPS64{D10})); tol=5e-9)
    test_map("bmad_maps/order_eight.jl", make_kernel_call(BeamTracking.order_eight_integrator!, integrator_args(TPS64{D10})); tol=5e-9)
    test_map("bmad_maps/straight_dipole_bk.jl", make_kernel_call(BeamTracking.order_six_integrator!, bk_straight_args(TPS64{D10})); tol=2e-6)
  end

  @testset "Multipole field and edge against exact sums" begin
    # normalized_field divides once per run of steps between two orders: by + i*bx is
    # sum_j (knl[j] + i*ksl[j])*z^(ms[j]-1)/(ms[j]-1)!, z = x + i*y, summed here in BigFloat
    # (orders 0 and `excluding` have no term); every term ~1e-3 at z, so a wrong factorial shows
    function field_exact(ms, knl, ksl, x, y, excluding)
      z = Complex{BigFloat}(x, y)
      term(j) = Complex{BigFloat}(knl[j], ksl[j])*z^(ms[j] - 1)/factorial(big(ms[j] - 1))
      js = filter(j -> ms[j] >= 1, eachindex(ms))
      w = sum((term(j) for j in js if ms[j] != excluding); init=zero(z))
      return imag(w), real(w), sum(j -> abs(term(j)), js)
    end
    for (ms, excluding) in (((3,), -1), ((4,), -1), ((2, 5, 9), -1), ((2, 5, 9), 5),
                            ((1, 2, 3, 4), 1), ((0, 3, 6), -1), ((22,), -1), ((1, 4, 22), -1)),
        T in (Float64, Float32)
      T == Float32 && maximum(ms) > 9 && continue # beyond the range of Float32
      x, y = T(3e-3), T(-2e-3)
      c = [(-1)^j*prod(1.0:ms[j]-1)/4e-3^(ms[j]-1)*1e-3 for j in eachindex(ms)]
      knl, ksl = SVector{length(ms)}(T.(c)), SVector{length(ms)}(T.(-0.7 .* reverse(c)))
      bx, by = BeamTracking.normalized_field(SVector(ms), knl, ksl, x, y, excluding)
      rx, ry, scale = field_exact(ms, knl, ksl, x, y, excluding)
      @test abs(bx - rx) < 32*eps(T)*scale && abs(by - ry) < 32*eps(T)*scale
    end
    # When every step of each run but its last (m = ms[j], or 1 at the end) divides by a power of two
    # (orders up to 3, consecutive orders, (3, 5): f = 12), the field is bitwise that of a
    # division at every step
    function field_steps(ms, knl, ksl, x, y)
      by, bx = knl[end], ksl[end]
      for m in ms[end]-1:-1:1
        by, bx = (by*x - bx*y)/m, (by*y + bx*x)/m
        j = findfirst(==(m), ms)
        isnothing(j) || (by += knl[j]; bx += ksl[j])
      end
      return bx, by
    end
    for ms in ((3,), (2, 3), (1, 2, 3), (2, 3, 4, 5), (3, 5)), T in (Float64, Float32), k in 1:20
      x, y = T(1e-3*k*sin(k)), T(-1e-3*k*cos(3k))
      s = factorial.(ms .- 1) ./ (1e-3*k) .^ (ms .- 1) # terms of similar size
      knl = SVector{length(ms)}(T.(s .* cos.(k .* ms)))
      ksl = SVector{length(ms)}(T.(s .* sin.(k .* ms)))
      @test BeamTracking.normalized_field(SVector(ms), knl, ksl, x, y, -1) ===
            field_steps(ms, knl, ksl, x, y)
    end
    # The multipole edge of order n (multipole_edge!, dividing by n! once) against the
    # transformation it implements: x -> x + Re[u*(x - i*a*y)], y -> y + Re[u*(y + i*a*x)],
    # u = (Kn + i*Ks)*z^(n+1)/(n!*4*(n+2)*rel_p), a = (n+3)/(n+1)
    for n in (3, 5), T in (Float64, Float32)
      x, px, y, py, dp = T(3e-3), T(1e-4), T(-2e-3), T(-2e-4), T(1e-3)
      kn, ks = T(2e-2*factorial(n)/4e-3^n), T(-1e-2*factorial(n)/4e-3^n)
      c = Coords([STATE_ALIVE], [x px y py T(0) dp], nothing, nothing, ())
      BeamTracking.multipole_edge!(1, c, 1 + dp, 1, false, nothing, nothing, SA[n + 1], SA[kn],
                                   SA[ks], n, nothing)
      z = Complex{BigFloat}(x, y)
      u = Complex{BigFloat}(kn, ks)*z^(n + 1)/(factorial(big(n))*4*(n + 2)*big(1 + dp))
      a = big(n + 3)/(n + 1)
      @test abs(c.v[1, 1] - x - real(u*(x - im*a*y))) < 4*eps(x)
      @test abs(c.v[1, 3] - y - real(u*(y + im*a*x))) < 4*eps(x)
    end
  end
end