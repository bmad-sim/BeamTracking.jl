# CSR during tracking: track!(bunch, bl; csr) and prepare(bunch, bl;
# csr) (the kick in the kernel chain, csr_bl.jl). Ported in part from
# CSR.jl's effect_test.jl; more cases in track_cases_test.jl.

const TR_E = Species("electron")

# p_over_q_ref for electrons with Lorentz factor gamma
tr_pq(gamma) = Beamlines.E_to_R(TR_E, gamma * massof(TR_E))

# Line bunch: n particles on a z grid over ±6σ, Gaussian weights for a
# total charge Q [C], all at x (and px = 0)
function tr_line_bunch(sigma, Q, n, pq; x = 0.0, species = TR_E)
  z, w, _ = gaussian_line_bunch(sigma, Q / E_CHARGE, n)
  v = zeros(n, 6)
  v[:, 1] .= x
  v[:, 5] .= z
  return Bunch(v, nothing, w; species, p_over_q_ref = pq)
end

tr_beamline(line, pq) =
  Beamline(line; p_over_q_ref = pq, species_ref = TR_E)

# Lorentz factor as csr_table computes it
tr_gamma(b) = Beamlines.R_to_E(TR_E, b.p_over_q_ref) / massof(TR_E)

# Per element: the kick at its entrance (csr_kick!, γ of the bunch
# there unless gamma_of is given), then track! of the element; with
# late = true the kick after the element (a negative control)
function tr_manual(mk, pq, bunch; params, species = TR_E,
                   gamma_of = (b, bl) -> tr_gamma(b), late = false,
                   kw...)
  bl = tr_beamline(mk(), pq)
  st = CSR.csr_setup(params, bunch, bl; kw...)
  v = bunch.coords.v
  n = size(v, 1)
  kick!(ix) = csr_kick!(view(v, :, 6), view(v, :, 5), st.q, trues(n),
                        st.geom, ix, bl.line[ix].L, 0.0,
                        gamma_of(bunch, bl), species, params)
  bunch.s = 0.0
  bunch.step = 0
  for (ix, ele) in enumerate(bl.line)
    ix >= st.first_bend && !late && kick!(ix)
    track!(bunch, ele; notify = false, kw...)
    ix >= st.first_bend && late && kick!(ix)
  end
  return bunch
end

@testset "CSR tracking" begin
  @testset "Kicked slices" begin
    pq = tr_pq(100)
    mk() = [Drift(L = 0.2, n_slices = 2),
            SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0, n_slices = 3),
            Marker(),
            Quadrupole(L = 0.2, Kn1 = 2.0),
            SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0),
            Drift(L = 0.4, n_slices = 2)]
    calls = Tuple{Int,Int,Float64}[]
    diagnostics = (ix, k, s0, r) -> push!(calls, (ix, k, s0))
    b = tr_line_bunch(1e-3, 1e-9, 201, pq)
    track!(b, tr_beamline(mk(), pq); notify = false,
           csr = CSRSettings(; n_bin = 40, diagnostics))
    # Nothing before the first bend or in zero-length elements; one
    # kick per slice entrance from the first bend on
    @test calls == [(2, 1, 0.0), (2, 2, 0.3/3), (2, 3, 2*(0.3/3)),
                    (4, 1, 0.0), (5, 1, 0.0),
                    (6, 1, 0.0), (6, 2, 0.4/2)]

    # on restricts the kicked elements
    empty!(calls)
    b = tr_line_bunch(1e-3, 1e-9, 201, pq)
    on = ele -> ele.kind == "SBend"
    track!(b, tr_beamline(mk(), pq); notify = false,
           csr = CSRSettings(; n_bin = 40, on, diagnostics))
    @test [c[1:2] for c in calls] == [(2, 1), (2, 2), (2, 3), (5, 1)]

    # No kick anywhere: identical to track! and prepare without csr
    b1 = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    b2 = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    b3 = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    b4 = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    off = CSRSettings(; n_bin = 40, on = ele -> false)
    track!(b1, tr_beamline(mk(), pq); notify = false)
    track!(b2, tr_beamline(mk(), pq); notify = false, csr = off)
    track!(b3, CSR.prepare(b3, tr_beamline(mk(), pq); notify = false))
    track!(b4, CSR.prepare(b4, tr_beamline(mk(), pq); notify = false,
                           csr = off))
    @test b1.coords.v == b2.coords.v == b3.coords.v == b4.coords.v
    @test b1.t_ref == b2.t_ref == b3.t_ref == b4.t_ref
    # ... and the kicks change the result (b0 starts as b)
    b0 = tr_line_bunch(1e-3, 1e-9, 201, pq)
    track!(b0, tr_beamline(mk(), pq); notify = false)
    @test b.coords.v != b0.coords.v
  end

  @testset "The kicks equal csr_kick! before each element" begin
    # Per element: the kick at its entrance (csr_kick!, with γ of the
    # bunch there), then track! of the element
    pq = tr_pq(100)
    mk() = [Drift(L = 0.1),
            SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0),
            Drift(L = 0.4),
            SBend(L = 0.2, g_ref = -0.5, Kn0 = -0.5)]
    params = CSRSettings(; n_bin = 40)
    b = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    track!(b, tr_beamline(mk(), pq); notify = false, csr = params)

    @test CSR.csr_setup(params, tr_line_bunch(1e-3, 1e-9, 201, pq),
                        tr_beamline(mk(), pq)).first_bend == 2
    manual(late) = tr_manual(mk, pq,
                             tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4);
                             params, late)
    h = manual(false)
    @test b.coords.v == h.coords.v
    @test b.t_ref == h.t_ref
    @test b.coords.v != manual(true).coords.v

    # The kernel alone, with explicit SIMD (the table read by gathers)
    # and the scalar loop: bitwise equal to the interpolation written
    # out (Bmad's cell: truncation toward zero); lost particles are
    # not kicked
    n = 203
    zb = collect(range(-5e-3, 5e-3; length = n)) .+ 1e-6 .* sin.(1:n)
    bins = csr_bin_particles(zb, fill(1e-12, n), trues(n), params)
    zc, dz = CSR.bin_centers(bins), bins.dz
    kick = 1e-5 .* cos.(1:length(zc))
    alive = trues(n)
    alive[[3, 50, 117]] .= false
    pz0 = 1e-4 .* sin.(1:n)
    pz_ref = copy(pz0)
    for i in findall(alive)
      i0 = trunc(Int, (zb[i] - zc[1]) / dz) + 1
      r1 = (zb[i] - zc[i0]) / dz
      pz_ref[i] += (1 - r1) * kick[i0] + r1 * kick[i0+1]
    end
    kc = make_kernel_call(CSR.csr_pz_kick!,
                          ((zc, kick, dz),))
    for use_explicit_SIMD in (true, false)
      v = zeros(n, 6)
      v[:, 5] = zb
      v[:, 6] = pz0
      bk = Bunch(v)
      bk.coords.state[.!alive] .= STATE_LOST
      BeamTracking.launch!(bk.coords, kc; use_explicit_SIMD)
      @test bk.coords.v[:, 6] == pz_ref
    end
  end

  @testset "Prepared equals track!" begin
    # Three calls (e.g. turns) with a fixed centroid start, so that
    # the setup of each track! call equals that of prepare
    pq = tr_pq(100)
    mk() = [Drift(L = 0.1),
            SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0, n_slices = 2),
            Quadrupole(L = 0.2, Kn1 = 1.0),
            SBend(L = 0.2, g_ref = -0.5, Kn0 = -0.5)]
    rec = []
    params = CSRSettings(; n_bin = 40, centroid_start = zeros(6),
                         record = rec)
    b = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    for _ in 1:3
      track!(b, tr_beamline(mk(), pq); notify = false, csr = params)
    end
    @test length(rec) == 4        # emptied at each track! call
    p = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    chains = CSR.prepare(p, tr_beamline(mk(), pq); notify = false,
                         csr = params)
    @test isempty(rec)            # emptied at prepare
    for n in 1:3
      track!(p, chains)
      @test length(rec) == 4n     # appended by each prepared call
    end
    @test p.coords.v == b.coords.v
    @test p.t_ref == b.t_ref
    @test p.s == b.s

    # Negative control: the tables of the first call at every call
    # (as if they were computed when preparing)
    first_call = rec[1:4]
    stale = CSRSettings(; n_bin = 40, centroid_start = zeros(6),
                        replay = first_call)
    q = tr_line_bunch(1e-3, 1e-9, 201, pq; x = 1e-4)
    for _ in 1:3
      track!(q, tr_beamline(mk(), pq); notify = false, csr = stale)
    end
    @test q.coords.v != b.coords.v

    # A prepared chain run on bunches of other charges and size: the
    # charges of the call (the centroid start is fixed). Control: the
    # charges of prepare
    for (Q, n) in ((2e-9, 201), (2e-9, 101))
      r = tr_line_bunch(1e-3, Q, n, pq; x = 1e-4)
      rb = tr_line_bunch(1e-3, Q, n, pq; x = 1e-4)
      r1 = tr_line_bunch(1e-3, 1e-9, n, pq; x = 1e-4)
      track!(r, chains)
      track!(rb, tr_beamline(mk(), pq); notify = false, csr = params)
      track!(r1, tr_beamline(mk(), pq); notify = false, csr = params)
      @test r.coords.v == rb.coords.v
      @test r.coords.v != r1.coords.v
    end
  end

  @testset "Record and replay" begin
    pq = tr_pq(100)
    mk(n = 3) = [SBend(L = 0.3, g_ref = 1.0, Kn0 = 1.0, n_slices = n),
                 Drift(L = 0.4, n_slices = 2)]
    rec = []
    b = tr_line_bunch(1e-3, 1e-9, 201, pq)
    track!(b, tr_beamline(mk(), pq); notify = false,
           csr = CSRSettings(; n_bin = 40, record = rec))
    @test [(p.ix, p.k) for p in rec] ==
          [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2)]

    replay = CSRSettings(; n_bin = 40, replay = rec)
    # Test particles at the bunch's positions get the bunch's kicks
    t = tr_line_bunch(1e-3, 1e-9, 201, pq)
    track!(t, tr_beamline(mk(), pq); notify = false, csr = replay)
    @test t.coords.v == b.coords.v
    # They do not contribute: a single test particle, same kicks
    t1 = Bunch(zeros(1, 6); species = TR_E, p_over_q_ref = pq)
    track!(t1, tr_beamline(mk(), pq); notify = false, csr = replay)
    @test t1.coords.v[1, :] ≈ b.coords.v[101, :] atol = 1e-15
    @test length(rec) == 5
    # No centroid is needed: test particles of zero weight, or none
    # live, are replayed (the bunch centroid would error)
    tw = Bunch(zeros(1, 6), nothing, [0.0]; species = TR_E,
               p_over_q_ref = pq)
    track!(tw, tr_beamline(mk(), pq); notify = false, csr = replay)
    @test tw.coords.v == t1.coords.v
    @test_throws "zero total weight" track!(Bunch(zeros(1, 6), nothing,
      [0.0]; species = TR_E, p_over_q_ref = pq), tr_beamline(mk(), pq);
      notify = false, csr = CSRSettings(; n_bin = 1 + 5))
    tl = Bunch(zeros(1, 6); species = TR_E, p_over_q_ref = pq)
    tl.coords.state[1] = BeamTracking.STATE_LOST
    track!(tl, tr_beamline(mk(), pq); notify = false, csr = replay)
    @test tl.coords.v == zeros(1, 6)

    # Dual test particles: values as Float64, the partials untouched
    # by the kick itself
    D = ForwardDiff.Dual{Nothing,Float64,1}
    vd = D.(zeros(1, 6))
    vd[1, 6] = ForwardDiff.Dual(0.0, 1.0)
    td = Bunch(vd; species = TR_E, p_over_q_ref = pq)
    track!(td, tr_beamline(mk(), pq); notify = false, csr = replay)
    @test ForwardDiff.value.(td.coords.v[1, :]) ≈ t1.coords.v[1, :] atol =
          1e-15
    tn = Bunch(vd; species = TR_E, p_over_q_ref = pq)
    track!(tn, tr_beamline(mk(), pq); notify = false)
    @test ForwardDiff.partials.(td.coords.v[1, :]) ==
          ForwardDiff.partials.(tn.coords.v[1, :])

    # A live particle outside the recorded table (computed tables
    # cover the bunch; a replayed one may not). Control: inside.
    t = Bunch([0.0 0.0 0.0 0.0 0.02 0.0]; species = TR_E,
              p_over_q_ref = pq)
    @test_throws "outside the bin range of the replayed kick" track!(
      t, tr_beamline(mk(), pq); notify = false, csr = replay)
    t = Bunch([0.0 0.0 0.0 0.0 1e-3 0.0]; species = TR_E,
              p_over_q_ref = pq)
    track!(t, tr_beamline(mk(), pq); notify = false, csr = replay)
    @test t.coords.v[1, 6] != 0

    # Other slicing than recorded
    t = tr_line_bunch(1e-3, 1e-9, 201, pq)
    @test_throws "2 slice(s), but 3" track!(t, tr_beamline(mk(2), pq);
      notify = false, csr = replay)

    # The record is emptied at the next tracking call
    b = tr_line_bunch(1e-3, 1e-9, 201, pq)
    track!(b, tr_beamline(mk(1), pq); notify = false,
           csr = CSRSettings(; n_bin = 40, record = rec))
    @test [(p.ix, p.k) for p in rec] == [(1, 1), (2, 1), (2, 2)]
  end
end
