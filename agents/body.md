# `body` conventions of the Beamlines extension

Part of the BeamTracking agent guide: `AGENTS.md` at the top of the repository is the core that
every session loads (with `../SciBmad/AGENTS.md`); this file is read when working on the `body` builders of `ext/BeamTrackingBeamlinesExt/` (`*_bl.jl`): arguments, strengths, edge cases, normalization.
Sections quoted by name are in the core, in another file of `agents/`, or in SciBmad's guide.

### `body` conventions

- Compatibility checks first (`isnothing(ele.xparams) || error(...)`), then `drift_params`.
- Each case ends in its own `return push(kc, integration_launcher(...))`: never merge different 
  `params` types into one call site.
- Pure drifts, bends and solenoids use the exact order-2 solution (`@set tm.order = 2`), **except 
  with radiation**: radiation is applied in the integrator steps, so the requested order sets how 
  accurately it is integrated. The condition constant-folds.
- Edges (Dec 2026; design and soft-edge scripts in `~/scibmad-handoff-fringe.md`): each end has a
  fringe field model, Beamlines' `fringe_in`/`fringe_out` (`nothing` or
  `HardEdge(cylindrical_dipole, max_bmultipole)`; kind constructors `HardEdge()` (true), `SBend`
  `HardEdge(cylindrical_dipole=false)`, a `LatElement` none; the fields are untyped like
  `tracking_method`, no model supertype).
  `fringe_at` (stored, as before; maintainer, Dec 8 2026) says which ends are included: the
  slice loop (`unpack_bl.jl`) passes an end's model only if `fringe_at` includes it, so ends can
  be turned off and on without losing their models (test "Ends, slices and max_bmultipole"; with
  `fringe_at` ignored 6 checks fail and the edge-integral test errors). A plain `LatElement` with
  `fringe_at = BothEnds` has no models, hence no edges: tests that need edges on one set
  `fringe_in=HardEdge(), fringe_out=HardEdge()` (what the earlier `fringe_at` setter gave them).
  The edges are kernels of their own around the body, pushed by `universal!` (Dec 8 2026; before
  inside the integrators and built by every method: bitwise equal, 112 cases): `edge(model, tm, kc,
  bunch, ele, ecase, Val(sgn))` (`fringe_bl.jl`; `ecase` below), dispatching on the model as `body`
  on the tracking method; a method for a (model, tracking
  method) pair may replace the general one. `edge(::Nothing, …)` does nothing. The models of the
  slice's ends are arguments of `universal!` (`fringe_in` only for the first slice, `fringe_out`
  only for the last), so their types are known after the barrier without a type parameter of
  `_SliceUniversalParams`. `edge(::HardEdge, …)`: none for zero length; the multipole field
  (`BMultipoleParams`) gets `fringe!` with `hard_edge_params` (this end only: face angle `e1` or
  `e2`, its edge integral must be 0, the model's `cylindrical_dipole` and `max_bmultipole`; Ks0 is
  `nothing` for a magnet without a skew dipole, by `exactly_zero` of the stored values
  (`edge_case`), so knobs at zero keep it); an electric dipole
  (`EMultipoleParams`, Exact) gets `electric_edge!` (only with spin: its orbit part is the
  conversion to Exact's canonical coordinates), on the coordinates outside the element (bitwise
  equal to the old edge inside Exact's conversion, 10 cases with and without spin, slices,
  misalignment, skew; without the edge the spin differs by 3e-7). Only the multipole field has
  edges: a field map (`EMFieldParams`) or a four-potential (`FourPotentialParams`) is a field of
  its own with its ends (an error for them was considered: kind constructors default to
  `HardEdge()`, so every such element would have needed `fringe_in = nothing`). RK4 now gets the
  edges of its multipoles (before: none); Implicit has no `BMultipoleParams`. SaganCavity applies
  no edges (it normalizes its multipoles by the reference before the cavity, `ele.ref` is the one
  after it; a `(HardEdge, SaganCavity)` method would need both: open). The strengths are those of
  the body frame. So the edge does not depend on the method or on `BendParams` (`g_ref = 0` and none
  are bitwise equal, BendKick/DriftKick/MatrixKick; before, BendParams chose Forest's edge). One
  kernel,
  `fringe!` (`src/kernels/fringe.jl`), per end, at the entrance (mirrored at the exit):
  `polar_Y!(e1)`, half the spin rotation (Bz = jump of the scalar potential of the orders 0 to
  `max_bmultipole`, solenoid Bx, By with the vector potential), Forest's exact dipole edge for Kn0
  (`dipole_edge!`) unless `cylindrical_dipole`, one point transformation (`multipole_edge!`: PTC's
  paraxial edges of Ks0, of Kn0 with `cylindrical_dipole`, and of the multipoles of orders 1 to
  `max_bmultipole`), the other half of the spin rotation, `exact_wedge!(-e1)`. A bend
  with Kn0 only and `cylindrical_dipole = false` is bitwise the old bend edge (ESR `twiss` bitwise
  before the wedge change below). A face is skipped only for an exactly zero `e1`/`e2` (`has_face`;
  a Taylor series knob at zero compares equal to 0, and `!(e1 == 0)` lost its derivative; a
  literal 0 from the builder instead split the bend kernels by type: +1.5 s first calls on ESR).
  Nonzero `edge1_int`/`edge2_int` is an error with an edge model (they were silently ignored).
  DriftKick and MatrixKick accept `BendParams` with `g_ref` exactly 0 (rectangular magnets with
  face angles); equal to BendKick to the integration error (2e-14) for tilt_ref 0.3, 2.3, π
  (control -tilt_ref: 0.015).
- Dipole edges (Dec 14 2026, maintainer: only established maps). `false`: Forest's edge for Kn0,
  PTC's paraxial multipole edge (n = 0) for Ks0 (PTC with bend_fringe: `MULTIPOLE_FRINGER` skips
  only BN(1)). `true`: PTC's paraxial edge for Kn0 and Ks0 (the pre-overhaul straight edge). So
  with `false` a skew dipole is not a rolled normal one: roll a bend with `tilt_ref` (test). Second
  order in the coordinates, first in the field (test "Edge maps"): Δx = k(α x² + (1 − 2α) y²/2),
  Δy = −2α k x y, Δpx = 2α k (y py − x px), Δpy = −(1 − 2α) k px y + 2α k x py (exit: −k), the
  limit of ψ = b y − b''(α x² y + β y³), β = (1 − 2α)/6; Forest's edge is α = 0 (field independent
  of x, wide poles), PTC's α = 1/8 (one cylindrical harmonic). Checks: an independent
  implementation of PTC's maps, one edge at a time, entrance and exit, k = 0.5 and −2, 6
  particles: true (normal, skew, both, faces 0.02 and 0.2) and false (normal, skew, both, faces)
  ≤ 8e-17, the other model 6e-5 to 8e-4 off (reference values in `beamlines_fringe_test.jl`). The
  soft-edge oracle (RK4 through tanh fringes, k exactly first order, λ → 0): true against one
  cylindrical harmonic and false (normal) against the x-independent field exact through map order
  3 (residuals ∝ λ, 1.2e-8 at λ = 1e-4), the other model 0.25 off; at order 4 the paraxial edge
  misses λ-independent angle terms (up to 0.5 k). Symplectic to 7e-16 (planted error 1e-3 to 0.1).
  With face angles true is less accurate (against one harmonic with that face: R43 off by
  k tan³e/4, 1.3% at 0.2, breaking R43 = −R21; orders 2 and 3 by about 0.75 k tan²e and
  0.75 k tan e), false is exact against the x-independent field. The straight dipole edge with
  false equals Xsuite 0.118.0 `'full'` to 5e-14 (test).
  The overhaul's composite (Forest's edge plus a paraxial α term, `moment`; Ks0 as Forest's edge
  in the frame rotated by 90 degrees) was removed: against the oracle it equals the paraxial edge
  through map order 3, is not better at order 4 (12 wrong coefficients, sum 3.75, vs 9, sum 2.5;
  particle by particle either wins), worse at second order in the field (map order 3 at the
  entrance: up to 0.52 vs 0.14), and with a face angle breaks R43 = −R21 (curl B = 0). "Exact in
  the angles" held only for α = 0.
- `cylindrical_dipole` (Dec 14 2026, the reviewers of the fringe overhaul: no continuous
  parameter; replaces `moment`, before that `alpha`): a `Bool` (the positional constructor too:
  `HardEdge(1.0, 2)`, `HardEdge(0, 2)` are errors), passed to `fringe!` as a run-time `Bool`, as
  alpha was a run-time Float64 (no new specializations). Against the base (153b86b, 85 cases of
  every kind, both and single ends, `max_bmultipole` -1/2/4, Float32, spin, TPS order 3, ESR 2
  turns): bitwise for false with Kn0 only (SBend, straight with faces, solenoid with a dipole), all
  magnets without a dipole, `max_bmultipole = -1` and ESR; changed: true with a dipole (kickers
  3e-9 to 1.5e-8, Kn0 + Ks0 5e-8, with faces 1.3e-5 to 2.1e-5) and false with Ks0 (7e-6 to
  1.1e-5); Taylor coefficients of order 3 up to 2e-2. true equals the pre-overhaul kernel (6a11a33,
  verbatim copy) for dipoles alone (`==`; `isequal` differs by signed zeros), to 2e-16 with
  multipoles (the order-n loop); the pre-overhaul regression values of the straight dipoles in
  `BeamlinesExt_symplectic_test.jl` are back (match to 6e-17).
- `max_bmultipole` (Dec 9 2026, maintainer; renamed from `max_multipole`: it counts only the
  magnetic edges, the electric dipole edge is always applied) is the highest order with an edge,
  counted as `Kn0`, `Kn1`, ...: -1 leaves the solenoid edge alone (a solenoid-only fringe without
  turning the end off). The kernel gates the dipole edges (`dipole_edge!`, the dipole terms of
  `multipole_edge!`, the dipole part of `bz` in `edge_spin!`) by `nmax >= 0`, a run-time branch:
  the arguments and their types are those of before, so no new specializations (a build-time gate
  in `edge_case`, per end, was implemented first and reverted for this). The face and its wedge
  stay for any value (the face is part of every `HardEdge` end; the wedge keeps the stored Kn0):
  at zero orbit the
  horizontal edge focusing k tan e1 comes from face + wedge, the vertical one from Forest's dipole
  edge, so -1 keeps exactly k tan e1 in R21 and has R43 = 0 (central differences of the edge map
  body⁻¹ ∘ element). With `cylindrical_dipole = true` the paraxial dipole edge gives a linear part
  through the particle's angle to the face: R21 ≈ -R43 ≈ 0.75 k tan e1 (oracle: 0.151007 k at
  e1 = 0.2; R43 off by k tan³e1/4, see "Dipole edges"). No
  edge setting moves the reference particle (1e-16 with faces and `tilt_ref`). Tests in "Ends,
  slices and max_bmultipole": -1 bitwise as no model without faces (orbit, spin), the solenoid
  edge kept, per end, an `SBend` with -1 = `polar_Y!` + `exact_wedge!` + body (1e-15); with the
  kernel change stashed 4 fail. The full suites were not rerun (maintainer: default branches are
  always taken).
- Multipole edges (orders 1 to `max_bmultipole`, default 2 = the old Kn1, Kn2 edges): PTC's
  (Forest-Milutinovic) hard edge in complex form, f = −Re[u (x − i(n+3)/(n+1) y), u (y + i(n+3)/
  (n+1) x)], u = c zⁿ⁺¹, c = sgn (Kn + iKs)/(n! 4(n+2)(1+δ)) (derived and checked here, not
  taken from Bmad: its `hard_multipole_edge_kick` uses `k2` for sextupoles but `Kn/n!` for
  `sad_mult`, i.e. twice the sextupole edge, fixed in #395). The field coefficients of
  (x + i y)ⁿ are Kn/n! (Kn2/2 for sextupoles), in orbit and spin (Bz = jump of
  Im[(Kn + iKs) zⁿ⁺¹]/(n+1)!). Equal to the old hand-written n = 1, 2 terms to round-off (7e-16),
  which match Xsuite and MAD-NG (orbit, to 1e-18) and the zero-edge-length limit of a
  Maxwell-consistent soft-edge sextupole with Thomas-BMT (orbit, dominant spin rotation; tested in
  `BeamlinesExt_symplectic_test.jl`); n = 1, 2, 3 against the soft-edge limit of ψ = Im[K
  zⁿ⁺¹]/(n+1)! (g − g'' r²/(4(n+2))) at map order n + 2 (and n + 3 for n = 1, 2): converged (∝ λ²;
  without the edge 0.5, 1.9, 5).
  Now also in bends (in the face frame; Bmad has the k1 edge there). Exactly symplectic (tested
  to order 5 with extreme geometries); the multipole edges roll with the magnet (alignment tilt vs
  rotated strengths, n up to 10, test).
- Face angles: `exact_wedge!` computes the angle by which the field turns the momentum as
  atan2(Kn0 C, D) with C written without dividing by Kn0 (`atanc`, `asincu` for TPS): analytic at
  Kn0 = 0 (it was Inf for e1 ≠ 0 with Kn0 = 0 and multipoles), and more accurate (BigFloat: 2x
  Float64, up to 5x Float32; the old θ + atan2(...) cancelled: 3e-6 relative at small Kn0).
  Changes bends with face angles at round-off (ESR `twiss` ≤ 2e-13 relative, tunes bitwise).
- Faces in Float32 (Dec 14 2026): between the face and the wedge of an end, v[i,PXI] holds
  px − p0, p0 = sgn sin(e) the px of the reference particle in the frame of the face (px itself,
  about p0, would lose eps·p0 at every face: 1.2e-9 in Float32 at e = 0.01); `polar_Y!` and
  `exact_wedge!` (`to_face`) write ps − ps_ref out, `dipole_edge!`, `multipole_edge!`,
  `edge_spin!` take p0. Per edge 2085-3015 eps -> ≤ 10 eps·rms in Float32; ESR bends x/px per
  element 3.4e-8/1.1e-8 -> 9.9e-10/2.9e-10 (with the Float32 bend body, see `kernels.md`); Float64
  at rounding level. (sin e, cos e) are computed once per element in `hard_edge_params` (`sc` of
  `fringe!`): per call they were half of the 8-10% a faced SBend cost with TPS. An exactly zero
  angle with `BendParams` (no face) still adds p0 = ±0.0 (a px of −0.0 may become 0.0).
  `has_face(::SIMD.Vec) = true`: a time dependent or batched angle is a Vec with explicit SIMD
  (`if has_face(e)` was a TypeError); at e = 0 face and wedge are the identity apart from their
  loss checks and the sign of a zero px (tests in `time_test.jl`, `batch_test.jl`, a lane at 0).
- Edge argument types decided before the barrier (Dec 8 2026, maintainer's choice of three
  options; simplified the same day, branch `kernel-restructure`): `Ksol`, `Kn0`, `Ks0` of `fringe!`
  are `nothing` or a number depending on the orders (`bm.order` is an `SVector` of values) and the
  values (the `Ks0` rule). Decided in `universal!`, every edge's argument tuple, `KernelCall` and
  the chain types after it were built at run time (type cache hashing, allocation): building the
  kernels of a magnet took 1.3 µs instead of 0.6 µs (ESR plain `track!` of one particle 3.1 -> 5.0
  ms, `find_closed_orbit` 6.7 -> 8.5 ms; kernels unaffected). `edge_case(bm, L)` (`fringe_bl.jl`)
  decides it before the barrier (`_track!`, per slice with an edge) as `Val((solenoid, dipole,
  skew dipole))` from the stored parameters alone: the orders, and for the skew part `exactly_zero`
  of -Kn0 sin(tilt0) + Ks0 cos(tilt0) (what `get_strengths` gives for order 1, up to the
  normalization and the length, which only scale it) or of the stored Ks0 and tilt0 (for time
  dependent strengths, whose comparisons are false); `hard_edge_params` sets the arguments from it.
  Not for zero length (no edges). The first version (`edge_shape`) computed the strengths with the
  body's reference momentum (`p_body`: a time dependent one at the slice entrance; preparing with
  a time dependent reference it could not decide) and asserted that they agreed (`shaped`). From
  the stored values the decision needs neither, is the same for plain and prepared tracking (with
  `PreParameter` strengths the old check fell back to the stored rule, so an exact cancellation in
  the body frame could decide differently), and building is 4-14% faster per magnet (500 of a kind,
  plain `track!`/`prepare`, 2 alternating rounds: quad 702 -> 666 ns, sext 729 -> 656, kicker 764
  -> 654, bend 783 -> 719, bend_k1 1342 -> 1270, rolled bend 950 -> 888; misaligned bend, drift,
  ESR `track!`, `prepare`, `find_closed_orbit`, `twiss` within the spread between runs). The chain
  types of single elements are identical to `edge_shape`'s (84 cases: kinds, skew dipoles, a
  solenoid with spin, faces without a dipole, one end, slices, Float32, Taylor-series knobs,
  ramped references prepared and per particle), so tracking is unchanged on CPU and GPU; bitwise
  112 + 10 electric + 12 time + 20 faces-without-dipole cases.
  Rejected (measured Dec 8 2026; the lesson for every value-dependent choice of a kernel): (1)
  types independent of the values, the kernel finding the solenoid and dipole entries in `mm` at
  run time (the skew rule as a `Bool`): building 13-21% faster, but every edge kernel then holds
  the dipole code: a quadrupole's `fringe!` 502 -> 1503 instructions, stack accesses 52 -> 224
  (`code_native`, SIMD lanes of 8 Float64), tracking 1000 particles +0.4 to +3.9%, one with spin up
  to +5% (passing the dipole index from the builder changed nothing: the cost is the code, not the
  scan). (2) The same, dispatching by value inside the kernel into the old kernel specialized on
  the `nothing`s: on the CPU each element runs exactly its old code (quad 502/52, bend 1838/271)
  and tracking was at parity, but on Metal (Float32, 20,000 particles, 2 rounds) each element's GPU
  kernel holds all the variants: quad +0.5-2% (spin +4%), kicker +14%, bend_k1 +8% (spin +10%). So
  the variant must be in the element's types (a GPU kernel then holds only its own code), decided
  cheaply before the barrier.
  The edges are calls of their own from the chain, per particle group (`code_llvm` of
  `_generic_kernel!`: `fringe!`, `integrate_steps!`, `fringe!` are not inlined; with option (2) the
  chain body itself was no longer inlined), not another pass over the particles.
  History of `edge_shape`: not for zero length (no edges there): computing the strengths divided by
  L = 0 aborted GTPSA for a thin dipole with a Taylor series strength (a corrector as a knob; found
  by the SciBmad suite, test in "Number types"). First version decided only for a number reference:
  the test "ramping costs about the same as a static reference" failed (2.7x, limit 1.5; per
  particle 4.05, limit 4), because the static ring got faster and the ramped one did not. Kernels
  unchanged (bitwise 112 + 10 electric cases, the time cases, and ramped dipole magnets plain, per
  particle, sliced, prepared: `perf/time_cases2.jl`). A/B (`perf/ab_final.sh`, `ab_final.log`;
  0.10.4 / option B (edges inside the integrator) / before `edge_shape` / with it; Julia 1.10, M4,
  2 alternating
  rounds): ESR plain `track!` of one particle 3.6-3.7 / 3.2-3.3 / 5.0-5.3 / 3.67-3.69 ms;
  `prepare` 3.8 / 3.3 / 5.1-5.4 / 3.8; `find_closed_orbit` 6.9 / 6.4-6.5 / 8.5 / 6.9-7.0;
  `twiss` 206-207 / 207-210 / 213.5 / 209.5-210.4; test ESR static 3.0 / 2.5 / 4.1 / 3.0 and
  per-particle ramp 5.7-5.9 / 5.8 / 8.6 / 5.75. Per element (ns, `track!`, 500 of a kind): quad
  800 / 727 / 1306 / 717; sext 810/796/1400/714; kicker 789/801/1298/784; bend 998/536/1359/807;
  bend_k1 1517/1014/1922/1379; bend_roll 1203/684/1590/992; bend_mis 1402/753/1868/1203; drift
  238/248/295/297. The bends' remaining gap to option B is their body (see "one shape per
  element" below). Compile cost (SciBmad workload, one build each; 0.10.4 / before this / now):
  build 195 / 205 / 207 s, peak 12.6 / 14.8 / 14.8 GB, image 705 / 791 / 815 MB; first ESR calls
  unchanged; first track of a kind outside the workload: kicker with a skew dipole 0 / 0.55 /
  0.65 s, combined-function bend 0.53 / 1.30 / 1.23 s; methods compiled at run time 240 / 286 /
  280 (`perf/wl.sh`, `wl_final.log`, `wl_preshape.log`). Tracking per element, final vs 0.10.4
  (prepared `track`, 500 of a kind, 1 and 1000 particles, Float64/Float32, spin; `perf/
  ab_elements_final.sh`, `ab_elements_final.log`): quad +6 to +11%, sext −1 to +13%, kicker +30 to
  +67%, bend −1 to +10%, combined-function bend +11 to +13%, rolled bend −11 to −20%; against the
  version with the edges inside the integrator, bends +3 to +15% (cause not known: the edges are
  separate calls, not another pass over the particles, see above). Dead ends
  (no gain, reverted): edges and body behind one barrier (fewer dynamic calls; the cost is the
  run-time types, not the calls), a `@noinline` `KernelCall` constructor. Scripts
  `~/scibmad-benchmarks/fringe/perf/` (`unpack.jl`, `ab_unpack3.sh`, `prof.jl`, `esr_e2e.jl`).
  Per-particle ramp (`ramp_update_each_particle=true`, fixed Dec 8 2026): it was 45% slower than
  0.10.4 since the edge split (test ESR, 1 particle, plain `track!`: 5.9 ms in 0.10.4, 8.5 after
  the split). Its reference momentum is a `TimeDependentParam` (type depth 19 for
  `E_ref*(1 + 1e3*Time())`), and (1) `get_strengths` converted every strength to one before the
  rotation, nesting closures until inference gave up, and (2) its branch on `normalized` (run-time
  values) returned different types; so every kernel of the element (now body and two edges, before
  one) was built with types found at run time (profile `perf/prof_ramp.jl`: `make_kernel_call`
  self time 4154 vs 895 samples). Fixes: a time dependent reference no longer enters the type of
  the strengths in `get_strengths`/`get_integrated_strengths` (as a `PreParameter` one): normalized
  strengths stay numbers, unnormalized ones are `num/p(t)`; with both kinds in one element the
  normalized ones are wrapped as constant `TimeDependentParam`s (one kind of number for the
  kernels: plain numbers next to them failed an assertion in `normalized_field` with SIMD); and
  the normalization pattern (`:all`, `:none`, `:mixed`) is passed to `get_strengths` as `Val`
  (`all_normalized`, `none_normalized`), so its branch is static: first by `edge_shape`, for the
  edges only; since the `kernel-restructure` branch `normalization(bm)`, decided in `_track!` when
  the reference is still time dependent after the barrier (per-particle ramp, prepare), kept in the
  `LoweredElement` and used by bodies and edges alike through `strengths(ele)` (per-particle ramp
  of the test ESR 5.95-6.19 -> 4.46-4.50 ms, ratio to static 2.1 -> 1.5; chain types unchanged).
  Deciding the pattern from the values inside `get_strengths` instead made the type of the
  strengths value dependent: 13.6 ms. Results: per-particle ramp 5.9-6.1 ms (ratio to static 2.0,
  as before the split; it was 3.0-3.45, limit 4), bitwise equal (`perf/time_cases.jl`, 9 cases;
  `perf/time_cases2.jl`: ramped mixed, all-normalized and all-unnormalized magnets, plain, per
  particle, sliced, prepared); a wrong pattern changes the per-particle results (4e-8 orbit, 2e-6
  spin: the check sees it). `perf/ramp_ratio.jl` measures the ratios.
  To explore later (maintainer, Dec 8 2026): one shape per element for every value-dependent type
  choice, bodies included (MatrixKick upright or coupled, `ks1 = nothing`; BendKick `w = nothing`
  for an exactly zero tilt; the bends' remaining run-time types), decided before the barrier as
  `edge_case` is (from the stored parameters, not computed strengths), so that `universal!` builds
  every chain with known types; not by value inside the kernels (GPU, see above). Measure first: the
  bends are still 0.1-0.25 µs above the version with the edges inside the integrator.
- One edge kernel for both ends where they are the same code (Dec 8 2026, #410): the end of
  `fringe!` (`end_`, read by `end_sign`) is the value 1 or -1 for a magnet whose two ends have the
  same parts (no face, no dipole: quadrupoles, sextupoles, ...) on CPUs, and `Val{1}`/`Val{-1}`
  otherwise and on GPUs (`edge` decides from the types: `get_backend`, `bendparams`,
  `dipole_edges(ecase)`). The multipole edges are written once (the dipole edges before them at
  the entrance, after them at the exit), so the value end gives one copy for both ends. With the
  end a type everywhere, every edge case was two compiled kernels, the same parts in reverse
  order: 34-86% of a magnet's compiled code. Results bitwise equal to #409 (154 cases); chain
  types identical except the end of the same-parts magnets (84 cases); dipole magnets compile
  exactly the old code. Gains: the edge of a quadrupole one instance (Float64 SIMD 1006 -> 505
  instructions, with spin 1900 -> 963, TPS 2598 -> 1299, typed IR halved); SciBmad workload image
  817 -> 749 MB, build 205 -> 200 s, first calls unchanged (ESR; first tracks outside the
  workload: kicker 0.64 -> 0.63 s, combined-function bend 1.21 -> 1.23, rolled bend 0.81 ->
  0.79); tracking within +-2% (CPU 1/1000 particles, Float64/Float32, spin; Metal 20,000 Float32;
  2 alternating rounds). Variants tried and rejected (all measured):
  1. The value end for every magnet, all parts in a loop in the order of the end (position
     written with sgn, `4 + sgn*(p - 4)`, so that LLVM cannot unroll the loop back into both
     orders; with `entering ? p : 8 - p` it did, and the code was as large as before): code -16
     to -44% per magnet, but kickers +2 to +6% on CPUs, Metal up to +28%.
  2. The same with `Val` on GPUs: the GPU pipeline did not unroll the loop, Metal kicker +18%.
  3. The parts as a tuple of integers (or of types, one method per part) unrolled by recursion:
     native code as small, but the SciBmad image grew 817 -> 1008 (885) MB and first tracks
     slowed: Julia could not see which part each position was and inlined all of them (with
     types: many small specializations, whose inferred code the image stores).
  4. The value end for every magnet with the code of each end behind one comparison (dipole
     magnets: both ends in one kernel): image 792 MB, but compiling one kernel holding both ends
     took 14-28% longer than the two separate ones (kicker edges 0.42 -> 0.48 s, rolled bend 0.61
     -> 0.75 s; first tracks of kinds outside the workload +0.06 to +0.3 s), with no size gain.
  Lessons: merge type variants only where they share code; for every such change measure the
  native size of all number types (TPS and Duals too), the compile time of the merged function,
  and the SciBmad workload image and first calls, not only the native code of one number type.
  Also measured (Dec 8 2026, DriftKick sextupoles, edges on/off): evaluating batched strengths in
  each of the three calls (edge, body, edge) costs nothing measurable (Metal 20,000 Float32, CPU
  1000); time dependent strengths ~6 us per element-pass on Metal (of 39). Sharing the arguments
  of the edges and the body was not done (maintainer: not worth it), nor operators for the body
  kernels (not cleaner, no gain; the order of spin, radiation and kicks of each method was chosen
  by the expert and must not change). Left for the expert: `w`/`w_inv` as one argument,
  `photon_params` repeating the body's field (not bitwise neutral for a straight skew BendKick
  and SolenoidKick without a solenoid), the zero encodings (BendKick `k0 = g = 0`, SolenoidKick's
  prepended zero solenoid).
- Multipoles in a curved frame (`g_ref ≠ 0`, open; maintainer, Dec 8 2026: no code until curved
  multipoles exist). Today the multipoles of BendKick and RK4 are straight (`Im[K (x+iy)^(n+1)]`
  in the curved frame) in the body and in the edges (Forest-Milutinovic): consistent with each
  other and not Maxwellian, and both warn ("Straight multipoles ... curved reference system", RK4
  since Dec 8 2026; test "Straight multipoles in a curved frame warn"; Exact allows only a pure
  dipole with `BendParams`, DriftKick/MatrixKick refuse `g_ref ≠ 0`). With curved multipoles the
  edge changes: in the Frenet frame (h = 1 + g x) Laplace is ψ_xx + (g/h)ψ_x + ψ_yy + ψ_ss/h² = 0
  and B_s = ψ_s/h. For a body whose midplane field is the straight multipole (B_y(x,0) = b xⁿ/n!),
  the integral of B_s through the end (the quantity the leading-order multipole edge comes from)
  is, to first order in g (sympy, Dec 8 2026): quadrupole b x y − g b (x² y + y³/6), sextupole
  b(x² y/2 − y³/6) − g b x³ y/2. So the edge gains terms of first order in Kₙ and in g, one degree
  higher in the coordinates, which depend on how the curved body is defined (the harmonic added to
  the potential). In a bend g ≈ K0, so they are of order K0·Kₙ: the order of the dipole-multipole
  cross terms that the sequence of the dipole and the multipole edges already leaves out (the
  expert: "it might not matter to leading order in the field"). The fringe terms (b'') also get
  1/h² factors, and the Lorentz force h factors. To do with curved multipoles: derive the edge
  from the same curvilinear potential as the body, and check it as the α family was checked:
  tracking through tanh fringes of decreasing length in the curved frame (RK4 with `gx` and a
  field function of this potential) against body + hard edge; see whether a g·Kₙ term of degree
  n + 2 survives the limit, and that the derived edge removes it.
- `tilt_ref` (Dec 2026, maintainer: PALS convention): the body frame of a bend is rolled by
  `tilt_ref` (PALS "Bend Element Misalignment Transformation": branch -> mid arc -> mid chord ->
  offsets and rotations (`x_rot`, `y_rot`, `tilt`, about the chord midpoint, in the unrolled
  orientation) -> R_z(tilt_ref) -> mid arc -> along the unrolled arc). The roll is part of the
  branch <-> body transform (`alignment` in `general_bl.jl`): with `AlignmentParams` the PALS
  transform (`coord_alignment_bend_mid`/`_at_s`), without them a pure roll (`track_roll!`, also as
  the callback transform; `rolled_body`); no tracking method rolls by `tilt_ref` itself (all
  kernels track in the body frame; strengths are given in it). Per slice end, like misalignments:
  callbacks inside a slice see the rolled body frame, at a slice end the branch frame.
  Before (also 0.10.4) the alignment transform already ended in the rolled frame and the kernels
  rolled again: a misaligned rolled bend (even all-zero AlignmentParams) was rolled twice (0.06 for
  g_ref = 0, tilt_ref 0.7), and RK4 put the curvature in the tilted plane but evaluated the fields
  in the branch frame (0.064 off from BendKick). Checked: Tao (Bmad 2026, `bmad_standard`/
  `runge_kutta`/`symp_lie_ptc` agree) for offsets, pitches and roll at tilt_ref 0, 0.7, -2.3 to
  ≤ 8e-13 (before: 3e-4 to 1e-3 off), sign (tilt_ref = π/2 with g > 0 bends toward -y, as Bmad's
  `ref_tilt`); sliced = pieces = unsliced (1e-15); callbacks inside a sliced rolled bend = exit
  coordinates of the bend ending there (6e-16); zero misalignment = none (1e-17); g_ref = 0:
  tilt_ref = alignment `tilt`, also with other misalignments (1e-16); unrolled bends bitwise.
  Bmad pivots `x_pitch`/`y_pitch` at the arc midpoint A (its roll on the chord), PALS and
  BeamTracking at the chord midpoint C: Bmad's offsets d correspond to d + (R_z(roll) - W)(A - C),
  A - C = (1 - cos(L g/2))/g (cos tilt_ref, sin tilt_ref, 0) (checked to 1e-13). The rolled
  bend's two rotations per substep cost 8-28% of its tracking time (one roll per slice end now).
  The test `bline_bend1` (alignment_lat.jl) held BeamTracking's own double-rolled values (0.035
  from Tao): now Tao's. Bmad digests lattices: a lattice file rewritten within the same second is
  read from the stale `.digested` file (delete it before each Tao run).
- Strengths: `strengths(ele)` (`get_strengths` with the **element** length `L`: integrated
  strengths are per element length, also in a slice). What the body and the edges both use is
  computed once in `universal!` and kept in the `LoweredElement` (Dec 8 2026): `drift_params(ele)`
  (`tilde_m, gamsqr_0, beta_0` of the Bunch species at the body's reference) and, for a magnet
  with edges (`ecase` not `nothing`, so never for zero length, where the strengths divide by L),
  the strengths; without edges `strengths(ele)` computes them for the body. Chain types unchanged;
  test ESR one particle (plain `track!`, 2 rounds): static 2.80-3.02 -> 2.86-2.96 ms, ramped
  3.11-3.13 -> 2.97-3.05, per-particle ramp 4.67-4.87 -> 4.50-4.67.
- RF: `omega = rf_omega_calc(ele.rfparams, ele.beamlineparams, ele.ref)`, `t_ref = (rf_phi0_calc(ele.rfparams, ele.ref.species_ref) - 3pi/2)/omega` (see "RF phase"), 
  cavity params `(radiation_params, beta_0, gamsqr_0, tilde_m, a, omega, t_ref, slip, E0_normalized, Ksol, mm, kn, ks)`
  with `Ksol = nothing` for a drift (`cavity!` tests `isnothing`; until Dec 8 2026 a `Val{sol}`
  repeated it).
- `radiation_params = ele.universalparams.rad_damping ? (q, mc2, E_ref) : nothing`; `photon_params` 
  only if `isprimitivetype(eltype(bunch.coords.v)) && rad_fluctuations`.
- A `TimeDependentParam` compares equal to a number only if it is constant (`_isconst`), and any 
  operation with a non-constant one gives a non-constant one: once `Kn0` depends on time, so does 
  the rotated skew dipole `ks[1]`, even when zero. Checks for zero (e.g. the skew dipole in a bend, 
  `no_skew_dipole`) must then look at the stored values.
- `SolenoidKick` on an element without a solenoid prepends a zero solenoid component 
  (`pushfirst(mm, 0)`, `pushfirst(kn, zero(kn[1]))`).
- Implicit and the Exact electric dipole are wrapped in `bmad_to_mad!`/`mad_to_bmad!` with the 
  scalar potential taken as zero at the element ends; at interior slice ends they convert with 
  the potential (`callback_implicit!`/`callback_electric!`), as callbacks do.
