# Working on BeamTracking.jl

BeamTracking-specific guide for contributors and AI coding agents: the architecture of the 
Beamlines extension, the physics conventions, the performance rules, how to verify changes and the 
current status. **The rules for how to work (mindset, environment, verification) are in 
`../SciBmad/AGENTS.md`**, which `CLAUDE.md` imports together with this file; they apply here 
strictly. Read both before changing code, and keep this file up to date.

BeamTracking.jl contains the tracking kernels and, in `ext/BeamTrackingBeamlinesExt/`, the code that 
tracks a `Bunch` through a [Beamlines.jl](https://github.com/bmad-sim/Beamlines.jl) `Beamline` or 
`LatElement`. Both packages are part of [SciBmad](https://github.com/bmad-sim/SciBmad.jl). Most work 
touches both repositories; their versions are coupled (BeamTracking 0.10 works with Beamlines 0.13 and 0.14).

## Environment

- Scratch environment: `Pkg.develop` `~/.julia/dev/BeamTracking`, `~/.julia/dev/Beamlines` (and 
  AtomicAndPhysicalConstants if checked out) and add the test dependencies (BenchmarkTools, JET, 
  GTPSA, StaticArrays, ReferenceFrameRotations, SIMD, KernelAbstractions, ForwardDiff, Distributions, 
  LinearAlgebra, Profile, Test). Run tests from it:
  `BEAMTRACKING_TEST_GROUP=<core|symplectic|batch_time> julia --project=<env> -e 'using Pkg; Pkg.test("BeamTracking")'`
  (no group: all of them). With unregistered Beamlines versions, `Pkg.test()` from the repo's own 
  project cannot resolve Beamlines.
- Single test files: run this script as `julia --project=<env> runsome.jl BeamlinesExt/beamlines_utils_test.jl …` 
  (paths relative to `test/`; it keeps the header of `test/runtests.jl`). A failing top-level 
  `@testset` stops the rest of its file, so for a negative control run the testset of interest alone.
  ```julia
  cd(joinpath(ENV["HOME"], ".julia/dev/BeamTracking/test"))
  src = read("runtests.jl", String)
  src = replace(src, "foreach(include, TEST_FILES)" => "foreach(f->include(joinpath(@__DIR__, f)), $(repr(ARGS)))")
  include_string(Main, src, joinpath(pwd(), "runtests.jl"))
  ```
- GPU launches are asynchronous: `launch!` does not wait for the kernel; `track!` (all three methods)
  waits once at its end with `synchronize_launches` (only when KernelAbstractions launched). A wait
  per kernel made Metal tracking host-bound (ESR: ~1 s per turn for 2,000 or 20,000 particles, now
  0.15 s); kernels on one queue run in order, and Metal waits before host access (IBS statistics).
- GPU (Apple silicon): an environment with Metal.jl; track a Float32 `Bunch(MtlArray(v))` and compare 
  with the same Bunch on the CPU; both should be about equally far from a Float64 run (Float32 
  rounding, e.g. ~1e-8 for one pass, ~1e-6 in z after 10 turns with RF). Test with `spin=true` too. 
  Metal has no Float64, so any Float64 constant reaching a kernel fails ("unsupported use of double 
  value"). Integer division is one: `1/2` and `sgn/2` are Float64. Write `x/2`, or for a standalone 
  constant a `@generated` function returning the literal in the coordinate precision, like 
  `c_light(T)` and `one_half(T)` in `src/utils/float32.jl` (`1//2` fails with SIMD `Vec`s). 
  To find the source, print `(e[1], e[2])` for `e in err.errors` of the `InvalidIRError` (the 
  message's own stack trace stops at "multiple call sites").
- CI (`.github/workflows/CI.yml`) runs Julia `lts` (1.10) and `1` (latest release) on Linux, macOS 
  and Windows, x64 and aarch64, sharded into the three test groups.
- Error message style: `"<Method> is not compatible with elements containing <XParams>. Try <Other> instead"`.

## Architecture of `ext/BeamTrackingBeamlinesExt/`

### Files

- `BeamTrackingBeamlinesExt.jl`: imports, the two `track!` methods (`track!(bunch, ::Beamline)` and 
  `track!(bunch, ::LatElement)`), includes.
- `utils_bl.jl`: `TrackReference`, `resolve_reference!`, `get_strengths`/`get_integrated_strengths`/
  `get_e_strengths`, `rf_omega_calc`, `rf_phi0_calc`, `rf_step_calc`, `drift_params(species, p_over_q_ref) -> (tilde_m, gamsqr_0, beta_0)`.
- `unpack_bl.jl`: `_SliceUniversalParams`, `LoweredElement`, `_track!` 
  (dynamic layer), `universal!` (after the function barrier).
- `prepared_bl.jl`: kernel chains (see "Kernel chains and prepared tracking"): `PreParameter`, 
  `PreKernelChain`, `process_preparameter(s)`, `run_chain!`, `run!`, `push_chain!`, `prepare`, 
  `track!(bunch, ::Vector{PreKernelChain})`. Not exported.
- `general_bl.jl`: `ibs_kick`, `alignment(kc, alignmentparams, bendparams, L, s, entering)`, `aperture`. 
  `ibs_kick` computes the bunch statistics and the number of particles from the live particles 
  only (`weights` zero for lost ones; `w`/`w_inv` there are the bend tilt rotations).
- `symplectic_bl.jl`: `integration_launcher(ker, params, photon_params, tm, universalparams)` 
  (for `AbstractSymplectic` and `Exact`; picks `order_{two,…,ten}_integrator!` statically).
- One file per tracking method, each defining `body(tm, kc, bunch, ele)` (the body only: the
  magnetic edges are kernels of their own, pushed by `universal!`): 
  `driftkick_bl.jl`, `matrixkick_bl.jl`, `solenoidkick_bl.jl`, `bendkick_bl.jl`, `implicit_bl.jl`, 
  `exact_bl.jl`, `rk4_bl.jl`. `sagancavity_bl.jl` has its own `universal!(…, tm::SaganCavity, …)` 
  with the same signature.

### Pipeline

1. `track!(bunch, bl)` resolves the reference once per call (`resolve_reference!` → 
   `TrackReference(species_ref, p_over_q_ref, field_scale)`), builds the `Val`s of the call-wide 
   flags once (`ramp_particle_energy_without_rf`, `ramp_update_each_particle`, `shift_time = bunch.species != species_ref`), 
   and calls `@noinline _track!` per element (a static call).
2. `_track!` is the **dynamic layer**:
   - Fetches all parameter groups in one pass over the element's `pdict` and then its parents' 
     (through `InheritParams`), child first, comparing types with `===`. This replaces ~15 
     `ele.X` lookups per element. A `ProtectParams` errors as in Beamlines' `getproperty`.
   - Applies `IgnoreParams` (`(ignoreparams::IgnoreParams).ignore_params`: **the assertion is 
     essential**, see "Performance rules"), `deval`s each group, replaces inactive groups and 
     `RFParams` with `rf_on = false` by `nothing`, optionally scalarizes (also `ref`).
   - `tm = universalparams.tracking_method` (error if `nothing`).
   - Calls `@noinline universal!(bunch, tm, ele, _SliceUniversalParams(universalparams, k), <groups 
     positionally>, ref, <Vals>, batch_start, sink)` once per slice (k = 1 of 1 for a whole element, 
     see "Slices").
3. `universal!` (after the barrier, all types known):
   - Evaluates `p_over_q_ref` at `bunch.t_ref` (a number; time dependent references are only kept 
     as functions for the per-particle ramp) and computes the reference times and energies at full 
     precision. **Only the `RefState` gets values lowered** to the coordinate number type 
     (`num_lower`); `push` lowers kernel arguments itself, and host-side differences (times, 
     energies, `bunch.t_ref`) must not be rounded to e.g. Float32.
   - Builds `KernelChain(Val{13}(), refstate)` and pushes, in order: IBS, entrance ramp 
     (`reference_momentum_shift!`), entrance aperture/alignment (with the `tilt_ref` roll), the
     entrance magnetic edge, `body`, the exit magnetic edge, exit aperture/alignment, exit ramp
     (per-particle ramp only), `reference_time_shift!` (different species only). The
     `LoweredElement` is built just before the edges (`edge`, `fringe_bl.jl`).
   - Tracking (`sink` is the Bunch): `@noinline run_chain!(bunch, kc)` (evaluates the `PreParameter`s, 
     launches), then sets `bunch.t_ref` and `bunch.p_over_q_ref`. Otherwise `push_chain!(sink, …)` 
     (see "Kernel chains and prepared tracking").
   - `ref` (`TrackReference`) is the only source of the tracking `p_over_q_ref`. In 
     `body` and the edges, `ele.ref.p_over_q_ref` is that value evaluated at the element entrance, 
     except with the per-particle ramp, where it is the `TimeDependentParam` (so everything derived 
     from it, e.g. `drift_params` and `omega`, is evaluated per particle). SaganCavity gets the 
     unevaluated `ref`.

### `body` conventions

- Compatibility checks first (`isnothing(ele.xparams) || error(...)`), then `drift_params`.
- Each case ends in its own `return push(kc, integration_launcher(...))`: never merge different 
  `params` types into one call site.
- Pure drifts, bends and solenoids use the exact order-2 solution (`@set tm.order = 2`), **except 
  with radiation**: radiation is applied in the integrator steps, so the requested order sets how 
  accurately it is integrated. The condition constant-folds.
- Edges (Dec 2026; design and soft-edge scripts in `~/scibmad-handoff-fringe.md`): each end has a
  fringe field model, Beamlines' `fringe_in`/`fringe_out` (`nothing` or `HardEdge(moment,
  max_bmultipole)`; kind constructors `HardEdge()` (moment = 1/8), `SBend` `HardEdge(moment=0)`, a
  `LatElement` none; the fields are untyped like `tracking_method`, no model supertype).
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
  `e2`, its edge integral must be 0, the model's `moment` (alpha in the kernel),
  `max_bmultipole`; Ks0 is `nothing` for a magnet without a skew dipole, by `exactly_zero` of the stored values (`edge_case`), so knobs at
  zero keep it); an electric dipole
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
  (`dipole_edge!`), the same for Ks0 in the frame x' = -y, y' = x (vertical poles), one point
  transformation (`multipole_edge!`: the alpha term and the multipole edges of orders 1 to
  `max_bmultipole`), the other half of the spin rotation, `exact_wedge!(-e1)`. A bend
  with Kn0 only and alpha = 0 is bitwise the old bend edge (ESR `twiss` bitwise before the wedge
  change below). A face is skipped only for an exactly zero `e1`/`e2` (`has_face`;
  a Taylor series knob at zero compares equal to 0, and `!(e1 == 0)` lost its derivative; a
  literal 0 from the builder instead split the bend kernels by type: +1.5 s first calls on ESR).
  Nonzero `edge1_int`/`edge2_int` is an error with an edge model (they were silently ignored).
  DriftKick and MatrixKick accept `BendParams` with `g_ref` exactly 0 (rectangular magnets with
  face angles); equal to BendKick to the integration error (2e-14) for tilt_ref 0.3, 2.3, π
  (control -tilt_ref: 0.015).
- Dipole edge physics: the hard-edge limit of the Maxwell-consistent fringe fields
  ψ = b y − b''(α x² y + β y³), β = (1 − 2α)/6, to first order in the field and second order in
  the coordinates: Δx = k(α x² + (1 − 2α) y²/2), Δy = −2α k x y, Δpx = 2α k (y py − x px),
  Δpy = −(1 − 2α) k px y + 2α k x py (exit: −k). α = 0: field independent of x (wide poles,
  Forest's edge); α = 1/8: one cylindrical harmonic (the old straight edge, PTC's multipole formula
  for n = 0). Relative to Forest's edge the α part is the point transformation generated by
  α k [px (x² − y²) − 2 py x y]/(1 + δ) (paraxial); the Ks0 rule (vertical poles, same α) makes a
  skew dipole the normal one rolled by −π/2 (`tilt_ref` or alignment `tilt`, 6e-18, spin too);
  `tilt0` instead rotates the field between fixed poles (not a rolled magnet for α ≠ 0). α of a real
  magnet: α = (1/2B0) ∫ s ∂²B_y/∂x² ds on axis through the end. Checked against RK4 through tanh
  fringes (λ → 0) at first order in the field (Richardson in k): exact through map order 3 for
  α = 0, 1/8, 0.3, normal, skew, mixed, both ends (residuals ∝ λ, λ²; α → −α: 0.6). At map order 4
  α = 0 is exact (noise), α ≠ 0 misses λ-independent angle terms ∝ α (α = 1/8: up to 0.5 k in
  x[x px y py], y[px y² py]; the old straight edge missed the same size): the paraxial 1 + δ in
  the α term. An exact-angle α term needs a generating function that is not a point
  transformation (no explicit symplectic form known). Second order in the field: k²/λ terms from
  map order 3 (no hard-edge limit): Forest's k² terms are the choice kept. The straight dipole
  edge at α = 0 equals Xsuite 0.118.0 `'full'` to 5e-14 (test). Straight dipoles and kickers
  (α = 1/8) change against the old kernel beyond second order (1.5e-6 at angles 0.02-0.04).
- `moment` (Dec 9 2026, maintainer; renamed from `alpha`, which collided with the Twiss α and did
  not say what it is): the first moment (1/(2B0)) ∫ s ∂²B_y/∂x² ds through the end, s into the
  magnet at either end (checked: one cylindrical harmonic gives 1/8 at both ends, wide poles 0).
  The kernel and the test's formulas keep the symbol alpha.
- `max_bmultipole` (Dec 9 2026, maintainer; renamed from `max_multipole`: it counts only the
  magnetic edges, the electric dipole edge is always applied) is the highest order with an edge,
  counted as `Kn0`, `Kn1`, ...: -1 leaves the solenoid edge alone (a solenoid-only fringe without
  turning the end off). The kernel gates the dipole edges (both `dipole_edge!`s, the alpha term,
  the dipole part of `bz` in `edge_spin!`) by `nmax >= 0`, a run-time branch: the arguments and
  their types are those of before, so no new specializations (a build-time gate in `edge_case`,
  per end, was implemented first and reverted for this). The face and its wedge stay for any value
  (the face is part of every `HardEdge` end; the wedge keeps the stored Kn0): at zero orbit the
  horizontal edge focusing k tan e1 comes from face + wedge, the vertical one from Forest's dipole
  edge, so -1 keeps exactly k tan e1 in R21 and has R43 = 0 (central differences of the edge map
  body⁻¹ ∘ element). With alpha != 0 the alpha term gives a linear part through the particle's
  angle to the face: R21 = (1 - 2α) k tan e1, R43 = -(1 - 2α) k tan e1 for small e1 (0.750,
  0.400 for α = 1/8, 0.3 at e1 = 0.02; 0.745/-0.755 at 0.2); not checked independently yet. No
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

### Kernels (BeamTracking `src/`)

- `KernelChain` holds a tuple of `KernelCall`s and a `RefState` (`t_enter, beta_gamma_enter, t_exit, beta_gamma_exit, L, g, ds_step, s0`). 
  `push` returns a new chain type. `make_kernel_call` time- and batch-lowers arguments; `_push` 
  `num_lower`s them to the coordinate type.
- The `order_*_integrator!`s only build the tuple of substep lengths of their scheme; 
  `integrate_steps!` (fringes, steps, radiation, callbacks) calls `ker(i, coords, s, params..., w)` 
  for each substep `w`, with `s` from the launch entrance. 
  Callbacks get `s_enter + s` and `step0 + step` (`construct_main_callback`), i.e. from the 
  Beamline entrance: `RefState` has the chain's entrance `s_enter`, `step0` (steps before it) and 
  `n_steps`, set in `universal!` from the position of the Bunch (`bunch.s`, `bunch.step`, of the 
  types of `t_ref` and `Int`), which it advances past the slice like `t_ref` (prepared: the 
  `PreKernelChain` stores `s_exit`/`step_exit`, set by `track!` after the last chain). 
  `track!(bunch, bl)` and `prepare` start them at 0, `track!(bunch, ele)` continues from them. 
  (Passed as numbers through the dynamic `_track!`/`universal!` calls they were allocated: +17000 
  allocations and 0.4 ms in `prepare` on ESR.) The callbacks get them in a `TrackPoint` `p`; 
  `transforms_out!(i, coords, p)`/`transforms_in!(i, coords, p)` use `s0 + s` (from the element 
  entrance) and the time.
- `compute_dt_ref` uses `find_tilde_m(ker)`, the position of the argument named `tilde_m`.
- Field kernels that depend on `s` take the element-relative offset: `rk4_kernel!(…, s0=0)` and 
  `implicit_integrator!(…, s0, L)`; their field time (`t = (s/beta_0 - z…)/c`) is computed from 
  that `s`, so it is element-local.
- `compute_time`: `t = -z/v + t_ref`. `cavity_kick!` takes the phase relative to the reference 
  particle at the kick (`t = t_ref - τ/c` after `bmad_to_mad!`).
- `reference_momentum_shift!`/`reference_time_shift!` use `muladd` (never a local `fma` that 
  shadows `Base.fma`).
- `sincu`/`sinhcu` (`src/utils/math_simd.jl`): Taylor series through `x^8` for `|x| < 0.1`, 
  `sin(x)/x` above, for every float type; within 1 eps (Float64, Float32) and ForwardDiff 
  derivatives to ~1e-14 (those of `sin(x)/x` cancel near 0). TPS arguments use GTPSA's own 
  `sincu`. A series to `x^2` below 0.004 had been off by up to 2e-12 (bends and coordinate 
  transforms with small angles; it made exact bends depend on `n_steps` at 1e-12).
- `TimeDependentParam{F<:TimeFunction}` is parametric, so operations on it build closures of known 
  types and evaluation is type stable (see "Performance rules").
- Float32/Float16 tracking: `num_lower(T, ::TimeFunction)` rebuilds the closure tree with the 
  captured Float64 numbers (lattice values, species constants) converted to `T` (`lower_captured`; 
  a closure's type parameters are its captured values' types, plus static parameters such as 
  `literal_pow`'s `N`), so time functions are evaluated in `T` (Metal has no Float64). It is never 
  called for Float64, and converting at evaluation instead (in the closures) would still put 
  Float64 constants into GPU kernels. `num_lower` probes the output type at `zero(T)`.
- **When time dependent parameters are evaluated** (Dec 8 2026, maintainer): at the particle's time
  at the entrance of the element (of each slice: each slice is its own chain), once for every
  kernel of the chain and every transform of its callbacks (`entrance_time` in `src/kernel.jl`,
  `TrackPoint.t_particle`): from its coordinates before any kernel, in the reference it arrives
  with (a reference momentum change at the entrance keeps the momentum, so its old reference energy
  is used); with the per-particle ramp `t_initial`, computed the same way. So a time dependent
  element tracks each particle bitwise like the element with the constant values at its entrance
  time, edges, misalignments, callbacks inside and the per-particle ramp included (test "Time
  dependent parameters at the entrance time"; with each kernel's own time 9 of 12 fail). Before,
  each kernel computed the time from its own coordinates with the entrance reference time: the
  kernels after the body (exit alignment and aperture; the exit edge once it became a kernel of its
  own) and the callbacks saw it shifted by the particle's slip (time dependent bend 6.6e-13,
  misaligned bend with a time dependent tilt 3e-10 in the orbit and 3e-8 in spin, per-particle ramp
  2e-12; the field held at the entrance time through the body is a much larger approximation,
  L/(beta c) against the slip time). Nothing changes without time dependent parameters (bitwise).
- A `BatchParam` inside a time-dependent parameter (`A*sin(2pi*BatchParam(f)*Time())`, e.g. an AC 
  kicker with a frequency per particle) is captured by the closure like a number. `map_batches` 
  (batch.jl) rebuilds the closure tree with a function applied to each captured batch, as 
  `lower_captured` does for numbers: `time_lower` lowers them to `_LoweredBatchParam`s, Float32 
  `num_lower` converts them, and `beval` replaces them by the particle's value before `teval`. 
  Each particle sees its element as for any other `BatchParam` (`beval`, wrapping around). No new 
  type: an earlier version had its own lowered type and Adapt adaptors, which were not needed. 
  Tested in time_test.jl ("BatchParam in a time-dependent parameter"): bitwise equal to tracking 
  each particle alone with its scalar frequency (scalar loop), a shorter batch wrapping around, 
  reversed frequencies as control.
- **Batched lengths** (`L = BatchParam(...)`, since 57c48c3, 0.8.3): the whole `RefState` is
  `beval`ed per particle, so `L`, `ds_step` and the reference times are per-lane `SIMD.Vec`s with
  explicit SIMD, and the `RefState` holds batch arrays. Until Nov 22 2026 this never worked by
  default (checked on 0.8.3, 0.8.7, 0.9.2): (1) explicit SIMD, every element with multipoles:
  `kn .* L ./ 2` broadcasts a tuple with a `Vec`, which is not iterable (`MethodError: iterate(::
  SIMD.Vec)`; drifts and one particle escaped); (2) KernelAbstractions/GPUs, every element:
  `RefState` had no Adapt rule, so its batch arrays reached the kernel unconverted ("passing
  non-bitstype argument"; also batched energies). Only `use_explicit_SIMD=false` worked, and no test
  batched `L` (`batch_test.jl` batched strengths only). Fixed: products of strength tuples with a
  length are `map(k -> k*L/2, kn)` (same operations and order; `@generated` bodies, e.g.
  `quadrupole_magnus6!`, can't have closures: tuples written out), and `RefState` has an
  `Adapt.adapt_structure`. Plain lengths: the explicit-SIMD LLVM IR of every kind (with and
  without spin, including the non-inlined `integrate_steps!`) is identical (the quadrupole spin
  kernel's instructions are reordered, same 5821), the bitwise suite unchanged (47 cases), ESR first
  `track!` 7.84/8.05 -> 7.79/7.72 s and prepared 1/100 particles equal within noise; batched
  lengths: no `extractelement`, all products on `<8 x double>`; SIMD, KA and the scalar loop
  bitwise equal; Metal Float32 equal to the CPU to a few ulps for every kind. Tests:
  `batch_test.jl` batched `L` for every integrator, with explicit SIMD and `use_KA=true` (KA 0.10
  compiles CPU kernels like GPU ones); all 11 error before the fix.
- `BatchParam` comparisons with a float (`<`, `<=`, `isless`, `==`) convert it to the batch's
  element type first (Nov 22 2026): a Float64 constant can't be used with a Float32 GPU batch
  (Beamlines' `E_to_R` checks `E < massof(species)`: every batched `E_ref` on Metal failed). For a
  Float32 batch the comparison is in Float32 (`BatchParam(Float32[0.1]) == 0.1` is now true), as
  the kernels use lattice numbers in the coordinate type; Float64 batches are unchanged. Metal:
  a batched `E_ref`, 2 turns, bitwise equal to the CPU in Float32. Tested in `batch_test.jl`.
- `SolenoidKick` on an element without a solenoid prepends a zero component to the strengths. With
  time dependent strengths of one closure type (e.g. a single `Kn1(t)`), the per-particle ramp, or
  prepared unnormalized strengths under a ramp (`PreParameter`s, which have no `zero`), the zero
  is another type: `SVector` conversion failed. Those strengths now become a tuple with a literal
  0 (what `zero(::TimeDependentParam)` evaluates to); numbers and `BatchParam`s take the old code.
  Tested against the same element with an explicit zero solenoid (bitwise) and a small one
  (control) in `time_test.jl`; the bitwise suite is unchanged (59 cases).
- **Prepared tracking with a ramped reference and unnormalized strengths** (fixed fields; Nov 22
  2026). Without the per-particle ramp the reference momentum at an element is only known at the
  call, so unnormalized strengths (`Kn = Bn/p`) are `PreParameter`s when preparing, while
  normalized ones stay numbers. The lowering failed for them: MatrixKick (`zero(::PreParameter)`;
  `atan2` of two was ambiguous), bends with an unnormalized dipole (comparing a `PreParameter`
  errored), and every element mixing normalized and unnormalized strengths (the strength array
  has a non-concrete element type, so `has_preparameter`, which looks at the element type, did not
  find its `PreParameter`s: `normalized_field`'s assertion). `track!` and the per-particle ramp
  (strengths are `TimeDependentParam`s, which the lowering handles) worked. SciBmad's `track`
  prepares since 0.8, so ramped lattices with `Bn` magnets failed there. Fix: `PreParameter`s
  follow the `TimeDependentParam` conventions: `zero` (of the value's type), two-argument
  `atan`/`atan2`, MatrixKick's locals of the abstract type, and `==`/`isapprox` with anything are
  `false` (the lowering then takes its general branch: every such comparison on strengths only
  skips work, e.g. no rotation kernels for a zero tilt, and `no_skew_dipole` decides from the
  stored values; audited); `<`, `<=`, `isless` still error, so no ordering decision is guessed.
  `push_chain!` stores a chain with a static array of non-concrete element type with that array as
  a tuple (`_concrete_args`, checked at compile time: other chains are stored unchanged; none on
  the ramped ESR). Tested in `beamlines_prepared_test.jl` (a ramped line with unnormalized and
  mixed MatrixKick, DriftKick, BendKick, SolenoidKick, RF and thin elements, both ramp modes,
  Float64 with spin and Float32: bitwise equal to `track!` over 20 turns; errors without the fix,
  and without only the tuple conversion 10 of 12 mixed cases fail). Bitwise suite unchanged (63);
  ESR prepared without ramp unchanged; ramped ESR 0.751 ± 0.004 -> 0.765 ± 0.002 ms (8 pairs) with
  the compiled `run!` identical for all chain types (code placement).
- Wrap-around of `BatchParam`s (`mod1(i+batch_start-1, B)`) costs nothing measurable (Nov 2026, 
  ESR with all 494 quadrupole strengths batched, alternating A/B against direct indexing): CPU 
  1-10,000 particles within 1% (75.5 vs 75.6 ms at 1,000), Metal 1,000,000 particles 2737 vs 
  2694 ms (run-to-run spread 6%), results bitwise equal. B is a type parameter, so `mod1` is by 
  a constant (multiply and shift); on GPUs consecutive threads still read consecutive elements 
  (coalesced); the CPU kernels are compute bound, so the SIMD gather does not show. Kept: 
  batches shorter than the bunch stay usable.

## Physics conventions

### Reference energy and species

- A Beamline has one `p_over_q_ref` (possibly a `TimeDependentParam`), the **signed** rigidity 
  R = pc/(c q), negative for electrons. It is stored in the first element's `InitialBeamlineParams`; 
  `trygetproperty(bl, :p_over_q_ref)` gives it or a `GetError`.
- Inheritance (`resolve_reference!`): an unset Bunch species/energy is taken from the Beamline, an 
  unset Beamline one from the Bunch; both unset is an error, and so is a Bunch `p_over_q_ref` 
  whose sign differs from its charge. If both energies are set but differ, the Bunch is ramped to 
  the Beamline reference at the first element.
- **A Bunch of a different species than `species_ref`** (e.g. positrons in an electron ring) sees 
  physically fixed fields, as in a real machine:
  - It is tracked at the same |Bρ| with the sign of its own charge: `TrackReference.p_over_q_ref` 
    = Beamline R × `field_scale` (±1). Normalized strengths are multiplied by `field_scale`, 
    unnormalized ones divided by the tracking R (`get_strengths`). For `field_scale == -1`, 
    normalized custom RK4 fields get the factor `-1.0` in place of `Val(true)` (`normalized_field_at`), 
    and normalized Implicit potentials go through the unnormalized path with `p_over_q_ref = -1.0` 
    (exact division; the kernels use `p_over_q_ref` for nothing else). No wrapper types.
  - Everything about the particle uses `bunch.species` (mass, charge, anomaly, radiation, IBS); 
    machine settings use `species_ref` (harmonic RF frequency, RF phase convention, design clock).
  - **Design clock:** `bunch.t_ref` is the time of the reference-species particle. The kernels 
    measure z against the Bunch reference particle; at the end of each element (slice) 
    `reference_time_shift!` re-references z to the design clock.
  - **RF slip:** in a cavity the Bunch reference drifts from the design particle by `s*slip`, 
    `slip = 1/v_bunch - 1/v_design` (0 for the same species); `cavity!` uses `t_ref + (s + L/2)*slip`.
  - SaganCavity: the Bunch reference changes by the same rigidity `dp_over_q_ref` as the design 
    particle (its own `dE_ref`); the kernels add the slip per drift from the design momenta passed 
    as `design_params = (mass_d, P0c_d, dE_d)` (`nothing` for the same species). Its `universal!` 
    stores the exit reference in `bunch.p_over_q_ref` after the launch, as the general one does 
    (it never did: with `dE_ref ≠ 0` the next Beamline then ramped the Bunch a second time).
  - `beta_0` cannot simply be changed instead: `tilde_m` must be the Bunch's, and the high precision 
    z formulas assume `beta_0 = 1/sqrt(1 + tilde_m^2)`.

### RF phase

- Every cavity method gives the energy gain `qV cos(rf_phi0_calc + omega*dt)`, `dt` the arrival time 
  after the reference particle (z < 0 is late): SaganCavity `cos(omega*(t_phi0 + dt))` with 
  `t_phi0 = rf_phi0_calc/omega`, `cavity_kick!` `sin(omega*(t_ref + dt))` with `t_ref` as above 
  (`-3pi/2` rather than `+pi/2` keeps `omega*t_ref` exactly 0 or -pi at the zero crossings with 
  `phi0 = 0`, as before). `rf_phi0_calc` adds `pi` for a negative `species_ref` and the 
  `zero_phase` offset: `Accelerating` 0, `AboveTransition` +pi/2, `BelowTransition` -pi/2.
- Physics check of the names (Beamlines' `PhaseRef` docstring): above transition a late particle 
  must lose energy. ESR (`AboveTransition`, above transition) has a stable one-turn longitudinal 
  map (trace 1.902) with both SolenoidKick and SaganCavity; with the zero crossings swapped it is 
  unstable (2.098). Tested in `beamlines_utils_test.jl` ("RF phase convention").
- Bmad's own elements differ in the time direction: lcavity `cos(2pi(phi0 + f dt))`, rfcavity 
  `sin(2pi(phi0 - f dt))`. `Accelerating` equals lcavity exactly; the zero crossings equal rfcavity 
  at `phi0 = 0` (the `bmad_maps/pure_rf.jl` check), with the opposite sign of `phi0` otherwise.
- Before `followups2`, SaganCavity had the zero crossings swapped and DriftKick/SolenoidKick 
  decelerated at `Accelerating`. The SaganCavity tests swap `AboveTransition`/`BelowTransition` 
  in their lattice instead, so they keep their numbers.

### Kernel chains and prepared tracking

- `universal!` builds the chain of an element (slice) and passes it to `sink`: the Bunch tracked 
  (`track!`: launched at once with `run_chain!`, then the Bunch's `t_ref` and `p_over_q_ref` are 
  set) or a `Vector` (`prepare`: stored as `PreKernelChain(kc, dt, p_over_q_ref_exit)`; the copy of 
  the Bunch used for building gets `p_over_q_ref_exit` unless it is only known at the call). 
  `track!(bunch, chains)` runs the stored chains: `run!` evaluates the `PreParameter`s, launches, 
  then `t_ref += dt` and sets `p_over_q_ref`. `universal!` is never part of a chain: every element 
  is lowered once, also with a time dependent reference energy and IBS. 
- `track!(bunch, bl)` deliberately does not go through `prepare` (the maintainer's decision): 
  storing the chains boxes each one and adds a dynamic call per element (+0.6 ms per ESR turn for 
  one particle). Code that tracks the same Beamline many times calls `prepare` itself (SciBmad's 
  `track` and `dynamic_aperture`; not `find_closed_orbit`, which tracks each coordinate type 
  about once).
- What depends on the Bunch at the call is a `PreParameter` in the chain (only when preparing; 
  `track!` computes everything at once): `bunch.t_ref` (`RefState` `t_enter`/`t_exit`, the 
  `reference_time_shift!` argument); with a time dependent reference energy the reference momentum 
  at the element, `PreParameter(b -> p(b.t_ref))`, and everything computed from it (the `RefState` 
  energies, `dt`, the exit reference, and without the per-particle ramp every strength computed in 
  the lowering); the Bunch's reference momentum (the ramp shifts); the IBS statistics 
  (`ibs_stats`, one `PreParameter`, so they are computed once per call: the IBS kernel takes them 
  as one tuple argument).
- `PreParameter` has arithmetic like `TimeDependentParam` (`+ - * / ^`, `literal_pow`, `sqrt`, 
  `sin`, …, `atan2`), so the lowering code is unchanged; `==`/`isapprox` are false and orderings
  error (see "Prepared tracking with a ramped reference and unnormalized strengths"). `get_strengths`/`get_integrated_strengths` 
  keep a `PreParameter` reference momentum out of the strengths' type (they stay numbers; only 
  those divided by it are `PreParameter`s) and use the uniform branches as for 
  `TimeDependentParam`. `num_lower` of a `PreParameter` lowers its value at the call to the 
  coordinates' type; `process_preparameters` also looks inside tuples, named tuples and static 
  arrays of kernel arguments (only if the type contains a `PreParameter`: `has_preparameter` is a 
  `@generated` compile-time constant, else static prepared tracking was 12x slower).
- A `PreParameter` is one closure `bunch -> value` that calls the closures of the `PreParameter`s it 
  is computed from directly (like `TimeFunction`s). Evaluating nested `PreParameter`s through one 
  recursive method defeated type inference: a prepared ramp took 23.6 ms per ESR turn for one 
  particle (vs 2.2 ms rebuilding the chains) instead of 0.98 ms. Captured values must be concrete 
  (a captured type is stored as a `DataType`: runtime dispatch, caught by the JET test of 
  `universal!`).
- With a time dependent reference energy (without the per-particle ramp) the 
  `reference_momentum_shift!` is always in a prepared chain (whether the reference changes is only 
  known at the call); the kernel skips a zero shift (`(bg*pz - 0)/bg` rounded pz: 1 ulp in one of 
  the 38 bitwise cases, positrons through a SaganCavity, confirmed by removing the skip). 
  SaganCavity with a time dependent reference is not supported (also not unprepared) and errors 
  when preparing.
- Results (ESR, Julia 1.10, Apple M4, one particle, per turn): prepared static 0.50 ms, ramp 
  0.92-1.11 ms (2.17-2.21 rebuilding the chains at every call), per-particle ramp 1.63-1.70 ms 
  (5.87-6.10); 1000 particles unchanged (kernel bound). Prepared tracking is bitwise equal to 
  `track!` per turn for static lines, both ramp modes (Float64 and Float32), other species, 
  SaganCavity, IBS (also with a ramp), slices, spin. Negative controls: the reference energy 
  evaluated at preparation fails 10 checks, stale IBS statistics 1. Compile: first prepare + 
  prepared track! of a ramped ESR 6.3 s, as before.
- Decided against: the per-particle ramp's shift kernels reading the bunch reference and 
  `beta_gamma_exit` from the `RefState` (a new field); the `PreParameter` arguments already prepare 
  it fully. `ramp_update_each_particle` stays `false` by default (prepared per-particle ramp 1.7 vs 
  1.0 ms for one particle, 2.3x at 1000: the time function is evaluated per particle in the 
  kernels; the transforms for callbacks are disabled with it since d7d2882).
- Benchmarks: `SUITE["esr prepared"]` has both ramp modes (1 and 100 particles); 
  `test/performance_test.jl` checks prepared ramps allocate independently of the particle count 
  and take < 0.8x a static `track!` for one particle (0.25x and 0.42x on Apple M4).
- Reference momentum changes: the particles are shifted by exactly the change of the value the 
  Bunch stores (`convert(typeof(bunch.p_over_q_ref), …)`; shifted iff it changes; the per-particle 
  ramp ends at the stored value; SaganCavity's ramp the same). An approximate comparison 
  (`≈`, 1.5e-8 per element, 3.4e-4 for a Float32 reference) used to skip slow ramp steps while 
  storing them: a 3.3e-6 ramp over 1000 drifts was lost, every Float32 ramp below 3.4e-4 per 
  element was lost, and the Float32 per-particle ramp drifted (26% there). Test "Slow reference 
  momentum ramp" (`time_test.jl`; 6 of 12 fail without the fix); a Float32 ramp now agrees with 
  Float64 to 1.6e-8 (8.3e-6 before); everything else is bitwise unchanged (38 cases).

### Slices (`n_slices > 1`)

- Each slice is tracked like an element of length `L/n_slices` with its own `launch!`: the reference 
  is re-evaluated (ramped) and IBS recomputed at its start; the entrance fringe and aperture only 
  in the first slice, the exit ones only in the last; misalignments transform in at the slice 
  entrance and out at its exit, so the Bunch is in the lab frame between slices.
- `_SliceUniversalParams{A,RD,RF,FIRST,LAST}` (also for a whole element, k = 1 of 1; it replaced 
  `_ConcreteUniversalParams`) has the element `L`, per-slice `n_steps`/`ds_step`, `s0`, `L_slice`
  (the fringe models of the slice's ends are arguments of `universal!`; until Dec 8 2026 a type
  parameter `F` held which ends have one). Its `getproperty` returns `s0 = 0` (an `Int` 
  constant) for a first slice and `L_slice = L` for a whole element, as `_ConcreteUniversalParams` 
  did, so results and types are unchanged (38 tracking cases, ESR and sliced-FODO `twiss`/`track` 
  bitwise). Write the conditions as nested ternaries on the type parameters 
  (`key === :s0 ? (FIRST ? 0 : getfield(up, :s0)) : …`): with `key === :s0 && FIRST ? 0 : …` 
  `s0` was inferred `Union{Int, Float64}` and the `KernelChain` was boxed (+0.7 MB per ESR turn). 
  A whole element's struct is built by `_whole_element`, which branches on `rad_damping` and
  `rad_fluctuations` (4 cases; 16 with `fringe_at` before) so that each branch builds a type known at 
  compile time: built from those run-time values, the type is looked up in Julia's type cache at 
  every element, and the lookup grows with the number of type parameters (`_ConcreteUniversalParams` 
  124 ns per element, with `FIRST`/`LAST` 144-152 ns, `_whole_element` 24 ns). `track!` for one 
  particle on ESR: 3.78-3.82 ms with `_ConcreteUniversalParams`, 3.89-4.36 with the run-time 
  slice type, 3.16-3.20 ms now (allocations 3.36 -> 3.26 MB); compile time unchanged; results 
  bitwise equal (38 cases, ESR and sliced-FODO `twiss`/`track`).
- RF needs no `s0`: the kick phase is relative to the reference particle at the kick, and the 
  per-slice time shift re-aligns z with the design clock, so the slip restarts. Verified for all 
  `zero_phase`s, `phi0 ≠ 0`, DriftKick/SolenoidKick and a different species (sliced == pieces, 
  bitwise; the energy gain is independent of `n_slices`).
- Not supported: SaganCavity; elements with `PatchParams` or `MapParams`.
- The number of integrator steps (and of callbacks) of an element is always `n_slices*n_steps`: 
  elements tracked in one step (patches, maps, SaganCavity, whose kicks are set by `n_cells`) 
  error for `n_steps > 1`, and Beamlines forces `n_steps = n_slices = 1` for zero length. SciBmad's 
  `twiss` relies on this to know where each callback is.

### Misalignment geometry (verified)

- Straight elements: the body frame is shifted by `d = (x_offset, y_offset, z_offset)` and rotated 
  by `W = rot_quaternion(x_rot, y_rot, tilt)` = R_y(y_rot) R_x(x_rot) R_z(tilt) about the element 
  center. `track_alignment_straight_at_s!` works at any face `s`.
- Bends (Bmad convention): the rigid motion `x → C + d + W(x - C)` in the untilted frame at the 
  arc midpoint, `C` the chord midpoint (`coord_alignment_bend_mid`, `coord_alignment_bend_at_s`).
- Equivalent pieces: a half of a misaligned element (frame `P + Q y` at its own midpoint) has 
  rotation `Qᵀ W Q` and offsets `Qᵀ(C + d + W(P - C) - P) - C_h + Qᵀ W Q C_h` (straight: `Q = I`, 
  `C = 0`).

## Performance rules

- **Package image size (Dec 13 2026, branch `binary-size`).** The SciBmad image stores the
  inferred code of every compiled method (on Julia 1.10 ~95% of the file; machine code ~3%), and
  the kernels are inlined into each other and compiled per chain type, lane width and number
  type, so code that is dead at run time still costs image size wherever it is inlined. Image
  (SciBmad workload, Julia 1.10 / 1.13): 678.4 / 448.9 MB before, 456.4 / 332.3 MB after the
  changes below. Measure with PkgCacheInspector (`info_cachefile`, sizes of
  `ci.inferred` per method and per lane type) before choosing what to change, and check every
  change for cost with the machine code of all lane instances (SciBmad `AGENTS.md`,
  "Verification"), not with timings alone.
  - Lanes of particles (`_LaneArray`, `src/types.jl`): SIMD.jl's indexing with a `VecRange` goes
    through `checkbounds` and `LinearIndices`, ~100 statements and ~370 line-table entries per
    access in the inferred code even under `@inbounds`. `_generic_kernel!` wraps the coordinate
    arrays of a `VecRange` call once (`_lane_coords(i, coords)`, the identity for an `Int`): a
    lane is one load or store at its first particle's address. 678 -> 574 MB. Not in `launch!`'s
    loops: a new `Coords` passed to each call there was written to the stack (+4-6% for small
    bunches); and no `GC.@preserve` around the loads and stores (as SIMD.jl): it made
    `integrate_steps!` keep GC roots (+4% instructions). Upstream: eschnett/SIMD.jl#173 removed
    the `LinearIndices` part (SIMD 3.9.0); the inlined `checkbounds` stays, so the wrapper is still
    worth 40 MB (with 3.9.0: 518 MB without it, 478 MB with).
  - Its bounds check is a call (`_check_lane`, `@noinline`), so its code is not stored with
    every access: every kernel and callback that runs in the SIMD loops must index under
    `@inbounds` (`@makekernel` does; `quadrupole_magnus6!` has its own, `_rk4_step!` inherits
    it, the entrance-time reads have it). A lane access with bounds checked would be a call (8x
    slower on a checked loop). Checked by redefining `_check_lane` at run time to record its
    callers (with a positive control) over the test suite and the SciBmad workload: none. -17 MB.
    `Base.@_propagate_inbounds_meta` in Magnus's generated code also inlines it (`@inline
    @generated` never did): +17 MB, so it got its own `@inbounds` instead.
  - KernelAbstractions on the CPU (PoCL) is launched through `Base.inferencebarrier` (GPU
    arrays directly): it was compiled into every CPU chain (`cpu_generic_kernel!`, Adapt). -44 MB.
  - Kernels that do not run the callbacks get the `Coords` without them (`_NoCallbacks`,
    `_without_callbacks`, `_kernel_coords`, `_kernel_tail` in `src/callbacks.jl`): the callbacks
    of an element hold its transforms, `g` and more, so every misaligned element compiled its own
    copy of every kernel. The integrators (`order_*_integrator!` via `integrate_steps!`,
    `rk4_kernel!`) get both. Both are built in `__generic_kernel_noramp!`, which has a GC frame
    anyway: built in the chain loop, the stripped `Coords` passed to kernels that are not inlined
    gave it a GC frame (+7% for one particle). A kernel that runs callbacks with the stripped
    `Coords` stops with an error (negative control: integrators or `rk4_kernel!` given it, with a
    4-step quadrupole). -27 MB. The chain loop calls each kernel itself, `_kernel_coords` and
    `_kernel_tail` only select its arguments: an `@inline` wrapper that made the call
    (`_call_kernel`, 540 instances) stored the inlined kernel once more per instance (-6.8 MB;
    1.13: -3.4 MB).
  - TPS and Dual coordinates (`Array`s on the CPU) call the step kernel in `integrate_steps!`
    (`_inline_step`): inlined, the kernel's code was stored once more in every `integrate_steps!`
    instance (MatrixKick with Dual{6}: 7,332 of 7,482 statements). -21.9 MB (1.13: -1.9 MB).
    Numbers, SIMD lanes and GPU arrays inline it as before (their machine code unchanged). ESR
    `find_closed_orbit`, `twiss` (default, `chrom=2`, `order=2`): minimum -1.0 to +0.3%, median
    -1.0 to +1.1%, first calls equal: a TPS operation is a call into GTPSA, a Dual one 5-7x the
    float work.
  - Kept: the native-width remainder loop (60 MB): without it Float64 bunches of 2-23 particles
    were 12-22% slower, Float32 bunches of 4-31 particles 61-129%, 100 particles 5/11%, ~1000
    particles 1-2% (LLVM's vectorizer has the same structure: vector loop, a narrower vectorized
    epilogue where its cost model sees a gain, scalar remainder). Dropped: SIMDMathFunctions
    without forced inlining (-23 MB): RF cavities 6-7% and large-angle bends 2-3% slower, and
    the called SLEEF functions round differently (VectorizationBase's fast-math flags).
  - What remains (Dec 13 2026, 1.10 image 452.8 MB with SciBmad#213; machine code 15 MB, the
    rest stored IR and metadata, 75% of the IR line tables: SciBmad `AGENTS.md`, "What a
    package image is made of"). BeamTracking's stored IR by coordinate type: `VecRange{8}` 43.7
    MB, TPS 40.8, `VecRange{2}` 36.1, Dual 35.1, scalar Float64 27.2, scalar Float32 14.1,
    `VecRange{16}` 11.3, `VecRange{4}` 10.6; by method `integrate_steps!` 33, `fringe!` 24.6,
    `mkm_quadrupole!` 23.7, `universal!` 18.5 (host side, per element shape). Base, Broadcast
    and StaticArrays specializations 55 MB (TPS 8, Dual 8, Float32 only 3, the rest 36). Each
    kernel is specialized per coordinate type, lane width and parameter shape (which
    parameters are `nothing`, `Val`s): per lane type `fringe!` has 16 instances, 6 without the
    `nothing`/`Val` distinctions, `mkm_quadrupole!` 12 (6), `integrate_steps!` 46 (38), so
    making absent parameters runtime zeros would save only ~5 MB per lane type and cost
    arithmetic. The large levers are the workload's coverage (each coordinate type it tracks
    adds a full kernel set: Float32 on the CPU ~39 MB, TPS ~49, Duals ~44 with their Base
    specializations), the remainder lanes (rejected above) and Julia >= 1.12 (330 MB for the
    same workload).
  - Chain building on the host (`universal!` of each element shape, run by `prepare` and by
    every plain `track!`) stored the helpers inlined into it once more per shape. Out of line
    now: `get_strengths`, `get_integrated_strengths`, `push(::KernelChain, kcall)` (Dec 13 2026,
    -10.6 MB on 1.10; ESR `prepare`, `find_closed_orbit`, `twiss` within 1%, plain `track!` of
    one particle within 1.5%, alternating fresh processes). Measured and not kept:
    `integration_launcher` and `hard_edge_params` out of line (another -3.8 MB) cost `prepare`
    3% (profile: the calls, and `make_kernel_call` no longer inlined into them); without
    `ker::K` `integration_launcher` was not specialized on the kernel function (an argument
    only passed on is not) and every call was dynamic: `prepare` +65%, `find_closed_orbit`
    +35%. Rebuilding only the calls that hold a `PreParameter` in `process_preparameters`
    (another -5.3 MB): `prepare` -8%, plain `track!` -3%, but `find_closed_orbit` +2-3%, and in
    9 of 72 `run!` signatures the chain is then copied by a `memcpy` call: left out.
- `run!` reads the coordinates with `getfield(bunch, :coords)`: through `Bunch`'s `getproperty` 
  (not constant-folded there) the `Coords`, with the callbacks in it, were boxed for every chain, 
  one allocation per element (6,276 per ESR turn; removing it made the prepared `track!` of one 
  particle 16% faster, SciBmad's `track` 19%). A prepared turn allocates a few times, independent 
  of the number of elements: check `@allocated` after changes on that path.
- A callback costs in every kernel, also where it does nothing, because its code is part of every 
  element's kernel: the exit callback runs after `integrate_steps!` returns, so what it is passed 
  (the fields of the `TrackPoint`) is kept in callee-saved registers across that call, and the 
  callback object is copied into the body `Coords` (captured Arrays also add GC roots to the 
  kernels and `launch!`). SciBmad's `track` callback keeps this small: pointer arrays 
  (`_PtrArray`, 4 fewer GC-frame slots per kernel, 16 in `launch!`) and the save out of line 
  without `p` (`transforms_out!` inline, nothing where the transforms are blank); ESR, one 
  particle: `track` over the bare loop ~12% -> ~3%. Check with `code_native` of 
  `_generic_kernel!`/`integrate_steps!` with and without the callback (instructions, stack 
  accesses, callee-saved register saves).

- Transcendental functions (`sqrt`, `sin`, `cos`, `sinh`, `cosh`, …) of a SIMD `Vec` run lane by 
  lane (not vectorized) and are slow per particle too. Where the argument is small, a Taylor series 
  in Horner form (`x*(one(x)/n)` folds to a constant of the number type) behind `all(abs(x) < r)` 
  (one compare, plus one reduction for a `Vec`; a plain branch per thread on GPUs) is faster and as 
  accurate: `sincos_quaternion` (MatrixKick, spin) through x^10 for |x| < 1, 0.76 eps max vs 1.35 
  for the functions, derivatives 3e-16 vs 1e-8 (the old small-x branch). Gain: ESR prepared 
  1000 particles 217 -> 163 ms, the benchmark's 1-particle setting 1.80 -> 1.30 ms; compile time 
  unchanged; Float32 and Metal errors statistically unchanged (RMS over 100 particles). Test the 
  series against BigFloat with a negative control on a coefficient whose term is above round-off.
- The exact bend (`bend_kick.jl`) uses `asin_s`, `sincos_s`, `sin_s`, `atan2_s` (`math_simd.jl`), 
  series for floats and `Vec`s of them only (TPS and Duals keep the functions): ESR prepared 
  10-1000 particles 8-10% faster, one particle unchanged within noise (A/B with a series for `Vec`s 
  only: same); Float64 results change by 4e-15 after 2 ESR turns; Metal and CPU agree better 
  (same polynomial instead of two math libraries). Without 64-byte lanes the gain is about half 
  of the first round's (-15%), where the per-lane functions cost more.
- The series' branch on GPUs: a GPU group (warp) pays both paths only if its particles straddle 
  the threshold. The arguments are nearly the same for all particles: `k1 s^2/(4(1+δ))` in 
  MatrixKick (differs by δ ~ 1e-3), and in the exact bend px/pt (asin), the bend angle per step 
  plus ~px (sincos, spin) and ~x/L (atan2). A group splits only if `k1 s^2/4` is within ~0.1% of 
  1, or the bend angle per step within ~1e-3 of 0.1 rad. Measured on Metal (10^7 threads x 100 
  evaluations, Float32): `sincos_quaternion` uniform small arguments 2x faster, uniform large +4%, 
  alternating per thread (worst case, every group split) +20%; bend series with uniform arguments 
  10-20% faster than the functions (asin 13.8 vs 15.2 ms, sincos 14.8 vs 17.5, sin 12.9 vs 16.4, 
  atan2 13.7 vs 16.3). ESR on Metal is dominated by the ~4900 kernel launches per turn (10^4 and 
  10^5 particles take about as long): fusing launches would be a separate project.
- Apply the series to all floats, not only to SIMD `Vec`s: they are faster on every path. Without 
  explicit SIMD (`use_explicit_SIMD=false`, plain loop) ESR prepared 1000 particles 272-286 -> 
  207 ms (-25%), one particle 0.61 -> 0.53 ms: the compiler did not vectorize these kernels before 
  either (the calls to sin, asin, sqrt prevent it), and the series beats the scalar functions. With 
  SIMD 221-228 -> 149 ms (-33%, both series). SIMD lanes and the scalar loop do not give bitwise 
  equal results anyway (ESR 3 turns: 1.9e-13 Float64, 2.7e-5 Float32 without the series; the same 
  with them), so restricting the series to `Vec`s would not make them consistent either.
- Tried and rejected (no measurable gain, 2 A/B runs with and without SIMD): `sincu`/`sinhcu` 
  returning the series without evaluating `sin(x)/x` when all arguments are small 
  (`all(small) ? s : vifelse(...)`); the first round measured -3% before the bend series. TPS do 
  not use this `sincu`: BeamTracking extends `GTPSA.sincu`, whose `TPS` method is more specific.
- SIMD lane width (under evaluation, Nov 2026): 64-byte vectors (`max(native, 64 ÷ sizeof(T))`, 8 
  Float64 / 16 Float32) instead of the native width. Apple M4 (native 2 Float64, 4 Float32), ESR 
  prepared: Float64 1000 particles 146-151 -> 74 ms (2.0x), 100: 14.5-15.1 -> 8.2; Float32 1000: 
  67-68 -> 36 ms (1.86x). Alone it is slower when many particles are left for the scalar remainder 
  loop (Float32 4-15 and 31 particles up to 1.9x slower, Float64 2-7 up to 1.35x), so the remainder 
  first goes through native-width vectors: then every count is at least as fast as the native 
  width. Cost: a third compiled variant of every kernel chain (first `track!` on ESR 4.8-5.0 -> 
  6.1 s). x86 not measured: x86 Julia under Rosetta cannot load the arm64 GTPSA_jll override, 
  and Rosetta timings would not show native x86 anyway. Register budget: AVX2 holds as many 
  64-byte vectors (16 x 32 B) as NEON (32 x 16 B), AVX-512 is unchanged (native 64 B), SSE-only 
  CPUs hold half. Batching (`lane2vec`) works for any width.
  A/B script for another machine: `~/scibmad-benchmarks/lane-width/` (`run_lanes.jl`; with 
  `-C haswell` an AVX-512 machine runs AVX2 code, and HostCPUFeatures reports the AVX2 width 
  because it follows Julia's CPU target). GitHub's ubuntu runners (Benchmark.yml) are x86 too.
  Don't use `-C haswell` under WSL: it recompiles every package for that target and killed WSL 
  (and HostCPUFeatures warned it kept stale feature flags).
  Measured on x86 (the maintainer's laptop under WSL; Julia sees AVX2, native 4 Float64 / 8 
  Float32), best of 2 runs: Float64 1000 particles 151 -> 122 ms (1.24x), 100: 16.0 -> 13.7; 
  Float32 1000: 65 -> 48 ms (1.35x), 100: 9.8 -> 8.0; 1-31 particles equal within noise or faster 
  (largest slowdown +5% at Float32 9 particles; the two native runs differed by up to 20%).
  Further checks (Apple M4): results bitwise equal to the native width in all 38 bitwise cases 
  (vectors of any width compute lane by lane the same; only the scalar loop differs, which the 
  native-width remainder avoids); with 8 threads equal or faster at every count (10^4 particles 
  261-271 -> 158-161 ms); both full test suites pass. SciBmad precompile workload: 153 -> 158 s, 
  peak memory 10.7 -> 12.9 GB, binary 391 -> 459 MB (each kernel chain compiled for 3 variants). 
  Unrelated finding: `use_cpu_multithreading=true` costs ~42 ms per ESR turn below ~256 particles 
  (the `Threads.@threads` overhead per element; one particle single-threaded takes 0.5 ms).
  Portability: AVX-512 and SVE-512 are unchanged by construction (native = 64 bytes); not 
  measured: SVE-256 (Graviton 3, like AVX2), SSE-only x86 and the generic 16-byte targets (half the 
  register budget of NEON/AVX2 for these vectors).
- `benchmark/benchmarks.jl` has prepared tracking (`SUITE["esr prepared"]`, Float64 and Float32, 
  1/2/10/15/100/1000 particles; only on revisions that have `prepare`) and counts that do not 
  fill the SIMD vectors (2, 10, 15; Float32 15). `test/performance_test.jl` checks that prepared 
  tracking allocates about once per element independent of the particle count (4891 on ESR vs 
  81438 for `track!`) and that one particle takes < 0.4x `track!` (0.14x on Apple M4).
- `_track!` is dynamic; `universal!` is behind a `@noinline` function barrier. Anything fixed for 
  a whole `track!` call that changes types crosses the barrier as a `Val`, built once per call. 
  Never build `Val{runtime_bool}()`: use `cond ? Val{true}() : Val{false}()`.
- Per-element settings that change types cross the barrier as **type parameters of a struct that 
  already crosses it**, with a `getproperty` returning the type parameter, so call sites stay 
  unchanged and constant-fold: `fringe_at`, `rad_damping`, `rad_fluctuations` (`_SliceUniversalParams`), 
  `order`/`opt_scheme`/`use_newton` (the tracking methods in Beamlines), slice flags.
- In the dynamic layer every call on an untyped value is a dynamic dispatch, and its cost depends 
  on the method table (`in(::Type, ::Any)` was extremely slow). Type-assert values of known type, 
  and prefer `isnothing(x)` over calling functions on `nothing`.
- Never construct structs with many type parameters from untyped values, or use `@kwdef` keyword 
  constructors, in the dynamic layer: pass values positionally across the barrier.
- `ele.X` on a `LatElement` costs ~40 ns (it hashes `Type` keys, twice for `InheritParams` 
  children; every element in a `Beamline` is such a child). Don't use it per element in hot paths.
- A conditional `push` on a runtime value makes a union of `KernelChain` types; don't stack them. 
  Small `Union{Nothing,T}` are fine but multiply: 4–6 in one tuple is past union splitting.
- Both sides of ternaries/`ifelse` must have the same type (`zero(eltype(kn))`, not `0`). With 
  `TimeDependentParam`s they cannot (every operation is a new type): a broadcast `ifelse` over 
  per-order flags then builds its element type at runtime (~2 µs on 1.10, ~7 µs on 1.13 per 
  `get_strengths`), so `get_strengths` branches when all orders agree. In 
  kernels, values derived from the particle time are `SIMD.Vec`s: don't mix a scalar and a `Vec` 
  in one `ifelse` (a union that allocates per particle), and keep normalized strengths scalar.
- `TimeDependentParam{F}`: every operation gives a new concrete type. Use `<:TimeDependentParam` 
  in `::Type{…}` signatures; declare locals that get several such values as `TimeDependentParam` 
  (not `eltype(kn)`); build arrays with `T[T(x) for x in a]`, not `T.(a)` (broadcasting narrows the 
  element type).
- Kernels must not allocate, and must not loop over heterogeneous tuples with runtime indexing.
- **Compile time and code size.** The kernels (`@makekernel`) and the helpers they call are 
  `@inline`, so each is compiled into every call site, in every kernel chain type, for every 
  coordinate type (explicit SIMD and scalar paths, Float32, Dual, TPS with `@FastGTPSA`). Never 
  write the same kernel call several times in a row: loop over a tuple of what changes instead, so 
  there is one call site. The integrators used to write out every substep (up to 70 copies of the 
  kernel for order 10), which made the SciBmad precompile workload take 167 s and 12 GB of memory 
  and produced a 745 MB binary; with `integrate_steps!` (one call site, not inlined, so shared by 
  all chains) it is 72 s, 8.6 GB and 315 MB, the first `track!` through ESR compiles in 4.5 s 
  instead of 7.8 s (20 s → 4.6 s for a line with every tracking method), bitwise identical and 
  equally fast with explicit SIMD and on Metal.
- Removing `@inline` from the kernels themselves was tested (old PR #365 and again): the scalar 
  (no explicit SIMD) path becomes 2x slower and the explicit SIMD path ~7% slower, so the kernels 
  stay inlined. Without explicit SIMD the single call site costs ~10% on ESR (its alternating 
  quadrupoles; sextupoles and single quadrupoles got faster); writing the last step separately 
  only recovers part of it and costs compile time, so it was not done. `launch!` must stay 
  `@inline` (~1 ms per ESR turn otherwise).
- **Function arguments of non-inlined methods:** Julia does not specialize on a `Function` 
  argument that is only passed on or splatted (`ker(i, coords, params...)` is not a direct call); 
  it compiles the method for `::Function` and dispatches dynamically, here per particle (allocations 
  per particle, ~2x slower). Declare such arguments `ker::K` with `where {K}`. Inlined methods are 
  not affected, which is how it stays hidden until something is not inlined. The allocation test 
  in `test/performance_test.jl` (1 vs 100 particles, with and without explicit SIMD) catches it.
- **Julia 1.10 explicit SIMD codegen bug (x86-64 segfault, fixed in 1.11):** copying scalar fields 
  of an argument (e.g. the kernel chain, 8-aligned) into a tuple that contains a `Vec` gives the 
  load the destination's alignment (`emit_memcpy_llvm`, "memcpy_refined"); two merged `double` 
  copies become `movaps xmm, [arg+8]`, which faults when the argument is 16-aligned. aarch64 does 
  not fault on misaligned loads, so it only shows on x86 CI, and whether it faults depends on field 
  offsets (it can appear or vanish with unrelated changes). `_reg` (`src/time.jl`; the identity on 
  1.11+) rebuilds bits values from registers; the leaves of `teval` and `beval` go through it, so 
  per-particle time and batch evaluation are safe with explicit SIMD. **Any new code that builds a 
  tuple of per-particle `Vec`s together with scalars from kernel arguments must do the same.** 
  `RefState`'s `beval` copied `step0` and `n_steps` (Ints) directly: x86-64 CI segfaulted in
  `batch_test.jl` on Julia 1.10 (Linux and Windows, AVX2; not under Rosetta, which has no AVX);
  they now go through `_reg` too (Nov 30 2026).
  Base-only reproducer: `consume((x::NTuple{4,VecElement{Float64}}, args[2], args[3]))` in a 
  `@noinline` function with `args::NTuple{3,Float64}`; `code_native` on x86 shows 
  `movaps xmm0, [rdi + 8]`, and `movups` with the fields `bitcast` (as `_reg` does).
- KernelAbstractions 0.9 and 0.10: in 0.10 `GPU` is a deprecated alias of `Backend` and `CPU` is a 
  `Backend` (PoCL). Dispatch GPU paths on `::Backend` (the `::CPU` methods are more specific); a 
  "GPU" check is `!(backend isa CPU)`.
- **Quadrupoles and straight dipoles in any orientation (Nov 30 2026).** MatrixKick no longer
  rotates into the quadrupole's frame (it used `k1 = sqrt(Kn1^2 + Ks1^2)`, `tilt1 = atan2(Ks1,
  Kn1)/2`): an upright one with Kn1 < 0 was rotated by π/2, and cos(π/2) = 6.1e-17 coupled the
  planes (7.8e-17 per magnet, 5.5e-15 in a FODO one-turn matrix; at nearly equal tunes this mixed
  the modes, and parametric derivatives of β were off by up to 5e16, SciBmad `AGENTS.md`), and
  the map was not analytic at zero strength (GTPSA ended the process in sqrt(0), ForwardDiff
  gave NaN). Now `mkm_quadrupole!(…, k1, ks1, …)`: `ks1 = nothing` for an upright quadrupole,
  tracked plane by plane with the signed `k1` (`quadrupole_matrix!`'s `focus` swaps were wrong
  for k1 < 0 and are gone: `sincos_quaternion(x)` continues to sinh/cosh for x < 0, so the same
  formulas serve both planes and signs; the branch was dead before, its only caller passed k1 ≥
  0). Skew or tilted: the coupled solution with K = [k1 -ks1; -ks1 -k1] (px' = -by, py' = bx),
  whose matrix functions are E(q) I + O(q) X since X² = q I (`quadrupole_functions(q)`: series in
  q for |q| < 16, closed forms above; ≤ 5.9e-16 relative against BigFloat for q in [0, 1000]);
  the spin kernel uses by = k1 x - ks1 y, bx = ks1 x + k1 y. Upright is decided as
  `no_skew_dipole` does, from the strength or the stored skew strength and tilt, so prepared and
  plain tracking agree for `PreParameter`s; `exactly_zero` (utils_bl.jl) is `==` except for a TPS
  (`isequal`: a knob at zero compares equal to 0 with `==`). `no_skew_dipole` uses it too: a TPS
  knob on a bend's skew dipole at zero was dropped silently (the bend kernel leaves the dipole
  of `kn`/`ks` out), now it is the error. Straight BendKick (no `BendParams`) with a normal dipole
  passes the signed `Kn0` without rotation (`exact_bend!` takes either sign and is analytic at
  0); a skew dipole is still rotated (`tilt0 = atan2(ks, kn)`, `Kn0 = sqrt`): non-analytic at zero
  field and inexact; a rotation-free exact uniform-field solution for any direction is not
  written. Verified: focusing upright quadrupoles (Float64, Float32, spin) and curved, positive
  and skew straight BendKick bitwise unchanged (35-case suite); defocusing/skew/tilted at
  round-off (1e-17 on 1e-3, spin 1e-15); the Bmad skew-quadrupole map (10th order) 4.66e-10 old
  and new (sign of ks1 flipped: 1.0); tilt1 = π/2 equals -Kn1 (4e-19), tilt1 equals the
  alignment tilt (2e-18, spin 2e-16; opposite tilt 2e-4); general path with ks1 = 0 equals the
  upright one (4e-19); derivatives at zero (Kn1, Ks1, tilt1, BendKick Kn0; TPS and Dual) equal
  central differences; symplectic; SIMD lanes with q = 0, small, > 16 equal each particle alone;
  Float32 against Float64 on a quadrupole line 1.4e-8 -> 1.9e-9. Test file
  `BeamlinesExt/beamlines_orientation_test.jl` (on the old code 10 of 47 fail, 2 error).
  Speed (prepared ESR, M4, min of 2 alternating): 1/10/100/1000 particles 0.404/1.09/7.97/72.6 ->
  0.375/1.03/7.21/68.7 ms, Float32 1000 35.2 -> 33.5; 100 tilted quadrupoles 1000 particles 8.0
  -> 6.2 ms (spin 30.5 -> 27.6); first `track!` unchanged within its spread (5.6-6.7 s).
  Why two paths (measured): all quadrupoles through the coupled solution is equal within ±3% for
  floats (ESR prepared 1-1000 particles, Float32, spin) but much slower for TPS: ESR order-2
  one-turn map 83 -> 139 ms, `twiss` 214 -> 253 ms, `chrom=2` 637 -> 761 ms (TPS uses GTPSA's
  native `sincosq` in `sincos_quaternion`; the coupled solution needs the Horner series).
  TPS through skew/tilted quadrupoles: the coupled solution was +25%/+60% (orders 2/3) against
  the old rotation; number constants for TPS series (`series_one`: `one(q)/n` was a constant TPS,
  bitwise the same product), `@FastGTPSA` on the series and shared products brought it to +7-10%
  (0.5 µs per series at order 3; built from `sincosq` at ±√q instead, the odd parts would cancel
  to ~eps/λ). ESR (no skew quadrupoles) with TPS: one-turn map 92 -> 83 ms, `twiss` -3%.
  Knobs at zero on tilts (Nov 30 2026): every rotation skip (`ntilt == 0`, `tilt0 == 0`, `tilt
  == 0` in BendKick, Exact, Implicit) is `exactly_zero` now; a TPS knob on a bend's `tilt_ref` or
  a straight dipole's Ks0 at zero had derivative 0 (ForwardDiff and differences right). Implicit
  is the same one-line change but not tested (it needs a four-potential bend field). Straight
  BendKick: a normal dipole is pushed with `kn`, `ks` as they are (own call site), a skew one
  with `atan2` (was `atan`, which has no method for TimeDependentParams: a time dependent
  straight dipole failed in BendKick for any number type; Float32 now works too). Tests: "Time
  dependent and batched strengths" (constant-valued TD strengths equal constants, Float32; a
  strength changing sign between particles, upright -Kn1(t) = coupled Kn1(t) at tilt π/2;
  batched dipole signs and tilts vs alone) and the prepared test's unnormalized skew, tilted,
  negative quadrupoles and straight dipoles (deciding upright from the strength alone: 3 fail).
  Open (Beamlines): `isactive(::RFParams)` is `voltage != 0`, so a TPS knob on a voltage at zero
  switches the cavity off (derivative 0).
- `get_strengths` is `@inline` on purpose. Kernel setup runs once per element; it matters for many 
  elements with few particles (rings), kernels matter for many particles.

## Verification

### Correctness

- **Bitwise checks against the previous state:** a script that tracks a fixed bunch, e.g. 
  `v0 = [1e-3 1e-4 -1e-3 2e-4 1e-3 1e-4; -2e-3 0 1e-3 -1e-4 0 -2e-4]`, two turns through 
  ESR (`include("test/lattices/esr.jl")`) in Float64 and Float32 and as positrons; through a ramped 
  ring (`E_ref = E*(1 + a*Time())`) for both species with `ramp_update_each_particle` false and 
  true; and through short lines with time dependent strengths (uniform, mixed normalized/unnormalized, 
  mixed integrated, with DriftKick and MatrixKick); plus the cavities of 
  `test/lattices/sagan_cavity_lat.jl` and the batch tests when relevant. It `serialize`s every 
  `(coords.v, t_ref)` to a file given as argument. Run it before (`git stash`, or `git stash push -- <dir>`, 
  then `git stash pop`) and after, and compare with `isequal` per case. Commits by the maintainer 
  between rounds are the "before" state.
- **Equivalence tests** are the strongest physics checks, e.g. `test/BeamlinesExt/beamlines_slices_test.jl`: 
  an element with `n_slices = k` tracks bitwise like k elements of length `L/k`; a misaligned 
  element like adjusted halves; s/t-dependent fields like elements with shifted fields; a tilted 
  electric dipole with a rotated particle like an untilted one. Explain any non-bitwise residual 
  (e.g. differently rounded lever arms: a few ulps of `L`) and include a negative control.
- Tests in `test/` are grouped in `test/runtests.jl` (`TEST_GROUPS`); every `*_test.jl` file must 
  be in a group. Inside a `@testset`, nested functions share its locals, so don't reuse names.

### Performance

- Benchmark: ESR (`include("test/lattices/esr.jl")`, `ring`, 4,891 elements), 1 and 10 particles, 
  after a first `track!` so the Bunch has its reference. Timings drift ±0.5 ms between processes: 
  alternate A/B runs (`git stash`/file swaps) at least twice, use the minimum.
- Identical code compiled as separate types differs by up to 7-10% (code placement), and absolute 
  times of the same code drift 5-8% between sessions: compare only runs alternated within one 
  session, report mean ± standard error (8 fresh processes per side resolve ~1%), and call 
  differences under 2σ not established. Variants that can be loaded together (e.g. callbacks) 
  are compared in one process with several copies each (distinct wrapper types, interleaved in 
  random order): about a minute instead of 20 for fresh processes. Check that no other process 
  uses a core (a hung process once ran through a day of benchmarks).
- Tools: split the cost into unpacking ("front") and chain building plus kernels ("back") by 
  redefining `universal!` with the same signature as a no-op; `Profile` flat output with `C=true`, 
  attributing `ijl_apply_generic` samples to the first Julia caller to find dynamic dispatch; JET 
  `@report_opt target_modules=(ext, BeamTracking) universal!(…)` with real arguments per element kind.
- `test/performance_test.jl` (core group) has the hardware-independent regression checks: 
  allocations of `track!` independent of the number of particles, allocation upper bounds per 
  Julia version (update them when allocations drop or for new Julia versions), JET `@test_opt` on 
  a drift's `universal!`, and timing ratios on the same machine. It cannot catch a uniform slowdown 
  with unchanged allocations; that needs a same-machine comparison of absolute timings:
- Compile cost (for changes to inlining, kernels or the kernel chain): the time of the first 
  `track!` in a fresh process (ESR, and a line with every tracking method), and the SciBmad 
  precompile workload with `precompile_workload = true` in a separate environment whose compiled 
  caches go to a scratch depot (`JULIA_DEPOT_PATH=<scratch depot>:~/.julia`, delete 
  `<scratch depot>/compiled` before each run), under `/usr/bin/time -l` (wall time, maximum 
  resident set size) plus the size of `compiled/v1.10/SciBmad/*.dylib`. Do not turn the workload 
  on in the environments used otherwise.
- `benchmark/benchmarks.jl` (`SUITE`, BenchmarkTools) and `.github/workflows/Benchmark.yml` 
  (AirspeedVelocity.jl: PR vs base on the same runner, results in the job summary). Locally: 
  `include("benchmark/benchmarks.jl"); run(SUITE)`.

## Beamlines facts

- Tracking methods live in Beamlines and hold only integrator settings: `DriftKick`, `MatrixKick`, 
  `BendKick`, `SolenoidKick` (`order`, `opt_scheme`), `Implicit` (also `use_newton`), `Exact`, 
  `SaganCavity`, `RK4`. There is no default: kind constructors choose one (Solenoid/RFCavity/
  CrabCavity → SolenoidKick, SBend → BendKick, Quadrupole → MatrixKick, Sextupole/Octupole/
  Multipole/Drift/kickers → DriftKick, Marker/BPM/Patch/Map and zero length → Exact, 
  BeamBeam → Implicit).
- Element settings in `UniversalParams`: `n_steps`/`ds_step` (per slice, one independent 
  variable), `n_slices`, `fringe_at`, `fringe_in`, `fringe_out` (`Union{Nothing,HardEdge}`, the
  models; `fringe_at` the ends that use them), `rad_damping`, `rad_fluctuations`; IBS in 
  `IBSParams` (`ibs_model::IBSModel.T`). Setting `L = 0` switches to `Exact()`.
- Every element in a `Beamline` is an `InheritParams` child of the element it was made from. 
  Setting a property on a child writes to the shared parent; only a group put in the child's 
  `pdict` overrides.
- `BMultipoleParams{T,N}` stores `SizedVector`s with one eltype for all strengths and tilts, so 
  once one is a `DefExpr{T}`, the constant ones are wrapped as `DefExpr`s of the promoted type. 
  `DefExpr(f)` infers `T` with `Base.promote_op` (so `DefExpr(()->a)` with a non-`const` global `a`, 
  or `DefExpr(c->c.k)`, is a `DefExpr{Any}`, and makes them all `DefExpr{Any}`); with an explicit 
  `DefExpr{Float64}(…)` (or an inferable return type) they are all `DefExpr{Float64}`. `deval` of 
  a group with `DefExpr`s builds a new group (copying such arrays); of a group without any, it 
  returns the group itself (statically for concretely typed fields, by an `isa DefExpr` check for 
  untyped ones), so never mutate a `deval`ed group.
- `rawget(ele_or_group, key)` (exported, like `deval`) returns an independent variable as stored 
  (e.g. the `DefExpr`), defined per parameter group with a default for `AbstractParams`; dependent 
  ones (e.g. `Kn1L`/`Bn1` when `Kn1` was set last, `ds_step` when `n_steps` was set, `E_ref` when 
  `p_over_q_ref` was set, `s`) error and name the independent variable. A raw dependent quantity 
  would be stale as soon as another independent variable it uses changes (e.g. `p_over_q_ref` for `Bn1`).
- Energy conversions (`E_to_R`, `R_to_v`, `pc_to_R`, delta conversions, …) are in Beamlines 
  (unexported). BeamTracking only has `beta_gamma_to_v`.
- AtomicAndPhysicalConstants: `gyromagnetic_anomaly` is `NaN` for atomic species (spin tracking 
  gives NaN); `Species` equality compares every field.

## Status (Nov 2026)

The restructured extension (`n-slices`), Beamlines 0.12 and `followups2` (Float32 time dependence 
and batches, also on Metal; Dual/TPS element lengths; one RF phase convention for all cavity 
methods) are merged. Branch `noinline2`: integrators with one kernel call site (`integrate_steps!`, 
see "Performance rules"); it replaces the old `noinline` branch (PR #365).

ESR, Julia 1.10, Apple M4, per turn (Nov 2026, branch `prepare`): `track!` 1 particle 3.2 ms 
(3.26 MB allocated); prepared (`prepare`, as SciBmad's `track`/`dynamic_aperture` use it) 1/10/
100/1000 particles 0.50/1.3/8.0/75 ms (Float32 1000: 36 ms), ramp 1.0 ms, per-particle ramp 1.7 ms 
for one particle. Older: `main` 18.8 ms → 3.9 ms (`noinline2`)

Open items:
- SaganCavity does not support a ramped reference (`rf_step_calc` rounds a time dependent 
  `omega`, and the reference energy change between Beamlines would need ramp semantics).
- Further compile-size reductions (not done): every kernel chain is compiled twice for primitive 
  types (explicit SIMD loop and the scalar remainder loop); the remainder could use a masked SIMD 
  step. Of the 315 MB SciBmad binary, at most ~70 MB is tracking code (with no kernel inlined at all 
  it is 245 MB), the rest is SciBmad's own workload.
- Radiation fluctuations (`rad_fluctuations`) allocate 4 times per particle without explicit SIMD 
  (also on `main` before `noinline2`).
- Remaining unpacking costs (ESR profile, before `_whole_element`, which removed most of the first): the `_SliceUniversalParams` construction (dynamic 
  type with runtime type parameters) ~11%, data-dependent unions after the barrier ~6% (fixing 
  them must not slow down general multipoles), the barrier dispatch ~5%. `deval` of a parameter 
  group without any `DefExpr` returns the group itself (~4 ns; it used to rebuild it, 50 ns for 
  `UniversalParams` and array copies for `BMultipoleParams`).
- Per-particle ramp: mostly per-particle evaluation of time-function chains. Making all strengths 
  one common `TimeDependentParam` type halves setup but makes normalized strengths `Vec`s in the 
  kernels (30% slower for 1000 particles), so it was not done.
- Possibly: error in `resolve_reference!` for spin tracking of species with a `NaN` anomaly.
- The pre-restructuring code differs from the current one by ~2e-10 after one ESR turn from a 
  nonzero start: only in the RF cavities, which it integrated at order 2 (`SciBmadStandard`); 
  `RFCavity` now defaults to `SolenoidKick` (order 4). With `DriftKick(order=2)` the results are 
  bitwise equal; order 4 is converged to ~1e-17 per cavity, order 2 was off by ~1e-11.
