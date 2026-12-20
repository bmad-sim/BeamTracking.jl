# Performance rules

Part of the BeamTracking agent guide: `AGENTS.md` at the top of the repository is the core that
every session loads (with `../SciBmad/AGENTS.md`); this file is read when working on anything on the tracking hot path, the SIMD lanes, GPU launches, compile cost or the package image size.
Sections quoted by name are in the core, in another file of `agents/`, or in SciBmad's guide.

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
  - New kernel argument types reach inference through the dynamic `push(kc::Any, kcall)` calls of
    `universal!` (Dec 15 2026, the exact bend's constants, `kernels.md`): on Julia 1.13 that stored
    ~2000 more code instances (+2.0-2.9 MB: `push` inferred with an unknown chain, `num_lower` and
    `map` over abstract types, GPUCompiler/LLVM), on 1.10 nothing; behind `Base.inferencebarrier`
    (the call was dynamic already) neither image changed. Check new types on both versions, with
    instance counts per method (PkgCacheInspector; v1.3 for 1.13), not only stored bytes.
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
  accurate: `sincos_quaternion` (MatrixKick, spin) through x^10 for |x| < 1 (now through x^9, 
  shared with `sincos_quaternion_pm`, see below), 0.76 eps max vs 1.35 for the functions, 
  derivatives 3e-16 vs 1e-8 (the old small-x branch). Gain: ESR prepared 
  1000 particles 217 -> 163 ms, the benchmark's 1-particle setting 1.80 -> 1.30 ms; compile time 
  unchanged; Float32 and Metal errors statistically unchanged (RMS over 100 particles). Test the 
  series against BigFloat with a negative control on a coefficient whose term is above round-off.
- `sincos_quaternion_pm(x)` (Dec 14 2026, not bitwise): the upright quadrupole body needs the
  series of x and -x (both planes). With s(x) = 1 + x*(-1/3! + x*R(x)), R(x) = R_e(x²) - x*R_o(x²)
  (through x^9; c(x) alike), x and -x share the even and odd parts of the tails, and only the last
  two Horner steps are per sign: 1 multiply and 24 `muladd`s for both instead of 120 multiplies and
  adds (`sincos_quaternion` takes its first two outputs: 19). Against BigFloat, |x| < 1 (26000
  arguments, dense near ±1; sample maxima), max ulp of s(x), c(x), s(-x), c(-x): Float64
  0.85/1.04/0.86/1.04 -> 0.70/0.79/0.69/0.78, Float32 0.85/1.04/0.84/1.00 -> 0.69/0.77/0.69/0.75.
  Second derivatives (nested Duals) of c(x) 3.2e-16 -> 6.6e-16 relative (the omitted x^10/20!;
  first derivatives 2.2e-16). `muladd`, not `*` and `+`: unfused, the same series is
  0.82/0.98/0.80/1.03 (Float32 0.81/1.01/0.79/1.05); Metal fuses it too (on an M4 the series
  equals the CPU's at all but 7 of 22000 arguments). Splitting all of it (s(±x) = E(x²) ∓ x O(x²))
  is no cheaper (25 operations) and 1.2-1.4 ulp in c(x): the rounding of the 1/2 in O. LLVM may
  also split a `muladd` (the SLP vectorizer computes x*R_o once for both signs: an `fmul` and an
  `fadd`/`fsub` in the native code of the scalar Float32 instance on 1.10 and 1.13, also Float64
  on 1.13; scalar and SIMD lanes differ at 19 (Float32) and 10 (Float64, 1.13) of 26000
  arguments, all within 0.8 ulp). Instructions (ESR instances, 1.10, M4): `quadrupole_matrix!`
  -31%, `quadrupole_magnus6!` -26%, `mkm_quadrupole!` -20% (TPS -3.5%), `expq` -21 to -25%, all
  BeamTracking instances -2.7%; ESR prepared 1000 particles ~10% faster (Float64 and Float32;
  shared machine, 2 alternating runs), one particle and TPS unchanged within noise. ESR Float64
  moves ≤ 2.8e-15 in 2 turns, ≤ 2e-14 in 100 (alive particles; spin q ≤ 2.4e-14 in 2, 3.7e-13 in
  100); Float32 v ≤ 5.4e-7, spin q ≤ 9.2e-6 (2 turns, 37 particles); Float32 against Float64
  unchanged (new/old RMS error 0.82-1.24 after 2 turns, 0.96-1.05 after 100, 5 bunches of 100;
  spin q max 1.70e-4 -> 1.65e-4, RMS 3.16e-5 -> 3.07e-5); Metal Float32 against CPU Float64 with
  losses (27-44 of 100 lost, chaotic, 5 bunches) new/old RMS 0.29-1.92, CPU 0.03-1.34: no
  systematic change; TPS bitwise (`sincosq`).
- Float32 and Float16 (also in `Vec`s and Duals, nested ones since Dec 15 2026, whose second
  derivatives stay within 2.0 eps32 of BigFloat; `base_type(eltype(x))`, folded at compile time)
  take that series only through x^6
  (Dec 15 2026): 19 operations for both signs instead of 25 (`sincos_quaternion` 13 instead of
  19); the Float64, Dual{Float64} and TPS instances keep the same typed code. (Float16 ran only
  through x^3 in s and x^4 in c before and after: o/n! is 0 for n > 8.) Over every Float32 x in
  [2^-12, 1) and -x (1e8 arguments) the maximum errors are those of the full series:
  0.706/0.805/0.613/0.782 ulp for s(x), c(x), s(-x), c(-x), Dual{Float32} first derivatives
  1.15/0.80/1.04/1.00 eps (also unfused: 0.84/1.09/0.67/1.04 ulp). The results differ from the
  full series at ~650 of these arguments, none with |x| ≤ 0.117 (all of ESR's) when each is
  compiled alone; inlined elsewhere LLVM may fuse the `muladd`s differently (in a threaded test
  loop old and new differed at ~4800 such arguments, ≤ 0.53 ulp), so this does not imply bitwise
  tracking. ESR Float32 tracked bitwise as before (100 turns, 1.10 and 1.13, M4; also the 125
  cases of the bitwise suite and Metal). Shorter is worse: s through x^5 0.712 ulp in s(x); c
  through x^5 values fine but c'(x) 0.80 -> 0.92 eps; c through x^4 5.4 ulp. Instructions (ESR
  instances, 1.10, M4): Float32 `quadrupole_matrix!` -7.1%, `quadrupole_magnus6!` -4.5%,
  `mkm_quadrupole!` -3.4%, `expq` -15 to -18%, `sincos_quaternion` -23 to -27%; Float64
  instances the same (±1 `movk`, `stp`/`str` pairing).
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
  atan2 13.7 vs 16.3).
- ESR on Metal (Apple M4, Metal.jl 1.13, Float32, Dec 14 2026) is compute bound, not launch
  bound: a launch costs ~1.8 µs (the 4891 chains of a turn ~9 of ~50 ms per turn); 10^3 and 10^4
  particles take the same ~48 ms per turn, the serial latency of one GPU thread through a turn
  (one particle on the CPU, Float64: 0.47 ms); the fringed magnets are 85% of the GPU time. So the
  lever on GPUs is the kernels' efficiency (registers, the non-inlined `integrate_steps!` as a
  device call, spills), not fewer launches (not investigated yet). Fusing the launches was
  measured with a prototype (the chains' arguments in one device array per chain type, ESR has
  only 8 types, and an Int32 program of (type, index) run by a `@generated` dispatch in one
  kernel): bitwise equal to the separate launches, compiles no slower, 2-3% faster up to 10^4
  particles and 4-9% slower at 10^5-10^6 on Metal; the same interpreter on the CPU 13% slower.
  On CUDA (A100, Dec 14 2026) also bitwise equal: Float64 23-27% faster at 10^3-10^4 particles
  but 82-104% slower at 10^5-10^6 (the fused kernel takes the registers of the heaviest element,
  144 vs a median of 85), Float32 5-15% faster and 90-115% slower. Not adopted (maintainer):
  SciBmad#205 closed.
- ESR on CUDA (A100, Dec 15 2026, ncu): 10^4 particles are launch bound (~7 µs per launch, ~35-50
  of 62 ms per turn); at 10^6 the time per type (Float64) is quadrupole 30%, bend 25%, drift-like
  18%, sextupole 18%, thin multipole 11%. No register spills, but the device functions that are
  called, not inlined (`integrate_steps!`, `fringe!`, `normalized_field`, the series), get their
  arguments and reach the coordinates through local memory: stack frames of 112-328 B per thread,
  the thin multipole wrote 58.6 MB to DRAM per launch where 17 are needed. So `_launch_KA!`
  compiles CUDA kernels with `always_inline` (a backend field; CPU and Metal backends have none):
  Float64 10^4 / 10^5 / 10^6 particles -8.6 / -21 / -26%, Float32 -18 / -36 / -49% per turn, the
  first compile +0.7 s, registers lower (bend 148 -> 108); not bitwise (the bend at rounding level).
  After it the quadrupole, bend and sextupole kernels use 73-81% of the FP64 pipe (only less
  arithmetic helps them; one division ~2.2 µs per 10^6 particles per element) and the drift-like
  and multipole kernels run at the DRAM floor (only fewer launches would help them). On Metal
  forcing `always_inline` changes nothing (times and results identical): Apple's compiler inlines.
  Register caps (`maxregs`) were not worth it (-0.8% inlined; up to +40% slower without).
- Metal facts for such designs: an argument passed by value is limited to 4 KB (Metal.jl ≥ 1.12
  errors, older versions may abort; larger data goes into a device array), so a whole lattice
  cannot be one tuple argument; Metal.jl batches 32 launches per command buffer
  (`JULIA_METAL_COMMAND_BATCHING_OPS`); macOS may kill a GPU command that runs for about a second
  or more while a display is active (keep one launch well below that: no fused multi-turn
  kernels); whether Apple's compiler contracts a multiply and an add into an FMA is undocumented
  (CUDA's does by default), so fused and separate kernels need not be bitwise equal on a GPU:
  compare them on the same device.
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
  Since VecMath (Dec 2026, PR #425) the remainder takes half-width vectors (4 Float64, 8 Float32)
  on every CPU, then single particles; `REGISTER_SIZE` and `pick_vector_width` are gone.
  For an A/B on another machine: with `-C haswell` an AVX-512 machine runs AVX2 code (LLVM splits
  the 64-byte lanes for the target, and VecMath's FMA path follows it). GitHub's ubuntu
  runners (Benchmark.yml) are x86 too.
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
  (the `Threads.@threads` overhead per element, ~8 µs; one particle single-threaded takes 0.5 ms).
  Prepared `track!` now threads over particle chunks once per call instead (`kernels.md`, "Kernel
  chains and prepared tracking"; ESR 100 particles in chunks of 16: 2.85 ms per turn vs 7.41
  serial). Chunks of 128 particles (128 B of the `UInt8` state) were slower on 10 threads up to
  1000 particles (100: 8.03 vs 3.04 ms per turn, serial; 1000: 11.2 vs 10.0) and equal at 10^4
  (80.4 vs 79.3), so chunks stay multiples of 16 Float64 rows. On a 64-thread AMD EPYC chunks of
  16 rows gained 1.08x at 100 particles, 6.3x at 1000, 36x at 10^5 with the state shared; it was
  false-shared (16 B of state per chunk, 56 unconditional stores in the kernels), so each chunk
  now tracks with its own copy of the state: 1.5-3.8x more for small chunks there (`kernels.md`).
  General lesson: a per-particle array of bytes written per element needs care in any chunked
  threading; finding it took varying one array at a time (private per chunk), not chunk sizes.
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
- **Measuring small changes (Dec 15 2026, NERSC Perlmutter).** Package image: builds of the same
  commit differ by up to ~130 KB (x86, Julia 1.10, SciBmad workload, 434 MB): build the base in the
  same job and twice before calling a change of < ~150 KB real. Timing on a whole idle node (AMD
  EPYC 7763), fresh processes alternating, `JULIA_EXCLUSIVE=1`, 3 rounds, minimum: spread 0.3-0.5%
  at 1000 particles; at one particle the same code differs by up to ~20% between builds (code
  placement), so one-particle timings cannot show changes of a few percent. What the file is
  made of (x86, 1.10, `size -A` of the SciBmad `.so`, 431.8 MB of sections): `.data` 355 MB (the
  serialized code), `.debug_ranges` 28 MB, `.text` 18.6 MB (machine code), `.debug_info` 15.5 MB,
  `.debug_line` 8.4 MB. A change can shrink the stored code and still grow the file through the
  debug sections: sharing reciprocals in the bends gave `.data` -360 KB, `.text` +52 KB and
  `.debug_ranges` +582 KB (more inlined call sites), so +325 KB in all; compare per section.
  Divisions cost more on x86 than on Apple M4 (fewer divisions in the quadrupole: EPYC -3.9%, M4
  ~0): time arithmetic changes on x86 too. GPU (A100): measure at 1e4, 1e5 and 1e6 particles; below
  ~1e6 the GPU is not full and the length of the dependency chain per thread matters, so a change
  with fewer operations but longer chains can be 1-3% slower at 1e4-1e5 and faster at 1e6 (the
  quadrupole series with its helpers called; with them inlined, `always_inline`, it was faster at
  every size).
- `get_strengths` is `@inline` on purpose. Kernel setup runs once per element; it matters for many 
  elements with few particles (rings), kernels matter for many particles.
- **Dynamic dispatch gets slower with the kernels compiled in the process (Dec 20 2026, #431).** The
  per particle ramp of `track!` (ESR, one particle) took 4.7 ms in a fresh process and 10.6 ms after
  the core tests (Julia 1.13, M4; 1.10 the same), with the same allocations and no garbage
  collection; the static ring stayed within 8%. In a profile the method lookup (`sig_match_simple`,
  `jl_typemap_entry_assoc_exact`: a search through the compiled variants of a method) grows from
  ~27% to ~70% of the time without garbage collection. So timings of code with one dynamic call per
  element need a fresh process: `performance_test.jl` runs first in its group. Not done: fewer
  variants for this path.
