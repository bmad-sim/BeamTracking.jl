# Kernels and kernel chains

Part of the BeamTracking agent guide: `AGENTS.md` at the top of the repository is the core that
every session loads (with `../SciBmad/AGENTS.md`); this file is read when working on the kernels in `src/` and on kernel chains, `prepare` and prepared tracking.
Sections quoted by name are in the core, in another file of `agents/`, or in SciBmad's guide.

### Numerical forms that must stay as written (read before rewriting any kernel expression)

Many kernel expressions are written in a particular form for accuracy (mostly Float32, but also
Float64), for bitwise equalities the tests rely on, or for speed that was measured. Rewriting them
algebraically ("simplify", hoist, merge divisions, reorder a sum) silently undoes that work: the
tests still run and ESR still tracks, but errors grow coherently over turns. This register lists
them; the details and numbers are in the dated bullets below and in `performance.md`. Whoever
changes such a form, or a tool that rewrites expressions (`@FastTPSA`, a macro, a code
formatter, an LLM refactor), must keep it or remeasure as the bullet says.

**`@FastTPSA` (TPSAInterface) is applied to code for every number type.** `@makekernel
fasttpsa=true` wraps a whole kernel body in it, and helpers use it directly (`quat_mul`,
`exact_bend_constants`, `cavity!`, `omega_cavity`, fringes, radiation, Implicit, the quadrupole
series, ...): Float64, Float32, Float16, `SIMD.Vec` lanes and ForwardDiff Duals all run through
it, not only TPS. For every type except TPS it must compute **exactly what is written**: the
same operations, grouping, operand order and constant types. TPSAInterface 0.4 does: each right
hand side (of every assignment in a block, also `+=`) binds its leaves (variables, indexing, calls
of other functions) first, from left to right, then is the expression as written; whether a leaf
is a TPS is decided by the types at compile time, so float kernels contain no TPS code. A `+` or
`*` of 5 or more operands is nested from the left (the order of Base): Base's `afoldl` is not
inlined for `Vec`s and Duals, and the 8 factors of `dipole_edge!`'s `y_sqrt2` cost +4.6%
instructions and +9% cycles per ESR bend, +3% per turn (before TPSAInterface a9ad3fc, Dec 21 2026; GTPSA
1's macro nested too). Outside of the macro, group long products of `Vec`s by hand. The
operations are `+ - * / ^` and the functions of `TPSAInterface.FAST_FUNCTIONS` (`sqrt, sin, ...,
sincu, sinhcu, atan, abs, ...`) by the name they have where the macro is used (also qualified):
BeamTracking's `sincu`, `sinhcu` and `asincu` are TPSAInterface's (BeamTracking adds the methods
for `Vec`s), so a TPS gets its TPSA package's methods. `x^n` is `literal_pow` as written (GTPSA
1's `@FastGTPSA` made it `^(x, n)`: bitwise the same for Float64/Float32, 10⁶ arguments, 1.10 and
1.13; only Sagan uses `^`). GTPSA 1's macro called every operation through a non-inlined wrapper
(`GTPSA.__t_f`); without them LLVM may fuse a `muladd` differently (Dual `expq`: a few ulps in
0.3% of arguments, Dec 21 2026; floats and `Vec`s identical). A change of the macro that
reorders, regroups, contracts (`a*b + c` into `muladd`/`fma`), splits `muladd`, replaces `a/b`
by `a*inv(b)` (GTPSA's own TPS division works that way) or folds constants differently for
non-TPS changes BeamTracking's results. Check an update with: the instruction mix of the
compiled Float64/Float32/`Vec` kernel instances (`performance.md`: identical = nothing changed),
then the bitwise suites (`AGENTS.md`, "Verification") for Float64, Float32, `Vec`, Duals and TPS
(TPS may change at rounding level: explain it), then the testsets named below.

Forms (file: function; why; how a change shows):
- **Closed forms of differences of large terms** (Float32 eps·L per element otherwise, the same in
  every turn; bullet "Float32 accuracy"). `bend_kick.jl: exact_bend!`: z as `dLp + L*b0E2_pt2/
  (b0E*(b0E + pt))` with `b0E2_pt2 = py² − pz(2 + pz)·tilde_m²·beta_0²`; `Lp = L + dLp` (not
  `sgn*chord/sinc_thetap`: spin tune, bullet "Float32 spin tune"); `dLp` from `dchord` and `dsinc`
  (the difference of two sincu without cancellation, with `sin_c2`, `one_sinc_d2`); `new_x =
  x*cos_theta + dxi` with `dsplus`, `dcplus`, `one_cos_asin = a²/(1 + √(1 − a²))`, `dalpha`,
  `dxi1/dxi2`. `drift_kick.jl: exact_drift!` ("high-precision computation of z_final") and
  `quadrupole_kick.jl: quadrupole_kick!`: z (1/γ0² as `tilde_m*tilde_m*beta_0*beta_0`, evaluated
  left to right inside `pz*(2 + pz)*...`: hoisting that product is not bitwise). `fringe.jl`:
  `dps = (pz(2 + pz) − px(px + 2px_ref) − py²)/(ps + ps_ref)` at faces (px − sgn sin(e)), the
  wedge's `C` (no division by Kn0: analytic at Kn0 = 0). `quadrupole_matrix!`: `cxm1 =
  −arg*sinecu4²/2` from half angles (cos − 1 without cancellation). `elsep.jl`, misaligned bends
  (`quat_rotate_diff`). Helpers `one_sincu`, `one_sinhcu`, `log1p_s` and their TPS scalar parts.
  Shows as: Float32 − Float64 of z and x after 10 ESR turns, per kernel against BigFloat.
- **Which divisions are shared and which are not** (coherent rounding; bullets "Divisions in the
  bend and its edges", "Multipole fields with fewer divisions", "Fewer divisions in the
  quadrupole kick"). Must stay divisions: `exact_bend!`'s `arg = px/pt`, `xi1 = alpha/(nasty_sqrt
  + cplus)`, `dxi1`'s `/((nasty_sqrt + cplus)*(1 + cos_theta))`, `/sinc_thetap` in `dLp`;
  `polar_Y!`'s `x/(c*denom)` (not `x*ps/(c*ps − s*px)`). Shared on purpose: `inv_pt` (gp, dgp, y, z,
  spin), `inv_gp`, `inv_ps` (faces, Forest's edge), `inv_delta`, `inv_xi_den`, `C_over_D`,
  `quadrupole_kick!`'s `dxy`, `exact_drift!`'s `L_P_s`. `normalized_field`: one division per run
  of orders by the accumulated factorial `f` (bitwise to the old per-step divisions when every
  step but the last of a run divides by a power of two); `multipole_edge!`: n! in `wscale`'s
  denominator, the integer ratios as scalars of the float type (`one_s*(n + 3)/(n + 1)`, `inv_k`),
  not lanes. Not taken: a reciprocal 1/f per run (+5-8% error for octupoles). Shows as: **only on a
  ring of 100 identical bends with faces over 300 turns** (Float32 rms against Float64; ESR and
  per-kernel BigFloat checks do not show it).
- **Series** (`performance.md`). `sincos_quaternion_pm`: even/odd parts in y = x² with `muladd`
  through x⁹ (Float32/Float16 and their `Vec`s and Duals, nested ones too, through x⁶, a
  compile-time branch on `base_type`), only the last two Horner steps per sign; `muladd`, not `*`
  and `+` (unfused 0.81 → 1.09 ulp in c), and not split. `sincu`/`sinhcu` through x⁸ below 0.1;
  `one_sincu`/`one_sinhcu` through x²⁴ below 2; `asin_s`, `sincos_s`, `sin_s`, `atan2_s`; the
  quadrupole series `cm1_e`, `s_e`, ... in `quadrupole_kick.jl`. Constants as `one(x)/n` or `o/n!`
  (constants of x's type, folded at compile time; never a Float64 literal). Shows as: the BigFloat
  testsets "sincos_quaternion", "one_sincu, one_sinhcu", "sincu, sinhcu", "Bend series".
- **Float32 structure** (each removes a coherent error; Float64 bitwise unless noted).
  `integrators.jl: _weights_summing_to_one` (weights sum exactly to 1). `Bunch` `t_ref` Float64 for
  every coordinate type. 5-argument `quat_mul`: renormalized with `f = (3 − n)/2` in Float32/Float16
  and their `Vec`s and Duals (`base_type(typeof(a3))`); the 2-argument one stays the plain product
  (orbit rotations). `rfcavity_kick.jl`: `sin_phi0`, `cos_phi0` from the host in Float64 and the
  angle sum formulas in the kernel (never `sincos(phi0 + omega*t)` in the coordinates' type).
  Constants of the number type through `c_light(T)`, `one_half(T)`, `float_type(T)` with
  `base_type(eltype(T))` (the lane type of a `Vec`, the value type of a Dual, recursively); no
  Float64 literal in a kernel (it promotes Float32 and breaks Metal). `exact_bend_constants`:
  computed on the host and in the kernel by the same expression in the same type, so CPU tracking is
  bitwise either way: a rewrite must treat both alike. Shows as: "Float32 and Float16 integrator
  weights", "Float32 coordinates, Float64 reference time", "quat_mul renormalization", "RF phase in
  Float32", "Exact bend: quantities of the step once per element".
- **Bitwise equalities the tests rely on**: threads = serial, `n_slices = 2` = two halves,
  prepared = plain `track!`; the values of a Dual of Float32 = Float32 and of a nested Dual = the
  first-order Dual ("quat_mul renormalization" in `miscellaneous_test.jl`), except in bends (the
  bend series are for numbers and `Vec`s; Duals and TPS take the functions, exact in derivatives
  of every order), where Dual and number values differ by a few eps per pass, also in Float64; TPS
  scalar part = Float64 ("Differentiable element length", bitwise by chance: see "Fewer
  divisions in the quadrupole kick"). **Not bitwise**: SIMD lanes and one particle at a time,
  wherever a kernel calls `sin`, `cos`, `atan`, `asin`, `exp`, `sinh`, ... of a `Vec`
  (VecMath, `src/utils/vecmath.jl`, and Base round differently; until Dec 2026, with
  SIMDMathFunctions: up to 1 ulp, Float32 `exp` 3, at 4-26% of arguments; Dec 15 2026:
  solenoids and bends 0.5-10 eps after one pass, quadrupole spin after many), and `muladd` may
  fuse differently in lanes. A rewrite that treats `Vec` and scalar, or TPS, Duals and numbers,
  differently breaks the equalities.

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
- `compute_time`: `t = -z/v + t_ref`. `cavity_kick!` takes the sine and cosine of the constant
  phase and the arrival time relative to the reference species particle at the kick 
  (`t = t_ref - τ/c` after `bmad_to_mad!`; `t_ref` is the slip, 0 for the same species).
- `reference_momentum_shift!`/`reference_time_shift!` use `muladd` (never a local `fma` that 
  shadows `Base.fma`).
- `sincu`/`sinhcu` (TPSAInterface's; the `Vec` methods in `src/utils/math_simd.jl`, the same
  series lane by lane): Taylor series through `x^8` for `|x| < 0.1`, 
  `sin(x)/x` above, for every float type; within 1 eps (Float64, Float32) and ForwardDiff 
  derivatives to ~1e-14 (those of `sin(x)/x` cancel near 0). TPS arguments use the TPSA
  package's `sincu`. A series to `x^2` below 0.004 had been off by up to 2e-12 (bends and coordinate 
  transforms with small angles; it made exact bends depend on `n_steps` at 1e-12).
- Conditions of kernels that lose a particle or avoid a zero denominator compare `scalar(x)`
  (`src/utils/math_simd.jl`), the number without its derivatives: Duals and TPSs compare their
  derivatives when the values are equal, so a particle that just grazes the exit face of a bend
  was lost as a number but stayed alive as a Dual, with NaN derivatives, and a TPS knob at zero
  strength was inverted in `exact_bend!`, an error (Dec 2026). Not needed where a condition only
  chooses between a series and the closed form (`sincu`, `sincos_quaternion`, ...): both are
  right at the threshold (Duals there: values to 1 eps, first and second derivatives to 1e-13).
  Implicit's `value` takes off only one level of a nested Dual: Implicit computes the
  derivatives of that level itself, and with `scalar` second derivatives would be 0. The
  decisions on the host that skip work (`has_face`, `exactly_zero`) do look at the derivatives:
  a knob at zero keeps its code.
- A `@generated` function's generator runs in the world of its definition, where no TPSA package
  is loaded (BeamTracking does not depend on one): there `promote_type(TPS64, Float64)` gave
  `Real` (`normalized_field`, Dec 21 2026). `is_tps` of the package is not seen either, so the caller
  passes the trait (`TPSAInterface.any_tps(...)`) as an argument, and what needs the package's methods
  (promotion, `numtype`) is left to the generated body.
- A TPS is recognized by `is_tps(x)` (or `is_tps(T)`), never by the supertype `AbstractTPS`, which a
  TPSA package need not use (`test/tpsa_interface_test.jl`): `f(x) = f(is_tps(x), x)` with methods for
  `::IsTPS` and `::IsNotTPS`. The trait is known from the type, so this costs nothing: the machine code
  of ~68 000 compiled functions was compared (Jan 1 2027, Float64, Float32, SIMD, Duals, TPSs).
- `TimeDependentParam{F<:TimeFunction}` is parametric, so operations on it build closures of known 
  types and evaluation is type stable (see "Performance rules").
- Float32 tracking: `num_lower(T, ::TimeFunction)` rebuilds the closure tree with the 
  captured Float64 numbers (lattice values, species constants) converted to `T` (`lower_captured`; 
  a closure's type parameters are its captured values' types, plus static parameters such as 
  `literal_pow`'s `N`), so time functions are evaluated in `T` (Metal has no Float64). It is never 
  called for Float64, and converting at evaluation instead (in the closures) would still put 
  Float64 constants into GPU kernels. `num_lower` probes the output type at `zero(T)`.
  `Dual{Float32}` lowers like Float32 (values bitwise those of Float32; before Dec 15 2026 it was
  not lowered and errored). Float16 errors for any time function: c is above floatmax(Float16),
  1 m of flight (3e-9 s) below its smallest subnormal (before, strengths errored about ramping
  because Beamlines' Float32 defaults stayed Float32, and the per-particle ramp gave NaN; with
  them lowered, Kn1 = -0.2 + 1e5*Time() evaluated to Inf and the quadrupole did nothing). Not
  caught: a ramp without `ramp_update_each_particle` is evaluated in the ext at the Bunch's
  `t_ref`: a Float16 `t_ref` given by the user is wrong (from 0, an element shorter than ~9 m
  adds nothing to it); the default Float64 `t_ref` is right.
- Reference time of Float32/Float16 coordinates (Dec 14 2026): the `Bunch` default is `t_ref = 0.0`
  for every coordinate type (it was `Float32`), so `t_ref` and `s` (its type) are summed in Float64,
  bitwise those of a Float64 Bunch, and only the kernels get them lowered (no Float64 in the
  evaluated chain types; Metal vs CPU max |dv| on ESR with a ramp 8.1e-8 -> 8.4e-8, AC dipole
  8.9e-8 -> 1.0e-7). Before, on ESR: t_ref off by 7.1e-11 s after 1 turn, 4.0e-7 after 100,
  3.3e-5 after 1000 (c·dt 9.8 km), s at the end of the ring by 1.3 cm; a ramp of 0.1/s left
  `p_over_q_ref` 51 ulps off after 1000 turns (now correctly rounded); the response to an AC dipole
  (1 µrad at 100 kHz) after 1000 turns was off by 155% in x (now 0.8%). Static lines: Float32
  coordinates bitwise unchanged. SciBmad's `track` already passed a Float64 `t_ref`. The error
  no longer accumulates, but the kernels still evaluate time functions at the Float32 rounding of
  the time (up to 6e-8 s at 1.28 s, 1e5 ESR turns: 0.04 rad at 100 kHz).
- Constants and thresholds of the number type in helpers (`_sincos_quaternion`, `c_light`,
  `one_half`, `float_type`, `compute_time`, `beta_gamma_to_v`, `radiation_field`) take
  `base_type(eltype(T))`, like the kernels' `base_type(eltype(V))`: `eltype` of a `SIMD.Vec` is its
  lane type, and `base_type` the value type of a Dual, recursively (Dec 15 2026;
  `ForwardDiff.valtype` before, which left a nested Dual of Float32, e.g. for second derivatives, on
  the Float64 paths). Nested Duals of Float32/Float16 are lowered like their first-order Dual
  (`num_lower` in `kernel.jl`: their Float64 parameters stayed Float64). Before an earlier Dec 15
  2026 fix (`eltype` added) `valtype(T)` was the `Vec` itself, so Float32 lanes got Float64
  constants. Two results changed. (1) `_sincos_quaternion` (the fallback of `sincos_quaternion`, for
  a `Vec` with a lane ≥ 1): its lanes in (7.3e-8, sqrt(24 eps) = 1.7e-3] took sin, cos instead of 1
  - x/6, 1 - x/2. They are now bitwise the scalar result (before: 1953 of 4370 test points differed,
  by ≤ 1.5 eps); max error vs BigFloat there (200,000 floats below the threshold and a log grid,
  both signs) s 0.97 -> 0.70 eps, c 0.82 -> 1.50 eps: the truncation x^2/24 plus rounding, 1.50 for
  x < 0 where 1 - x/2 > 1 has ulp eps; Float64 below 7.3e-8: s 0.69, c 1.47 eps. No ESR, ramp, line
  or Sagan case and no test (other than its own) reaches these lanes (counted, 1001 particles,
  spin): only lanes on both sides of 1 in one `Vec` (batched k1 in `quadrupole_matrix!`, spin
  rotations ≥ 2 rad next to tiny ones in `expq`); there the results moved by ≤ 4.5 eps. (2)
  `c_light(typeof(v[XI]))` in Implicit's `dH_dx` (unnormalized four-potential): Float32 derivatives
  divided by the Float64 c gave a Float64 rounded into the lanes; now the Float32 c of a scalar
  particle. `dH_dx` on Float32 lanes is now bitwise the per-lane scalar result (before 2569 of 8000
  random lanes differed); 40 particles through a uniform E field (8 field strengths) moved in 2
  cases by ≤ 9.3e-6 relative, within the spread of Implicit's Float32 lanes vs one particle at a
  time (≤ 1.3e-5 before and after; cause open). No test tracks Implicit in Float32. In
  `compute_time`, `beta_gamma_to_v` and `radiation_field` the Float64 constants met a `Vec`, which
  SIMD.jl rounds to the lane type, and RK4 and the `one_half` calls pass scalar types: bitwise
  unchanged.
- Float16 particles are tracked one at a time on the CPU, never in SIMD lanes (Dec 15 2026,
  maintainer): SIMD.jl and VecMath (SIMDMathFunctions then) have no sinh, atan, ... for Vecs of
  Float16, so 34 of 52 element kinds x spin raised a MethodError with lanes. Methods of these Base
  functions for `SIMD.Vec{N,Float16}` (lane by lane) were rejected: type piracy for a type without
  physics use (eps 9.8e-4 per element; c, and γ0² of electrons above ~130 MeV, overflow Float16).
- Float32 range (Dec 16 2026, `radiation.jl`): no large powers of masses or energies in eV
  (maximum 3.4e38). mc2^7 and E_ref^5 of the fluctuations overflowed (electrons 9.1e39; NaN, every
  particle lost); in the damping coeff·q²/mc2^4 was subnormal for protons (1.2e-45: 13% off on
  the CPU, 0 on backends that flush subnormals, e.g. Metal) and 0 for Pb82+, E_ref^3 overflowed
  above 7 TeV. Single precision now uses γ0 = E_ref/mc2 (γ0^3, q²/mc2, q²/mc2²; γ0^5 is not
  grouped: alone it overflows for electrons above 26 TeV); Float64 (and TPS) keep main's
  expressions. The γ0 form in Float64 would differ by ~1.5 ulp on average (max 11) in sigma2 and
  ~1 ulp (max 7) in K (an exact emulation of the operation order over 10^5 energies, fields and
  species).
- Float32 accuracy (Dec 14 2026): no difference of two L-sized or angle-sized terms in a kernel
  (each loses eps·L, eps·angle): write the difference in closed form. The exact bend's z subtracted
  rel_p·Lp/pt and L·rel_p/b0E (1.8e-6 m per bend in Float32, 679 bends per ESR turn); now Lp − L and
  b0E² − pt² in closed form (also strong bends, L = 0), the same in `elsep`, in the exact bend's
  x/px, in misaligned bends (`quat_rotate_diff`), and at the faces (px − sgn sin(e), `body.md`).
  Helpers in `math_simd.jl`: `one_sincu`, `one_sinhcu` (1 − sin(x)/x, 1 − sinh(x)/x: Taylor series
  through x^24 for |x| < 2, returning early when every lane is in it; against BigFloat ≤ 1.7 and 1.9
  eps in the series, 0.9 and 2.6 eps above 2), `log1p_s` (float, `Vec`, TPS, Dual; Metal-safe), each
  with an accurate scalar part of a TPS (GTPSA's 1 − sincu(x) cancelled: at 1e-8 all of it). The
  closed forms assume `beta_0` and `tilde_m` of the same reference (1/γ0² = tilde_m² β0²). Float64
  is not bitwise: z moves ≤ 9e-13 after 10 ESR turns, towards BigFloat. ESR numbers: core,
  "Environment"; the largest remaining Float32 error is py (MatrixKick quadrupoles and sextupoles,
  ~7e-9 per element before the weight fix below, which made ESR py 1.9x (one turn) and 2.6x (10
  turns) smaller; the rest not investigated). Cost: to be measured (indicative, shared machine:
  exact bend +16-23% Float64, +30% Float32; an ESR turn +2.6% / +3.2%).
- Float32/Float16 integrator weights (`_weights_summing_to_one` in `integrators.jl`): rounded one
  by one, the weights of a step summed to 1 − 1.2e-7 (order 4 standard; up to ±1.5e-7 by scheme),
  so every element was that much too short or long: ESR small-amplitude tunes −4.9e-6 (a) and
  −9.7e-6 (b) from the kernels, besides +1.6e-6 from the Float32 lattice parameters. The weight of
  the finest ulp is now 1 minus the others: exact sums for every order and scheme (Float32 and
  Float16), at no cost; it moves by ≤ 1.2e-7, which leaves the higher-order conditions as exact as
  plain rounding did (Σc³ as far from exact as before, ≤ 2e-6): the error it adds is O(ds³) per
  step (Float64 tracking with these weights: shrinks as 1/n_steps², ~100x from 1 to 10 steps)
  instead of O(ds). ESR Float32 tunes after: +2.7e-6 / −2.6e-6 (total); 100 particles (amplitudes
  ~1e-4) over 1000 turns: rms y, py errors 3-4x smaller, x equal. The products w = c·ds_step
  still round: (Σw − ds)/ds is unbiased, rms 2.5-17e-8 per element (order 4 standard 7.7e-8); a
  middle substep ds_step − 4w1 at run time would be exact for order 4 optimized and every ds
  (Sterbenz; not done: one more op per element).
- Float32 spin norm (Dec 14 2026): rounding changes |q|² by a fraction of eps per rotation with
  the same sign every turn, so |q|² − 1 grew linearly (ESR, 101 particles: 3.1e-2 after 1000
  turns, mostly bends). The 5-argument `quat_mul`, which every kernel updating the spin `q` uses
  (not map.jl's user `q_out`), renormalizes its product in Float32/Float16 and their `Vec`s and
  Duals (Duals since Dec 15 2026: a `Dual{Float32}` spin drifted like the plain product, 5.3e-5
  after 1000 turns of a FODO cell, and its values differed from Float32) with
  one Newton step of 1/√n about 1 (`f = (3 − n)/2`, 13 flops, Metal-safe): 1.6e-7 after 1000
  turns; rms |q32 − q64| 6.1e-3 -> 5.0e-3 (the rest is the spin tune of the Float32-rounded
  parameters: 4.1e-3 in Float64 with them). |q|² − 1 is not a bound of 1 eps: f is rounded, so
  n within ~1 eps of 1 is not corrected (at most 1.5-2.3 eps over 10⁵ rotations, 0.3-0.8 at the
  end). The 2-argument `quat_mul` stays the plain product: it also builds the rotations of the
  orbit coordinates (`rot_quaternion`, misalignments, tilts, `w`), and renormalizing them changed
  v (Float32: up to 5e-6 through 60 tilted or misaligned elements; also Float64 tracking with
  Float32 element parameters); the intermediate `q2*q1` of bends, solenoids and fringes is not
  renormalized either. Float64/TPS/Duals bitwise unchanged; machine code: the plain product is
  now the 2-arg method, so for `Vec`s and Duals (not inlined) a call site passes a tuple (+2 to
  +10 native instructions per `q3`/`q4` pair for `Vec{2..8,Float64}`, +26 Dual). Write the type
  test as `a3 isa SIMD.Vec && eltype(a3) <: …`: a `Vec{<:Any,…}` in a function body is built at
  run time (`jl_f__typevar` in every instance, also Float64; invalid IR on Metal). The 5-argument
  form changes non-unit inputs in Float32 (2 -> -1, 0.6 -> 0.79; the `Bunch` docstring says so).
  Test in `miscellaneous_test.jl`.
- RF phase in Float32 (Dec 15 2026): `cavity_kick!`/`omega_cavity` evaluated
  `sincos(omega*(t_ref + t))` with `t_ref = phi0/omega`, an absolute error of ~eps32·|phi0|. Now
  the builder passes `sin(phi0)`, `cos(phi0)` (Float64, lowered) and the kernel adds the small
  `omega*t` by the angle sum formulas. One ESR cavity at 18 GeV, 200 particles |z| < 2 mm, Float32
  pz error vs Float64 in eps32·max|dpz| (rms/max): phi0 = 0 1.0/3.7 (bitwise unchanged); pi
  31/74 -> 1.0/3.3; 2pi 65/143 -> 1.0/3.7; 10pi 800/1471 -> 1.0/3.7. ESR with all phi0 = 2pi (the
  same machine), Float32 - Float64 pz after 1 turn 1.1e-9 -> 1.0e-10 (= phi0 = 0), also on Metal.
  Float64 moves towards BigFloat (one cavity, pz error 5.3e-20 -> 8.2e-22 at phi0 = pi); ESR at
  phi0 = 0 (`rf_phi0_calc - 3pi/2` exactly 0) tracks and `twiss`es (order 2) bitwise. The slip
  term (another species) stays in the small angle, its Float32 error unchanged (a proton through
  a 1 GeV electron line: 1.4e-7). A time dependent `phi0` with a negative `species_ref` failed
  with SIMD (`rf_phi0_calc` added an `Irrational` pi, which a `SIMD.Vec` can't take): now a
  Float64. A time dependent `phi0` (its sine and cosine closures) is evaluated per particle in the
  coordinates' type, so in Float32 it keeps an error ~eps32·|phi0| (the cavity above, e+, 9
  particles, max: `2pi + 0*Time()` 113, before 196; static `2pi` 1.5, before 62). Cost
  (indicative, shared machine, one cavity, 10^4 particles): static phi0 +1-2% Float64, +2-3%
  Float32; time dependent +2-3% / +3%. SaganCavity: the same `cos(omega*(t_phi0 + t))` form,
  not changed.
- Float32 spin tune (Dec 15 2026): an error that is the same in identical elements adds up over a
  turn. The exact bend's path length `Lp` is now `L + dLp` (the closed form of z): as
  `sgn*chord/sincu(thetap/2)` it was off by up to 2 ulps of L on the reference curve (4 for
  theta > 1; 40% of random bends), and the spin turns relative to the frame by (1 + a·γ)·Kn0·δLp/pt
  more (the 1 through q2). ESR Float32, one turn from the origin, spin angle minus Float64:
  -3.14e-5 -> -2.18e-5 rad (arithmetic of the bends -1.40e-5 -> -5.2e-6); 1000 turns, |dq| at the
  origin 1.57e-2 -> 1.08e-2, rms of 101 particles 6.1e-3 -> 5.7e-3; Metal as the CPU. The drift of
  |q|^2 - 1 per turn grows: 1.36e-5 -> 1.57e-5 at the origin, mean over 1000 random initial q
  1.11e-5 -> 1.35e-5 (standard error 5e-8): systematic, cause not found (`expq`'s own norm error
  summed over the bends is -1.8e-5, the other sign; the q2 product no longer rounds). The rest of
  the spin error is the Float32 parameters: with them rounded in a Float64 run, -1.66e-5 = theta
  -9.5e-6 + a·γ -7.1e-6 (relative: a32 -3.8e-8, γ from tm32 +1.0e-8); end to end the Float32 product
  theta = g32·L32 alone gives -1.53e-5 (x 40.5; the arc bends -0.86 ulp each). a32·γ32 rounds to
  exactly 40.5f0 on ESR (a·γ0 = 40.49999978), a coincidence: for electrons of 5-25 GeV it is not the
  correctly rounded a·γ0 in 51% of cases, relative error mean -3.7e-8, up to 2.1e-7 (1e-5 to 5e-5
  rad per turn at a·γ ~ 40); a correctly rounded a·γ0 from the host would remove it (open: the
  kernel computes γ per particle). Not done: `expq`'s vector part as w - w·(1 - s), w = v/2 (s near
  1 costs ~1 ulp): ESR all-Float32 arithmetic -5.26e-6 -> +3.40e-6 rad per turn, total
  -2.18e-5 -> -1.32e-5 (it overshoots and partly cancels the parameters' error), |q|^2 - 1
  1.57e-5 -> 1.81e-5; per arc bend vs BigFloat 3.2e-8 -> 3.1e-9 rad; it changes every spin kernel.
  Float64 changes at rounding level (one turn vs BigFloat: spin angle 1.5e-14 -> -1.1e-14, orbit
  1.3e-16 -> 1.2e-16); one division fewer. Test: with a = 0 the reference particle's q stays the
  identity in 140 bends (before: 58 differ in Float32, 50 in Float64).
- **Fewer divisions in the quadrupole kick and the drift** (Dec 15 2026): `quadrupole_kick!`
  computes s Pt²/(P Ps (P + Ps)) once for x and y and 1/γ0² as tilde_m² β0² (as the exact bend;
  its `gamsqr_0` is unused), `exact_drift!` computes L/P_s once: a MatrixKick substep (kick,
  matrix, kick) has 10 divisions instead of 14, a drift 3 instead of 4. Machine code (1.10,
  aarch64, every instance compiled by prepared ESR tracking, Float64/Float32, 1 and 37 particles,
  with and without spin), per instance and lane register: `fdiv` -2 (kick), -1 (drift), `fmul` +2
  (kick: scalar constants); total instructions -364 over all instances (-416, +52), e.g. per
  `VecRange{8}` Float64 instance -12 (kick), -17 (`mkm_quadrupole!`), -101 over the 8
  `integrate_steps!`; larger: `universal!` scalar +4 per instance, `cavity!` `VecRange{16}`
  Float32 +9 (its drift), a few kernel wrappers ±1. Inferred code of BeamTracking (instances of
  that run) -196 statements (-26 kB of 18.9 MB). TPS (`fastgtpsa=true`): `dxy` and `L_P_s` are
  real TPS, +2 allocations (+288 B) per kick and per drift call (Descriptor(6, 2): 17 -> 19,
  19 -> 21), for one TPS division less (the kick evaluated its denominator twice). Not bitwise
  (a*(1/b) and a/b round differently), but the kick's changed terms are often absorbed: 49 of 72
  cases of short quadrupole lines at 1 GeV stay bitwise; ESR Float64 (37 particles at 0.1x the
  suite's amplitudes, all alive) moves ≤ 3e-16 in 2 turns, ≤ 3.2e-15 in 100; Float32 - Float64
  per particle (1000 particles, 10 turns, 4 seeds, 0.1x/0.5x/1x amplitude, with and without
  spin): medians within ±4% of the previous ones, both ways (rms and maxima of a few particles at
  large amplitude move up to 2x either way: chaotic, inconclusive); against BigFloat per kernel:
  largest errors unchanged. Timing: to be measured (shared machine).
  Test: "Quadrupole and drift kernels" in `IntegrationTracking_test.jl`.
  Tried, not kept: `quadrupole_matrix!` with one division (`1/rel_p`: -3 `fdiv`, +4 `fmul` per
  lane) has 7 more loads/stores (spills) per `VecRange{8}` Float64 instance: +10 instructions
  (matrix), +10 / +20 (`quadrupole_magnus6!` Float64 / `VecRange{16}` Float32), net +81 over the
  instances, and is bitwise for TPS (GTPSA divides as a*inv(b)); worth it only if timing shows a
  gain. It also broke "Differentiable element length" (`beamlines_utils_test.jl`) by an ulp: that
  test compares the scalar part of TPS tracking with Float64 tracking bitwise, which holds by
  chance: `sincos_quaternion` of a TPS (`sincosq`) and of a number (series) differ by an ulp for
  35% of the arguments in (0, 0.06); at 200 random lengths in (0.5, 1.5) it is bitwise for 87
  (86 after this change), per coordinate up to 256 ulps (y near 0), always within 2 ulps
  of the largest coordinate (maintainer to decide whether to compare that way).
  Not done: `exact_drift!` and `exact_solenoid!` still divide by `gamsqr_0`.
- **Fewer TPSs made by the drift and the kicks** (Dec 21 2026). A new TPS is an allocation, and with
  threads their garbage collection limits high-order optics. `exact_drift!` makes 6 per call
  (10 before), `quadrupole_kick!` 5 (9), `multipole_kick!` 3 for any orders (11 for a dipole, 25
  for a sextupole, 35 for orders 1-3): `normalized_field` was outside of `@FastTPSA`. How: a value
  that is not needed anymore gives its TPS to the next one (`P_s = P_s2; @FastTPSA! P_s = ...`), and
  `vifelse_one`/`vifelse_zero` (`math_simd.jl`) make the one or zero of a TPS only if it is used.
  A TPS holds the memory of its coefficients, so **`@FastTPSA!` only writes into TPSs the kernel
  made** (results of operations; a plain `a = b` shares the TPS of `b`), never into one read from
  `coords` or an argument: callbacks and users store them. The kernels that use it are `@makekernel` without `fasttpsa=true`, with
  the statements in `@FastTPSA begin ... end` (inside the outer macro, `@FastTPSA!` would copy a
  new TPS). Bitwise for every type, TPSs too. The order of the statements is kept: with z before x
  and y the drift needs 4 TPSs and the quadrupole kick 4, but the machine code of their float
  instances changes (register moves; -12 to +8 instructions per `VecRange{8}` instance, Dual
  quadrupole kick +16). Test: "TPSs made by the drift and the kicks, and saved coordinates"
  (`IntegrationTracking_test.jl`).
- **Exact bend: quantities of the step once per element** (Dec 15 2026). `exact_bend!` takes
  `bc = exact_bend_constants(theta, g, L)` (sincu, sin, cos of theta, sign(L), Ls, alpha0, xi0,
  one_sincu(theta/2), chord0, sincos_s(theta/4); default: computed by each particle); the last of
  `bkb_multipole!`'s params is `bc` or `nothing` (then the kernel computes them). The
  builders attach them only to the order 2 integrator's call (`with_bend_constants`, `utils_bl.jl`:
  its step is `ds_step`; the substeps of order 4+ have other lengths), computed from the call's
  lowered `g` and `ds_step` in the coordinates' type, only when both are `Number`s (`BatchParam`,
  `TimeDependentParam`, `PreParameter`: `nothing`). The same expression in the same type gives the
  same bits: CPU tracking is bitwise (suite of 235 cases: all but two; ESR 100 turns). The two:
  KernelAbstractions (CPU backend) Float32 with |theta| ≥ 0.1, where the same expression compiled in
  a KA kernel differs from the host's by 1 ulp (v 2.1e-7, spin 4.8e-7); on Metal ESR is bitwise,
  strong bends agree better with the CPU (max 1.27e-7 -> 9.7e-8). Per bend kernel instance with bc
  (aarch64): −19 scalar FP instructions (−10% of the scalar path's, i.e. per GPU thread) and −4
  calls (sin/sincos branches); `integrate_steps!` of a bend V8 F64 −1.9%, V16 F32 −1.2%, V2/V4
  −5.5%, scalar −4.4% instructions. Without bc (order 4+, radiation, multipoles, batched or time
  dependent g) the helper is inlined at the call (`@inline` at the call site, not in
  `with_bend_constants`). Out of line, each particle's call returned the 11 values through memory:
  an order 4 bend with Kn1 ~10% slower (rough, 4096 particles). Inlined, instructions vs before
  +0.4-1.4% (V8 F64 1619/1612, scalar 649/643; time within noise), batched or time dependent g
  +5-12% (all 11 computed before the body, live across its calls; time +4-7%, rough). Computing
  each where first needed, as before, is as fast as before, but compiles `exact_bend!` separately
  for `nothing` and bc: +10 instances, +2 MB stored IR, SciBmad image +1 MB on 1.10. SciBmad image:
  BeamTracking's stored IR −153 KB and the extension's +60 KB on 1.10, the files within the spread
  of baseline builds (1.10: 409.94 MB, three baselines span 409.51-409.92; 1.13: 286.71 MB vs
  286.69-286.75). Image size pitfalls found on the way (measured with PkgCacheInspector
  per method): the constants in a second params tuple through `integration_launcher`, or as a
  `Union` decided by the order (dynamic `make_kernel_call`): +1.6 MB on 1.10 (`exact_bend!` compiled
  twice where an order 4 radiation bend and an order 2 bend had shared it; `integration_launcher`
  once per coordinate type); a new kernel call type reaching the dynamic `push(kc::Any, kcall)` in
  `universal!`: +2.0-2.9 MB on 1.13 only (~2000 more code instances: inference of the call with an
  unknown chain, `num_lower` and `map` over abstract types, GPUCompiler/LLVM), so the helper's
  result is behind `Base.inferencebarrier` (push was dynamic already: same allocations). Not
  hoisted: tilde_m²·beta_0² (`pz*(2 + pz)*tilde_m*tilde_m*beta_0*beta_0` is evaluated left to right:
  a hoisted product is not bitwise). Plain `track!` computes them per element and call (+6% bytes
  allocated, same count; one ESR particle ~1-2% slower, rough); prepared tracking unchanged.
- **Strengths of mixed types in SIMD lanes** (Dec 15 2026, maintainer): `get_strengths` gives one
  type for all strengths of an element, but `batch_lower`/`beval` (and the time evaluation) make a
  batched or time dependent strength a `Vec` in SIMD lanes and leave a static one a number (no
  gather of a constant per lane). So `kn`, `ks` of a kernel can be tuples of numbers and `Vec`s,
  in SIMD lanes only (one particle at a time and GPU threads get numbers; TPS and Duals are
  promoted by `get_strengths`). Loops over them use constant indices: `normalized_field` (body)
  and `multipole_edge_orders`, `edge_spin_orders` (edges) are `@generated` and unrolled over the
  coefficients (the edge ones `@_inline_meta`, as the loops were). With a run-time index the edges
  were dispatched dynamically per particle: 6400 particles, static Kn1 with batched or time
  dependent Kn2, 2.5-4.9 MB per `track!` (now 6-25 KB, independent of the number of particles);
  results bitwise the same. Static instances: 121 of 168 identical in instruction count, the
  others ±1 (+0.26% in all); first call on ESR +1.7% (+0.26 s, near noise). Promoting the tuples
  to one type in the kernel would probably cost nothing for `Vec`s (each product with a `Vec`
  broadcasts anyway; not measured), but the edges now follow the body (maintainer's choice).
  Test: "Static and batched or time dependent strengths in SIMD lanes"
  (`beamlines_fringe_test.jl`).
- Multipole fields with fewer divisions (Dec 15 2026): `normalized_field` multiplies by z through
  each run of steps between two orders and divides once by f = (ms[j+1]-1)!/(ms[j]-1)! before
  adding the coefficient (at the end by (ms[1]-1)!, unless 1); `multipole_edge!` puts n! into the
  denominator of w instead of dividing by k at every step. Divisions per call: sextupole kick 4 ->
  2, pure quadrupole 2 -> 0 (with a dipole term unchanged, 2: its run divides by f = 1), octupole
  6 -> 2; edge of order n 2+2n -> 2. The field is bitwise where every step of each run but its last
  (m = ms[j], or 1 at the end) divides by a power of two (no subnormals): orders <= 3, consecutive
  orders, ms = (3, 5) (f = 12); ESR, the suite of 196 cases except q of octupoles with spin.
  Otherwise as many roundings or fewer (BigFloat: medians within 1%, better for sparse high
  orders). Float16: n! overflows from field order 9 (f) and edge order 7 (4(n+2)n!), those terms
  are then 0, no NaN (before: 0 at |z| ~ 1e-3, 0.02 at |z| = 0.8 with strength 6e4). Not taken: a
  reciprocal 1/f per run (one division per kick), +5-8% median error for octupoles and decapoles
  (1/f rounded); reciprocals precomputed with `mm` (every caller's signature and the ~10 places in
  the extension that build `mm`). Cost: the bookkeeping of f, normalized_field +2-10% static
  instructions per lane type (single instances up to +11%) and +3% stored IR, multipole_edge!
  +0.4-4% and +2.4% (loops: the divisions left the loop bodies); TPS allocations fewer.
- Divisions in the bend and its edges (Dec 15 2026; on GPUs Float64 arithmetic bounds these
  kernels, ~2.2 us per division per 1e6 particles per element on an A100): one reciprocal per
  denominator used several times (`inv(x)`: for Duals one division less than `1/x`, otherwise the
  same code). Per particle (Float64): `exact_bend!` 17 -> 13 (1/pt for gp, dgp, y, z; 1/gp_safe),
  a bend edge with a face 34 -> 16 (1/ps in `polar_Y!`, the wedge, Forest's edge), a quadrupole
  edge 11 -> 5 (1/delta, one 1/rel_p in z, the integer ratios of `multipole_edge!` as scalars).
  Not every division: a reciprocal that is about the same in every bend (1/pt of a particle;
  1/((nasty_sqrt + cplus)*(1 + cos_theta)), about 1/4; 1/sinc_thetap) rounds the same way each
  time and its error adds up, so px/pt, xi1, dxi1 and the divisions by sinc_thetap stay (shared:
  Float32 ESR 2 turns rms px +23%, x +35%; a ring of 100 identical bends with faces, 300 turns:
  y, py +5-8%); so does x in `polar_Y!` (as x*ps/(c*ps - s*px): that ring x +7-16%, px +14-34%).
  **Check such changes on a ring of identical bends with faces over hundreds of turns**: ESR has
  faces on few bends, and per kernel against BigFloat they do not show. Not bitwise: Float64 ESR
  at 0.1x amplitude <= 5e-16 after 2 turns, 1.1e-14 after 100; per kernel against BigFloat medians
  -0.04 to +0.10 eps, 90th percentiles -0.17 to +0.21 eps, the maxima (cancellation outliers)
  change both ways; the Float32 error per particle (against Float64; ESR, 10 turns, 4 seeds)
  median -9 to +3%, 90th percentile -9 to +5% (a single changed rounding moves them by ~10%
  either way); the ring above (3 variants): x, px within 0.4%, y, py 1-5% smaller. Instructions
  (aarch64): `exact_bend!` +0.5 to +1.7% (4-5 `fdiv` for 6-7 `fmul`), whole edges +0.1 to +1%;
  inferred code of the SciBmad workload -72 kB. TPS: one inversion instead of several divisions
  (+3% allocations).
- Float32 over many turns (Dec 15 2026): rounding that is the same in every element or turn
  (coherent) adds up linearly and dominates long-term errors; random rounding adds up as a square
  root. Found that way: Yoshida weights rounded one by one did not sum to 1 (every element 1.2e-7
  too long or short: ESR tunes -5e-6/-1e-5), `t_ref` summed in Float32 (3.3e-5 s after 1000 ESR
  turns), the spin norm (|q|^2 - 1 grows linearly), the spin tune (rounded `a`, the same rounding
  of `expq` in every arc bend), `sin(phi0 + small)` near a zero crossing. To tell them apart:
  compare the Float32 tunes and the errors after 10-1000 turns with the parameter-rounding floor
  (Float64 tracking with every parameter rounded to Float32), and the local error per element with
  eps32 times its output. A change that rounds a shared quantity once (a reciprocal 1/pt reused, a
  constant computed per element) must be checked on a ring of identical elements over hundreds of
  turns: ESR and per-kernel BigFloat checks do not show it (a reused 1/sinc in the exact bend: +5-8%
  rms in y, py on 100 identical bends after 300 turns).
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
- Several turns and threads (Dec 14 2026): `track!(bunch, chains; n_turns=1, before_turn=nothing,
  n_chunks=Threads.nthreads(), <launch keywords>)` runs n_turns turns, calling
  `before_turn(b, turn, particles)` before each. With `use_cpu_multithreading` on the CPU (without
  KernelAbstractions) the threads are started once per call: the particles are split into chunks,
  each tracked through all turns by one task with its own `Bunch` (sharing the coordinates except
  the state, below) and serial launches over its rows (`launch!(coords, kc, opts,
  particles::UnitRange)`, `run!(bunch, pc, opts, particles)`); `before_turn` gets the chunk's Bunch
  and rows.
  - Chunks: multiples of M = max(SIMD lane width of `launch!`, 128 B / sizeof(T)) rows (16
    Float64, 32 Float32), about cld(N, n_chunks), the last takes the rest. The lane width makes
    every particle take the path it takes without chunks (SIMD lanes, half-width lanes, single);
    128 B is a multiple of every common cache line (64 B on x86 and most ARM, 128 B on Apple M and
    POWER), so no two threads write one line of a coordinate (if its column starts on a line:
    N·sizeof(T) a multiple of the line size). Nothing is detected at load or precompile time
    (portable, not tuned to one machine). The `UInt8` state of a chunk of 16 rows is 16 B, so 4
    (64-B lines) or 8 (128-B) chunks share each of its lines, and the kernels store to it
    unconditionally (56 `coords.state[i] = vifelse(...)` in `src/`). So each chunk tracks with its
    own copy of the state (`similar`: N bytes, of which only the chunk's rows are copied in and,
    in a `finally`, back); the `Coords` type is the same, so are the kernels. In that copy only
    the chunk's rows are current: `before_turn` must use the state of the chunk's Bunch. Chunks
    of 128 B in every per-particle array (128 particles) were measured and not kept (below).
  - `Threads.@threads :dynamic` over the chunks (it can be nested in another threaded region,
    `:static` cannot). TPS coordinates are threaded as numbers are, in chunks and per launch
    (GTPSA 2 is thread-safe; with GTPSA 1 they were tracked serially): bitwise as serial, static and
    dynamic Descriptors, with spin and a TPS knob in the strengths (8 threads; 200 particles of
    order 3 with 6 variables and a knob: 3.5-4x faster on 1.10, 5-6x on 1.13; Apple M4, other jobs
    running).
  - IBS is the only dependence between particles across chains (statistics of the whole Bunch):
    with an IBS chain (`PreKernelChain.ibs`, set by its inner constructor; a chain built at the
    call is assumed to have one) and several chunks each launch is threaded instead, as before.
    One chunk (`n_chunks = 1`, or N ≤ M, also with IBS): serial launches.
  - Bitwise equal to one serial call per turn: the kernels see global particle indices
    (callbacks, `BatchParam` lanes), chunks are lane aligned, and each chunk's Bunch replays the
    serial `t_ref` recurrence (`t_ref += dt` per chain from the same start; never t0 + n·T, which
    rounds differently). The first chunk writes back `t_ref` and `p_over_q_ref`.
  - Tests (`beamlines_prepared_test.jl`): 45, 301 and 1001 particles in three chunks through
    `n_chunks = 3` (so also with one thread on CI; the last chunk of 45 and 301 Float64, 301 and
    1001 Float32, has SIMD lanes, half-width lanes and a single particle): static, ramps,
    `ramp_update_each_particle`, spin (`q` bitwise), Float32 (also with spin), muons, IBS, TPS,
    the chunk ranges and `before_turn` calls, particles lost at the aperture in every
    chunk (state, and the losses `before_turn` sees per chunk and turn); negative controls: chunks
    of one shared Bunch differ; chunks of 128 particles fail 10 range checks (all but Float32 301,
    whose chunks are the same); without the copy back of the state 1 check fails, without the copy in
    29 (the shared state before passes). CI has a single thread: run them with several threads too.
  - Measured with a prototype of the same design (ESR Float64, Apple M4, ms per turn, best of 4,
    10, 14 threads; serial / threads per launch / chunks of 16 rows): 100 particles
    7.41 / 28.5 / 2.85, 1000 68.9 / 61.4 / 9.3, 10^4 699 / 147 / 73, 10^5 7161 / 989 / 776.
    Threads started once per call vs once per turn on a 32-cell FODO ring (13 µs per turn):
    0.48-0.99, never slower (with efficiency cores a per-turn start waits for the slowest core
    every turn): once per call (maintainer).
  - Chunk size, the implementation (Dec 14 2026; ESR Float64, ms per turn; chunks of 16 rows vs
    of 128 particles). Apple M4 Pro, quiet, 10 threads: 100 particles 3.04 vs 8.03 (one chunk of
    128 is serial), 300 4.45 vs 10.0, 1000 10.0 vs 11.2, 10^4 79.3 vs 80.4; 14 threads, 1000:
    9.28 vs 11.3; spin the same ratios (100: 8.4 vs 29.2); a short ring with 64 and 256
    particles 2.8x slower in chunks of 128. So 16 rows are kept: chunks of 128 leave threads idle
    below ~10^4 particles and gain nothing at 10^4. AMD EPYC 7763 (NERSC), 64 threads, 16 rows,
    serial vs threaded: 100 particles (7 chunks) 10.93 vs 10.12 (1.08x), 1000 (63 chunks) 103 vs
    16.4 (6.3x), 10^4 (chunks of 160) 1029 vs 39.9 (26x), 10^5 10370 vs 288 (36x); FODO 64
    particles (4 chunks) 0.359 vs 0.333 (all these with the state shared). Small chunks ran far
    below one chunk alone there (ESR 1000: 15 ms per turn vs 1.9): false sharing of the state,
    found by tracking with one array at a time private per chunk (jobs alone on a node, each case
    bitwise; scripts in the handoff of Dec 14): a private state alone was as fast as separate
    Bunches, private `v` and `q` gained nothing at N = 1000 (aligned columns; ~20% at N = 300,
    whose columns start mid-line), the range boxed at each dynamic `run!` call (32 B per chain and
    chunk) cost nothing, `:static` scheduling a little only when pinned. With the state copy per
    chunk (the package, 64 threads, before vs after, ms per turn): ESR 100 7.2-9.3 vs 4.3-4.6,
    300 10.2-11.1 vs 6.2-6.4, 1000 15.2-15.5 vs 9.8, 10^4 30.5-34.2 vs 31.4-32.5 (same), spin
    1000 35.3 vs 11.9-13.7, Float32 1000 14.1-14.7 vs 7.4, FODO 256 0.35-0.41 vs 0.11, 1000 0.70
    vs 0.18 (pinned 0.67 vs 0.12), 10^4 and 10^6 the same (10^6: 163 ms unpinned, 107 pinned).
    Apple M4 Pro, 10 threads: ESR 100 3.05-3.10 vs 2.28-2.30, 1000 10.2 vs 9.43, FODO 256 0.209-
    0.215 vs 0.178-0.182; 10^4 and FODO 10^6 the same. The remaining ESR gap (9.8 vs 1.9) is the
    same with separate Bunches: not shared data of BeamTracking (open: clock, L3, the lattice
    data read by every thread). Serial cost of the Dec 14 work: +2.2% at
    1000 particles vs 153b86b, from the Float32 and edge kernels, not the threading (with vs
    without it 0.999); one particle +0.5% (noise).
- Two prepared bugs (Dec 14 2026):
  - A Bunch prepared off the reference of a static Beamline: the first chain baked its
    `reference_momentum_shift!`, which every later turn applied again (pz 0.0051 instead of 0.0011
    after several turns at a 1e-3 offset). When preparing, the Bunch's beta_gamma is now always
    `PreParameter(b -> R_to_beta_gamma(b.species, b.p_over_q_ref))` (`unpack_bl.jl`; it was only
    for a time dependent reference energy); the ESR chain types are unchanged (the zero shift is
    skipped, see above).
  - SaganCavity's `RefState` fields were not lowered to the coordinates' type
    (`sagancavity_bl.jl`): Float64 in Float32 chains, "unsupported use of double value" on Metal,
    also unprepared. Lowered as in the general `universal!`; Metal bitwise equal to CPU Float32.
    Test: no `Float64` in the chain types of a Float32 Bunch. Open: a SaganCavity without
    multipoles fails on Metal (an empty `SVector` becomes `SVector{0,Union{}}` through Adapt);
    whether SaganCavity's own `universal!` shifts an off-reference Bunch is not checked.
- SaganCavity radiation fluctuations (Dec 16 2026): with multipoles they never ran (MethodError:
  `multipole_kick_with_rad!` called `stochastic_radiation!` without `s` and `backend`). The
  builder now passes, in place of `Val{rad_fluctuations}`, the backend of the random numbers or
  `nothing` (none for TPS/Dual coordinates, as `photon_params` elsewhere). Test: the pz variance
  against the textbook quantum excitation (4 cells, n_cells = 0, L_active = 0, Float32, spin, a
  positron Bunch), also accelerating: each cell kicks at its own reference, rescaled by P_k/P1 to
  the exit (without the rescaling the expectation is 17.5% high).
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
