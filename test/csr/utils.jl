# Test utilities (the kick on plain arrays, csr_kick!, at the end).

using AtomicAndPhysicalConstants
using QuadGK: quadgk, gauss

gaussian(z, sigma) = exp(-z^2 / (2sigma^2)) / (sqrt(2pi) * sigma)
dgaussian(z, sigma) = -z / sigma^2 * gaussian(z, sigma)

"""
    steady_state_dpz_ds(z, dlambda, rho, N, gamma; u_max)

Steady-state 1D CSR energy change per unit length, as a relative
momentum change for electrons:

    dδ/ds = -(2/3^(1/3)) N r_e /
        γ ρ^(-2/3) ∫_{-∞}^{z} λ'(z') (z - z')^(-1/3) dz'

with `λ` normalised to 1 and `z > 0` towards the head. The integral
is evaluated with `z - z' = u^(3/2)`, which removes the singularity:
`∫ … = (3/2) ∫₀^∞ λ'(z - u^(3/2)) du`, by `quadgk` up to `u_max`.
"""
function steady_state_dpz_ds(z, dlambda, rho, N, gamma; u_max)
  integral = 1.5 * first(quadgk(u -> dlambda(z - u^1.5), 0.0, u_max;
                                rtol = 1e-12))
  return -(2 / cbrt(3)) * N * R_ELECTRON / gamma * rho^(-2/3) *
      integral
end

"""
    circle_lattice(rho, L_ele, n_ele) -> (L, g, centroid)

`n_ele` sector bends of length `L_ele` and radius `rho`, with the
centroid on the reference orbit.
"""
function circle_lattice(rho, L_ele, n_ele)
  return fill(L_ele, n_ele), fill(1 / rho, n_ele), zeros(n_ele + 1, 6)
end

"""
    gaussian_line_bunch(sigma, Q, n) -> (z, q, alive)

Deterministic line bunch: `n` particles on a uniform grid over ±6σ
with Gaussian charges summing to `Q` [C].
"""
function gaussian_line_bunch(sigma, Q, n)
  z = collect(range(-6sigma, 6sigma; length = n))
  w = gaussian.(z, sigma)
  q = Q .* w ./ sum(w)
  return z, q, fill(true, n)
end

"""
    csr_kick!(pz, z, q, alive, geom, ix_ele_kick, ds, s_kick, gamma,
              species, params; kick_factor = 1.0) -> NamedTuple

One CSR kick on plain arrays, as tracking applies it: the Δpz per bin
of `CSR.csr_binned_kick`, applied by launching the tracking kernel
`CSR.csr_pz_kick!` on a `Bunch` of the scalar `z` and `pz` (in the
number type of `pz`; `alive` false is `STATE_LOST`), with the table
built as `CSR.csr_table` builds it (in the scalar type). Errors if a
live particle is outside the table (`CSR.count_outside`; the kernel
would skip it).
Returns `CSR.csr_step_result`.
"""
function csr_kick!(pz, z, q, alive, geom, ix_ele_kick, ds, s_kick,
                   gamma, species, params; kick_factor = 1.0)
  st = CSR.csr_binned_kick(z, q, alive, geom, ix_ele_kick, ds, s_kick,
                           gamma, species, params; kick_factor)
  T = eltype(pz)
  v = zeros(T, length(pz), 6)
  v[:, BeamTracking.ZI] .= T.(CSR.Beamlines.scalarize.(z))
  v[:, BeamTracking.PZI] .= pz
  b = Bunch(v)
  b.coords.state[.!alive] .= STATE_LOST
  zs = CSR.scalar_array(view(v, :, BeamTracking.ZI))
  Ts = eltype(zs)
  zc, dz = CSR.bin_centers(st.bins), st.bins.dz
  n = CSR.count_outside(CSR.get_backend(zs), zs, alive, zc, dz)
  n == 0 || error("csr_kick!: $n live particle(s) outside the table")
  table = (CSR.csr_table_array(zs, Ts, zc),
           CSR.csr_table_array(zs, Ts, st.kick), Ts(dz))
  BeamTracking.launch!(b.coords,
                       make_kernel_call(CSR.csr_pz_kick!, (table,)))
  pz .= view(v, :, BeamTracking.PZI)
  return CSR.csr_step_result(st)
end

# ---------------------------------------------------------------------
# Free-space and wiggler checks (wiggler_test.jl)
# ---------------------------------------------------------------------

using LinearAlgebra: dot

const Z0_VAC = 376.730313668   # vacuum impedance [Ohm]

"""
    wiggler_K_eff(line, lambda_w, npiece, gamma)

Undulator parameter of the model orbit of `line` (`npiece` constant-
field SBends per period, from test/lattices/wigglers.jl) from its
slippage per period: λ1 = λw (1 + K²/2)/(2γ²) with λ1 = λw − β Δz,
Δz the period's length along the axis. Below the sinusoid's K
(0.997 K at 32 pieces): the orbit angle is piecewise linear.
"""
function wiggler_K_eff(line, lambda_w, npiece, gamma)
  th = 0.0
  dzs = 0.0
  for e in line.line[1:npiece]
    g = e.g_ref
    dzs += (sin(th + g * e.L) - sin(th)) / g
    th += g * e.L
  end
  beta = sqrt(1 - 1 / gamma^2)
  return sqrt(2 * (2gamma^2 * (lambda_w - beta * dzs) / lambda_w - 1))
end

"""
    farfield_ReZ(line, gamma, ks; nth = 600, nph = 64, n_gauss = 8,
                 bands = ()) -> (total, parts)

Re Z [Ohm] at wavenumbers `ks` [1/m] from the energy that one charge
on the planar orbit of `line` (SBends by `g_ref`; other elements
straight) radiates to infinity: Re Z = (π/q²) dW/dω (Stupakov & Zhou,
SLAC-PUB-14332 (2010), Eq. 3) with Jackson, Classical
Electrodynamics, 3rd ed., Eq. (14.67) in SI units:
Re Z = Z0/(16π²) ∫dΩ |A|²,
A = ∫ds n × ((n − β) × β′)/(1 − β⋅n)² exp(ik(s/β − n⋅r)),
β′ = dβ/ds. Straight parts do not radiate, so the infinite lines
before and after are included exactly. Independent of the CSR code.

`n_gauss` Gauss–Legendre nodes per bend; θ (polar angle from the
entrance direction) on a log grid 1e-6…0.1 and a linear grid
0.1…π (`nth` points each), trapezoid; φ: `nph` midpoints on (0, π),
doubled (mirror symmetry of the planar orbit). `parts[i, j]`: the
θ band `bands[i] = (θlo, θhi)` at `ks[j]`.
"""
function farfield_ReZ(line, gamma, ks; nth = 600, nph = 64,
                      n_gauss = 8, bands = ())
  beta = sqrt(1 - 1 / gamma^2)
  xg, wg = gauss(n_gauss)   # Gauss–Legendre on [-1, 1]
  S = Float64[]
  X = Float64[]
  Zp = Float64[]
  TH = Float64[]
  G = Float64[]
  Wt = Float64[]
  s0 = th0 = x0 = z0 = 0.0
  for e in line.line
    L = e.L
    g = hasproperty(e, :g_ref) ? e.g_ref : 0.0
    if g != 0
      for (xi, wi) in zip(xg, wg)
        d = L * (xi + 1) / 2
        push!(S, s0 + d)
        push!(TH, th0 + g * d)
        push!(G, g)
        push!(Zp, z0 + (sin(th0 + g * d) - sin(th0)) / g)
        push!(X, x0 - (cos(th0 + g * d) - cos(th0)) / g)
        push!(Wt, wi * L / 2)
      end
      z0 += (sin(th0 + g * L) - sin(th0)) / g
      x0 -= (cos(th0 + g * L) - cos(th0)) / g
      th0 += g * L
    else
      z0 += L * cos(th0)
      x0 += L * sin(th0)
    end
    s0 += L
  end
  nk = length(ks)
  # |A|² at direction (θ, φ) for every k
  function amp2(t, p)
    n = SVector(sin(t) * cos(p), sin(t) * sin(p), cos(t))
    acc = [zero(SVector{3,ComplexF64}) for _ in 1:nk]
    @inbounds for j in eachindex(S)
      st, ct = sincos(TH[j])
      b = beta * SVector(st, 0.0, ct)
      bp = beta * G[j] * SVector(ct, 0.0, -st)
      nb = n - b
      V = (nb * dot(n, bp) - bp * dot(n, nb)) / (1 - dot(b, n))^2
      phase = S[j] / beta - (n[1] * X[j] + n[3] * Zp[j])
      for i in 1:nk
        acc[i] += (Wt[j] * cis(ks[i] * phase)) * V
      end
    end
    return [real(dot(a, a)) for a in acc]
  end
  ths = unique([exp.(range(log(1e-6), log(0.1); length = nth));
                range(0.1, pi; length = nth)])
  phis = (collect(1:nph) .- 0.5) .* (pi / nph)
  F = zeros(length(ths), nk)
  Threads.@threads for i in eachindex(ths)
    row = zeros(nk)
    for p in phis
      row .+= amp2(ths[i], p)
    end
    F[i, :] .= row .* (2pi / nph) .* sin(ths[i])
  end
  c = Z0_VAC / (16pi^2)
  band(lo, hi) = [c * sum((ths[i+1] - ths[i]) * (F[i, j] + F[i+1, j]) /
                          2 for i in 1:length(ths)-1 if lo <= ths[i] < hi;
                          init = 0.0) for j in 1:nk]
  total = band(0.0, Inf)
  parts = isempty(bands) ? zeros(0, nk) :
          reduce(vcat, [band(b...)' for b in bands])
  return total, parts
end

"""
    frozen_ReZ(line, E, species, ks; zmin, zmax, dz, checks,
               y_lw = nothing, subtract_straight = true,
               n_shield_images = 0, beam_chamber_height = 0.0)

Re Z [Ohm] of the CSR work over `line` on a frozen bunch (linear
response): a narrow Gaussian bump (rms 2 bins) at z = 0 in the window
[zmin, zmax] (bin width `dz`); one kick per element at its entrance
over its length (`CSR.csr_binned_kick`), summed; Re Z =
−(E/e) Re[D̂/Λ̂]/c with D the summed Δpz per bin and Λ the binned
line density (f̂(k) = Σ f(z) e^{−ikz}). Row i: after element
`checks[i]` (increasing).

`y_lw`: instead of the 1D kernel, the exact Liénard–Wiechert field of
the filament at height `y_lw` (`CSR.csr_image_table`, hat-integrated,
weight +1), minus that of a straight line with the same element
lengths if `subtract_straight` (the Coulomb field of the uniform
motion, which the 1D kernel leaves out by construction).
`n_shield_images`, `beam_chamber_height`: parallel plates.
"""
function frozen_ReZ(line, E, species, ks; zmin, zmax, dz, checks,
                    y_lw = nothing, subtract_straight = true,
                    n_shield_images = 0, beam_chamber_height = 0.0)
  n_bin = round(Int, (zmax - zmin) / dz)
  n = 50n_bin
  z = collect(range(zmin, zmax; length = n))
  g = exp.(-z .^ 2 ./ (2 * (2dz)^2))
  qb = 1e-11 .* g ./ sum(g)
  alive = trues(n)
  b = Bunch(zeros(1, 6), nothing, ones(1); species,
            p_over_q_ref = line.line[1].p_over_q_ref)
  set = n_shield_images == 0 ? CSRSettings(; n_bin) :
        CSRSettings(; n_bin, n_shield_images, beam_chamber_height)
  geom = CSR.csr_setup(set, b, line).geom
  gamma = E / massof(species)
  geoms = ((geom, 1.0),)
  if y_lw !== nothing && subtract_straight
    st = Beamline([Drift(L = e.L) for e in line.line]; E_ref = E,
                  species_ref = species)
    geoms = ((geom, 1.0), (CSR.csr_setup(set, b, st).geom, -1.0))
  end
  acc = zeros(n_bin)
  zc = lam = nothing
  out = zeros(length(checks), length(ks))
  ic = 1
  for ix in eachindex(line.line)
    a = CSR.csr_binned_kick(z, qb, alive, geom, ix, line.line[ix].L,
                            0.0, gamma, species, set)
    if y_lw === nothing
      acc .+= a.kick
    else
      for (gm, sg) in geoms
        kp = CSR.csr_kick_point(gm, ix, 0.0, gamma; y_source = y_lw)
        tab, _ = CSR.csr_image_table(gm, kp, a.bins.dz, n_bin;
                                     bin_integrate = true)
        kk = zeros(n_bin)
        CSR.csr_image_convolve!(kk, tab, a.bins.charge, a.coef)
        acc .+= sg .* kk
      end
    end
    if zc === nothing
      zc = CSR.bin_centers(a.bins)
      lam = a.bins.charge ./ a.bins.dz
    end
    if ic <= length(checks) && ix == checks[ic]
      for (j, k) in enumerate(ks)
        ft(f) = sum(f .* cis.(-k .* zc))
        out[ic, j] = -E * real(ft(acc) / ft(lam)) / C_LIGHT
      end
      ic += 1
    end
  end
  return out
end

"""
    wiggler_avg_I_csr(line, species, E, lambda_w, npiece, period,
                      nkick, dz, nb) -> I

The free-space wake table `I_csr` (`CSR.csr_wake_table`, lags
`(1:nb) dz`) averaged over `nkick` kick points spread uniformly over
wiggler period `period` (1-based) of `line`.
"""
function wiggler_avg_I_csr(line, species, E, lambda_w, npiece, period,
                           nkick, dz, nb)
  b = Bunch(zeros(1, 6), nothing, ones(1); species,
            p_over_q_ref = line.line[1].p_over_q_ref)
  geom = CSR.csr_setup(CSRSettings(n_bin = 100), b, line).geom
  gamma = E / massof(species)
  ds = lambda_w / npiece
  I = zeros(nb)
  for j in 0:nkick-1
    sk = j * lambda_w / nkick
    i = floor(Int, sk / ds)
    kp = CSR.csr_kick_point(geom, (period - 1) * npiece + 1 + i,
                            sk - i * ds, gamma)
    I .+= CSR.csr_wake_table(geom, kp, dz, nb)[1]
  end
  return I ./ nkick
end

# Wu, Raubenheimer, Stupakov, PRST-AB 6, 040701 (2003): wiggler wake
# G(ζ) for K ≫ 1, γ → ∞; ζ = γ² kw u/(K² + 2) (u the lag).
# Eq. (9): ζ(Δ, ẑ)
wu_zeta(D, zh) = D / 4 + ((2(1 - cos(D)) - D * sin(D)) *
  (cos(D) * cos(2zh) + sin(D) * sin(2zh)) - 2(1 - cos(D))) / (4D)
# Eq. (3): B(Δ, ẑ)
wu_B(D, zh) = (1 - cos(D) - D * sin(D)) * cos(zh) +
              (D * cos(D) - sin(D)) * sin(zh)
# Δ(ζ, ẑ) by bisection (ζ increases with Δ)
function wu_Delta(z, zh)
  lo, hi = 1e-9, 4z + 20.0
  for _ in 1:200
    mid = (lo + hi) / 2
    wu_zeta(mid, zh) < z ? (lo = mid) : (hi = mid)
  end
  return (lo + hi) / 2
end
"""
    wu_G(ζ; N = 20_000)

Wu et al. (2003) Eq. (11) by the midpoint rule over ẑ ∈ (0, π) with
`N` nodes (integrable (ẑ − ẑs)^(−1/3) singularities; N = 20 000 is
within ~1e-3 of N = 2·10⁶ for ζ in 0.1–7).
"""
function wu_G(z; N = 20_000)
  h = pi / N
  acc = 0.0
  for j in 1:N
    zh = (j - 0.5) * h
    D = wu_Delta(z, zh)
    acc += (sin(D) * cos(zh) + (1 - cos(D)) * sin(zh)) / wu_B(D, zh)
  end
  return 2 / pi * acc * h
end

# Stupakov & Zhou, SLAC-PUB-14332 (2010): Re Z = 4 Z0 θ0² F(k),
# Eqs. (31)-(32), orbit x0 = xa (1 − cos kw z), Nu periods, γ = ∞.
# sin²[π Nu q/kw]/(q² − kw²)², with its limit at q = kw
function sz_S(q, kw, nu)
  d = q^2 - kw^2
  abs(d) < 1e-9 * kw^2 && return (pi * nu / kw)^2 / (4kw^2)
  return sin(pi * nu * q / kw)^2 / d^2
end
"""
F of Eq. (32) in free space (the a, b → ∞ limit of the mode sum), by
`quadgk` with a break at the peak q = kw.
"""
function sz_F_free(k, kw, nu)
  pts = kw < k ? (0.0, kw, k) : (0.0, k)
  return kw^2 * k / (8pi) *
         first(quadgk(q -> sz_S(q, kw, nu), pts...; rtol = 1e-12))
end
"""
F of Eq. (32) between parallel plates of full gap `b` (a → ∞); per
mode by `quadgk` over φ with a break at the peak, k − K cos φ = kw
(rtol 1e-10 there was off by 1.2e-6 once at 158 periods; 1e-12:
4e-13).
"""
function sz_F_plates(k, kw, nu, b)
  s = 0.0
  for n2 in 1:2:10_000
    ky = pi * n2 / b
    ky >= k && break
    K = sqrt(k^2 - ky^2)
    c = (k - kw) / K
    pts = 0 < c < 1 ? (0.0, acos(c), pi / 2) : (0.0, pi / 2)
    s += first(quadgk(p -> sz_S(k - K * cos(p), kw, nu), pts...;
                      rtol = 1e-12))
  end
  return kw^2 * k / (2pi * b) * s
end
sz_ReZ(F, theta0) = 4 * Z0_VAC * theta0^2 * F

"Peak position of `y` on the uniform grid `x` (parabola through the
maximum and its neighbours)."
function parabola_peak(x, y)
  i = argmax(y)
  y0, y1, y2 = y[i-1], y[i], y[i+1]
  return x[i] + (y0 - y2) / (2(y0 - 2y1 + y2)) * (x[2] - x[1])
end
