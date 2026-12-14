# Image-charge kick (Bmad image_charge_kick_calc), its hat-weighted
# bin integral, and the image-table kernels.

"""
    image_charge_kick(k, geom, kp)

Longitudinal field at the kick point of an image charge at the source
point stored in `k` (height `kp.y_source`), times `kp.kick_factor`:
the Liénard–Wiechert velocity (`coulomb1`) and acceleration
(`radiate`) terms, without the `q/(4πε₀)` factor. The source moves
with speed `β` along the centroid with the centroid's curvature (zero
on the infinite drifts outside the lattice). `1 − N⋅β′ ≈
1/(2γ²)` and `B⋅(N − β′)` are computed without cancellation
(from `N − t`, `t` the source's direction), in both modes.

# Arguments
- `k`: work struct (`csr_kick1`) describing the source (uses
  `ix_ele_source`, `s_chord_source`, `floor_s`, `L`), from
  `s_source_calc`.
- `geom`: centroid geometry, from `CSRGeometry`.
- `kp`: kick point of an image layer, from `csr_kick_point` with
  `y_source ≠ 0` and the layer's `kick_factor`.

# Returns
- the field described above (including `kp.kick_factor`), in the
  promoted number type of `k`, `geom` and `kp`.
"""
function image_charge_kick(k::NamedTuple, geom::CSRGeometry,
                           kp::NamedTuple)
  ix = k.ix_ele_source
  if 1 <= ix <= length(geom.ele)
    sp = geom.ele[ix].spline
    g_bend = spline_curvature(sp, k.s_chord_source)
  else
    g_bend = zero(promote_type(eltype(geom.start.r), typeof(k.L)))
  end
  theta = k.floor_s.theta
  # Direction of motion at the source point
  t_vec = z_axis(theta)
  # Acceleration vector
  G_vec = kp.beta^2 * g_bend * SVector(-cos(theta), 0.0, sin(theta))

  N_vec = (kp.floor_k.r - k.floor_s.r) / k.L
  theta = kp.floor_k.theta
  # β direction at the kick point
  B_vec = z_axis(theta)

  # 1 - N⋅β′ and N - β′ (β′ = β t) without cancellation,
  # from d = N - t (|N| = |t| = 1) and 1 - β = 1/(γ²(1 + β)): 1 -
  # N⋅β′ = (1 - β) + β|d|²/2 and B⋅(N - β′) = (B - t)⋅d
  # - |d|²/2 + (1 - β) B⋅t
  d_vec = N_vec - t_vec
  dd = dot3(d_vec, d_vec)
  one_m_beta = 1 / (kp.gamma2 * (1 + kp.beta))
  OneNBp3 = (one_m_beta + kp.beta * dd / 2)^3
  NBp_vec = d_vec + one_m_beta * t_vec
  rad_cross_vec = cross(N_vec, cross(NBp_vec, G_vec))

  radiate = dot3(B_vec, rad_cross_vec) / (k.L * OneNBp3)
  B_NBp = dot3(B_vec - t_vec,
               d_vec) - dd / 2 + one_m_beta * dot3(B_vec, t_vec)
  coulomb1 = B_NBp / (kp.gamma2 * k.L^2 * OneNBp3)
  return kp.kick_factor * (radiate + coulomb1)
end

"""
    csr_image_kernel!(b, image, s_source, geom, kp, dz, n_lag)

Image kick for lags i = -n_bin:n_bin, stored at index i + n_bin + 1:
block `b` of `n_lag` consecutive lags, warm-started within a block as
csr_wake_kernel! (the blocks run in parallel, `csr_image_table`).

# Arguments
- `image`: vector of length `2n_bin + 1` (modified), allocated by
  `csr_image_table`.
- `s_source`: vector of the same length (modified): reference s [m]
  of each lag's source (`source_s`).
- `geom`: centroid geometry, from `CSRGeometry`.
- `kp`: kick point with `kp.y_source ≠ 0`, from `csr_kick_point`.
- `dz`: bin width [m]; lag `i` is `i * dz`.
- `n_lag`: lags per work item (`csr_image_table`: `cld(2n_bin + 1,
  n_block)`).
"""
function csr_image_kernel!(b, image, s_source, geom, kp, dz, n_lag)
  n_bin = (length(image) - 1) ÷ 2
  k = csr_kick1(geom, kp)
  for j in (b - 1) * n_lag + 1:min(b * n_lag, length(image))
    k = convert(typeof(k),
                merge(k, (; dz_particles = (j - n_bin - 1) * dz)))
    k, s_chord = s_source_calc(k, geom, kp)
    @inbounds begin
      image[j] = image_charge_kick(k, geom, kp)
      s_source[j] = source_s(geom, k.ix_ele_source, s_chord)
    end
  end
  return nothing
end

"""
    image_kernel_at(k, u, geom, kp) -> (k, K)

Image kick at lag u (the source search starts from the element in
`k`), and the work struct after the search.

# Arguments
- `k`: work struct (`csr_kick1`) whose `ix_ele_source` starts the
  search, from `csr_kick1(geom, kp)` or a previous call.
- `u`: lag [m] (any sign).
- `geom`: centroid geometry, from `CSRGeometry`.
- `kp`: kick point with `kp.y_source ≠ 0`, from `csr_kick_point`.

# Returns
- `(k, K)`: the work struct describing the source, and
  `K = image_charge_kick(k, geom, kp)`.
"""
function image_kernel_at(k::NamedTuple, u, geom::CSRGeometry,
                         kp::NamedTuple)
  k = convert(typeof(k), merge(k, (; dz_particles = u)))
  k, _ = s_source_calc(k, geom, kp)
  return k, image_charge_kick(k, geom, kp)
end

"""
    image_simpson(k, geom, kp, a, b, fa, fm, fb, u0, dz, tol, h_min,
                  depth) -> (k, S)

Adaptive Simpson for S = (∫K, ∫K t) over [a, b], t = (u - u0) /
dz; fa, fm, fb are K at a, (a + b)/2, b. Intervals not wider than
`h_min` are not split (the kernel has round-off noise from the source
search). Each accepted interval `[a, b]` contributes Boole's rule on
its 5 nodes.

# Arguments
- `k`: work struct (`csr_kick1`), warm start of the source searches.
- `geom`, `kp`: as in `image_kernel_at`.
- `a`, `b`: interval ends [m] in lag `u`.
- `fa`, `fm`, `fb`: kernel values at `a`, `(a + b)/2`, `b` (from
  `image_kernel_at`).
- `u0`: lag [m] at which `t = 0`.
- `dz`: bin width [m], the unit of `t`.
- `tol`: absolute tolerance on `S` (halved per split).
- `h_min`: interval width [m] up to which there is no split.
- `depth`: remaining splits (`image_segment` starts with 40).

# Returns
- `(k, S)`: the work struct after the last search, and `S` as an
  `SVector` of 2.
"""
function image_simpson(k, geom, kp, a, b, fa, fm, fb, u0, dz, tol,
                       h_min, depth)
  m = (a + b) / 2
  k, fl = image_kernel_at(k, (a + m) / 2, geom, kp)
  k, fr = image_kernel_at(k, (m + b) / 2, geom, kp)
  g(u, f) = SVector(f, f * (u - u0) / dz)
  h = b - a
  S1 = h / 6 * (g(a, fa) + 4g(m, fm) + g(b, fb))
  S2 = h / 12 * (g(a, fa) + 4g((a + m) / 2, fl) + 2g(m,
      fm) + 4g((m + b) / 2, fr) + g(b, fb))
  if depth <= 0 || h <= h_min || maximum(abs, S2 - S1) <= 15tol
    return k, S2 + (S2 - S1) / 15
  end
  k, Sl = image_simpson(k, geom, kp, a, m, fa, fl, fm, u0, dz,
                        tol / 2, h_min, depth - 1)
  k, Sr = image_simpson(k, geom, kp, m, b, fm, fr, fb, u0, dz,
                        tol / 2, h_min, depth - 1)
  return k, Sl + Sr
end

"""
    image_segment(k, geom, kp, a, b, u0, dz, tol, h_min) -> (k, S)

`S = (∫K, ∫K t)` over `[a, b]`, `t = (u - u0)/dz`, by
`image_simpson` from the kernel at `a`, the midpoint and `b`.

# Arguments
- `k`, `geom`, `kp`, `a`, `b`, `u0`, `dz`, `tol`, `h_min`: as in
  `image_simpson`.

# Returns
- `(k, S)`: as `image_simpson`.
"""
function image_segment(k, geom, kp, a, b, u0, dz, tol, h_min)
  k, fa = image_kernel_at(k, a, geom, kp)
  k, fm = image_kernel_at(k, (a + b) / 2, geom, kp)
  k, fb = image_kernel_at(k, b, geom, kp)
  return image_simpson(k, geom, kp, a, b, fa, fm, fb, u0, dz, tol,
                       h_min, 40)
end

"""
    image_interval_moments(k, geom, kp, m, dz, tol,
                           u_min) -> (k, moments)

Hat-function moments of the image kernel over lag interval m, [m dz,
(m+1) dz]: (∫K t, ∫K (1 - t)), t = u/dz - m. `tol` is the absolute
tolerance on the interval.

The lags of the interval are split by where their sources lie: in the
lattice (`image_lattice_part`), on the infinite drift upstream or
downstream of it (`image_drift_range`). Each part is integrated over
the source position rather than the lag: in a bend or wiggler the
kernel's structure is fine in lag (the forward-cone spike is ~ρ/γ
wide in source position but much narrower in lag, and source
elements cancel to ~1e-4 of themselves in a wiggler), which the
lag-domain Simpson (`image_interval_moments_lag`) does not resolve
at bin-width tolerances. Lattices with an element of zero chord
length use `image_interval_moments_lag`.

# Arguments
- `k`: work struct (`csr_kick1`), warm start of the source searches,
  from `csr_kick1(geom, kp)` or a previous call.
- `geom`, `kp`: as in `image_kernel_at`.
- `m`: integer lag-interval index (callers: `-n_bin-1:n_bin`).
- `dz`: bin width [m].
- `tol`: absolute tolerance, from `image_hat_tol`.
- `u_min`: lag [m] for `image_interval_moments_lag`, from
  `image_u_min`.

# Returns
- `(k, moments)`: the work struct after the last search, and
  `moments = SVector(∫K t, ∫K (1 - t))` (not divided by `dz`).
"""
function image_interval_moments(k, geom, kp, m, dz, tol, u_min)
  any(e -> e.L_chord <= 0, geom.ele) &&
    return image_interval_moments_lag(k, geom, kp, m, dz, tol, u_min)
  a = m * dz
  b = a + dz
  n_el = length(geom.ele)
  # lags of the sources at the lattice start and end (u decreases
  # along the source position)
  _, u_start, _, _ = image_source_node(k, 1, 0.0, geom, kp)
  _, u_end, _, _ = image_source_node(k, n_el, geom.ele[n_el].L_chord,
                                     geom, kp)
  acc = zero(SVector{2,typeof(k.L)})
  # lattice: lags [c, d]
  c = max(a, u_end)
  d = min(b, u_start)
  if d > c
    k, S = image_lattice_part(k, geom, kp, c, d, a, dz, tol)
    acc += S
  end
  # upstream drift: lags [max(a, u_start), b]
  if b > u_start
    k, S = image_drift_range(k, geom, kp, 0, max(a, u_start), b, a,
                             dz, tol)
    acc += S
  end
  # downstream drift: lags [a, min(b, u_end)]
  if a < u_end
    k, S = image_drift_range(k, geom, kp, n_el + 1, a, min(b, u_end),
                             a, dz, tol)
    acc += S
  end
  return k, SVector(acc[2], acc[1] - acc[2])
end

"""
    image_interval_moments_lag(k, geom, kp, m, dz, tol,
                               u_min) -> (k, moments)

`image_interval_moments` by adaptive Simpson in the lag. The
intervals touching u = 0 are split geometrically down to `u_min`
first, so that structure finer than the first Simpson nodes is not
missed (on a drift the kernel peaks at |u| = y/(√2 γ)).

# Arguments
- as `image_interval_moments`; `u_min` is also `image_simpson`'s
  `h_min`.

# Returns
- as `image_interval_moments`.
"""
function image_interval_moments_lag(k, geom, kp, m, dz, tol, u_min)
  a = m * dz
  if m == 0 || m == -1
    sgn = m == 0 ? 1 : -1
    acc = zero(SVector{2,typeof(k.L)})
    x = dz
    while x / 2 > u_min
      lo, hi = minmax(sgn * x / 2, sgn * x)
      k, S = image_segment(k, geom, kp, lo, hi, a, dz,
                           tol * (x / 2) / dz, u_min)
      acc += S
      x /= 2
    end
    lo, hi = minmax(0.0, sgn * x)
    k, S = image_segment(k, geom, kp, lo, hi, a, dz, tol * x / dz,
                         u_min)
    acc += S
  else
    k, acc = image_segment(k, geom, kp, a, a + dz, a, dz, tol, u_min)
  end
  return k, SVector(acc[2], acc[1] - acc[2])
end

# Smallest source panel [m] (below it the lag spans of the nodes reach
# round-off), tolerance relative to an element's (drift panel's) own
# integral, and the first drift panel [m]
const IMAGE_SRC_HMIN = 1e-7
const IMAGE_SRC_RTOL = 1e-8
const IMAGE_DRIFT_H0 = 1e-4

"""
    image_source_node(k, ix, s, geom, kp) -> (k, u, K, theta_sl)

Image kernel at a given source position: element `ix` at chord
position `s`, or the upstream drift (`ix = 0`, `s < 0` from the
lattice start) or downstream drift (`ix = length(geom.ele) + 1`,
`s > 0` past the end).

# Arguments
- `k`: work struct (`csr_kick1`).
- `ix`: source element index, `0:length(geom.ele) + 1`.
- `s`: source position [m] (above).
- `geom`, `kp`: as in `image_kernel_at`.

# Returns
- `k` describing the source, its lag `u` [m], the kernel `K =
  image_charge_kick(k, geom, kp)`, and `k.theta_sl` (angle between
  the source velocity and the line to the kick point).
"""
@inline function image_source_node(k, ix, s, geom, kp)
  k = convert(typeof(k), merge(k, (; ix_ele_source = ix,
                                   dz_particles = zero(k.L))))
  if ix == 0
    k = upstream_drift_at(k, s, path_start_to_kick(geom, kp), geom, kp)
    u = k.dL + k.L / (kp.gamma2 * (1 + kp.beta))
  elseif ix > length(geom.ele)
    k = downstream_drift_at(k, s, path_kick_to_end(geom, kp), geom, kp)
    u = k.dL + k.L / (kp.gamma2 * (1 + kp.beta))
  else
    k, u = ddz_calc_csr(k, s, geom, kp)
  end
  return k, u, image_charge_kick(k, geom, kp), k.theta_sl
end

"""
    image_quad3(u0, K0, um, Km, u1, K1, a, dz) -> S

`S = (∫K, ∫K t)`, `t = (u - a)/dz`, of the quadratic in `u` through
`(u0, K0)`, `(um, Km)`, `(u1, K1)` over the lag range of the nodes,
by 3-point Gauss–Legendre in `u` (exact for the quadratic, and for
`K = 1`, so no derivative of `u` along the source is needed). Nodes
not monotone in `u` (collapsed lag span) use the trapezoid.

# Arguments
- `u0`, `um`, `u1`: lags [m] of the panel's end and middle nodes.
- `K0`, `Km`, `K1`: the kernel there.
- `a`: lag [m] at which `t = 0`.
- `dz`: bin width [m].

# Returns
- `S` as an `SVector` of 2.
"""
@inline function image_quad3(u0, K0, um, Km, u1, K1, a, dz)
  lo, hi = minmax(u0, u1)
  if !(lo < um < hi)
    f = (K0 + K1) / 2 * (hi - lo)
    return SVector(f, f * ((lo + hi) / 2 - a) / dz)
  end
  h = (hi - lo) / 2
  c = (hi + lo) / 2
  p(x) = K0 * (x - um) * (x - u1) / ((u0 - um) * (u0 - u1)) +
         Km * (x - u0) * (x - u1) / ((um - u0) * (um - u1)) +
         K1 * (x - u0) * (x - um) / ((u1 - u0) * (u1 - um))
  r = sqrt(3 / 5)
  S = zero(SVector{2,typeof(K0)})
  for (xi, w) in ((-r, 5 / 9), (0.0, 8 / 9), (r, 5 / 9))
    x = c + h * xi
    f = p(x)
    S += w * h * SVector(f, f * (x - a) / dz)
  end
  return S
end

"""
    image_source_panel(k, geom, kp, ix, s0, s1, n0, nm, n1, a, dz, tol,
                       hsp, inv_g, depth) -> (k, S)

Adaptive integration of `S = (∫K, ∫K t)` over the sources at
positions `[s0, s1]` of element `ix` (`image_source_node`): the
panel and its two halves by `image_quad3`, split while they differ by
more than `15 tol`, Richardson-corrected. A panel longer than `hsp`
is also split while the source velocity can point at the kick point
within it (`θ_sl` changes sign between nodes or `|θ_sl| < 3/γ` at
one): the forward-cone spike. Panels of `2IMAGE_SRC_HMIN` or less are
not split.

# Arguments
- `k`: work struct (`csr_kick1`).
- `geom`, `kp`: as in `image_kernel_at`.
- `ix`: source element index (as `image_source_node`).
- `s0`, `s1`: panel ends [m].
- `n0`, `nm`, `n1`: `(u, K, θ_sl)` at `s0`, the midpoint, `s1`.
- `a`, `dz`: as in `image_quad3`.
- `tol`: absolute tolerance on `S` (halved per split).
- `hsp`: panel length [m] down to which the spike splitting acts (0:
  none).
- `inv_g`: `1/γ`.
- `depth`: remaining splits.

# Returns
- `(k, S)`: the work struct after the last node, and `S`.
"""
function image_source_panel(k, geom, kp, ix, s0, s1, n0, nm, n1, a,
                            dz, tol, hsp, inv_g, depth)
  sl = (3s0 + s1) / 4
  sr = (s0 + 3s1) / 4
  k, ul, Kl, tl = image_source_node(k, ix, sl, geom, kp)
  k, ur, Kr, tr = image_source_node(k, ix, sr, geom, kp)
  nl = (ul, Kl, tl)
  nr = (ur, Kr, tr)
  coarse = image_quad3(n0[1], n0[2], nm[1], nm[2], n1[1], n1[2], a,
                       dz)
  fine = image_quad3(n0[1], n0[2], nl[1], nl[2], nm[1], nm[2], a,
                     dz) +
         image_quad3(nm[1], nm[2], nr[1], nr[2], n1[1], n1[2], a, dz)
  th = (n0[3], nl[3], nm[3], nr[3], n1[3])
  spike = hsp > 0 && (s1 - s0) > hsp &&
          (any(t -> abs(t) < 3inv_g, th) ||
           any(i -> sign(th[i]) != sign(th[i+1]), 1:4))
  if depth <= 0 || (s1 - s0) < 2IMAGE_SRC_HMIN ||
     (!spike && maximum(abs, fine - coarse) <= 15tol)
    return k, fine + (fine - coarse) / 15
  end
  sm = (s0 + s1) / 2
  k, Sl = image_source_panel(k, geom, kp, ix, s0, sm, n0, nl, nm, a,
                             dz, tol / 2, hsp, inv_g, depth - 1)
  k, Sr = image_source_panel(k, geom, kp, ix, sm, s1, nm, nr, n1, a,
                             dz, tol / 2, hsp, inv_g, depth - 1)
  return k, Sl + Sr
end

"""
    image_lattice_part(k, geom, kp, c, d, a, dz, tol) -> (k, S)

`S = (∫K, ∫K t)`, `t = (u - a)/dz`, over the lags `[c, d]` whose
sources are in the lattice, element by element over the chord
position (`image_source_panel`; spike splitting down to `ρ/(8γ)` in
bends). Each element's tolerance is the smaller of its share of
`tol` and `IMAGE_SRC_RTOL` times its own integral: in a wiggler the
elements cancel to ~1e-4 of themselves, so a share of the bin
tolerance alone biases the sum.

# Arguments
- `k`, `geom`, `kp`: as in `image_kernel_at`.
- `c`, `d`: lag range [m] (`c < d`), within the lags of the lattice.
- `a`, `dz`: as in `image_quad3`.
- `tol`: absolute tolerance of the whole interval.

# Returns
- `(k, S)`.
"""
function image_lattice_part(k, geom, kp, c, d, a, dz, tol)
  S = zero(SVector{2,typeof(k.L)})
  d > c || return k, S
  # source positions of the ends (upstream end: lag d). The position
  # is k.s_chord_source: the second return value of s_source_calc is
  # 0 for a source beyond the kick element
  kd = convert(typeof(k), merge(k, (; dz_particles = d)))
  kd, _ = s_source_calc(kd, geom, kp)
  kc = convert(typeof(k), merge(kd, (; dz_particles = c)))
  kc, _ = s_source_calc(kc, geom, kp)
  sd, sc = kd.s_chord_source, kc.s_chord_source
  n_el = length(geom.ele)
  i0 = clamp(kd.ix_ele_source, 1, n_el)
  i1 = clamp(kc.ix_ele_source, 1, n_el)
  inv_g = 1 / kp.gamma
  for ix in i0:i1
    e = geom.ele[ix]
    s0 = ix == kd.ix_ele_source ? clamp(sd, 0.0, e.L_chord) : 0.0
    s1 = ix == kc.ix_ele_source ? clamp(sc, 0.0, e.L_chord) :
         e.L_chord
    s1 > s0 || continue
    hsp = e.g == 0 ? 0.0 : abs(1 / e.g) * inv_g / 8
    k, u0, K0, t0 = image_source_node(k, ix, s0, geom, kp)
    k, um, Km, tm = image_source_node(k, ix, (s0 + s1) / 2, geom, kp)
    k, u1, K1, t1 = image_source_node(k, ix, s1, geom, kp)
    S0 = image_quad3(u0, K0, um, Km, u1, K1, a, dz)
    tol_e = min(tol * (s1 - s0) / e.L_chord,
                IMAGE_SRC_RTOL * max(abs(S0[1]), abs(S0[2]), 1e-300))
    k, Se = image_source_panel(k, geom, kp, ix, s0, s1, (u0, K0, t0),
                               (um, Km, tm), (u1, K1, t1), a, dz,
                               tol_e, hsp, inv_g, 50)
    S += Se
  end
  return k, S
end

"""
    image_drift_part(k, geom, kp, ix, r0, r1, a, dz, tol) -> (k, S)

`S = (∫K, ∫K t)` over the sources on an infinite drift at distances
`[r0, r1]` from the lattice end (`ix = 0`: upstream, `ix =
length(geom.ele) + 1`: downstream): panels growing geometrically
from `IMAGE_DRIFT_H0` outward, each adaptive (`image_source_panel`)
with tolerance as in `image_lattice_part`.

# Arguments
- `k`, `geom`, `kp`: as in `image_kernel_at`.
- `ix`: `0` or `length(geom.ele) + 1`.
- `r0`, `r1`: distances [m] from the lattice end, `0 ≤ r0`.
- `a`, `dz`: as in `image_quad3`.
- `tol`: absolute tolerance of the range.

# Returns
- `(k, S)`.
"""
function image_drift_part(k, geom, kp, ix, r0, r1, a, dz, tol)
  S = zero(SVector{2,typeof(k.L)})
  r1 > r0 || return k, S
  sg = ix == 0 ? -1 : 1
  lo = r0
  while lo < r1
    hi = min(r1, max(2lo, lo + IMAGE_DRIFT_H0))
    s0, s1 = minmax(sg * lo, sg * hi)
    k, u0, K0, t0 = image_source_node(k, ix, s0, geom, kp)
    k, um, Km, tm = image_source_node(k, ix, (s0 + s1) / 2, geom, kp)
    k, u1, K1, t1 = image_source_node(k, ix, s1, geom, kp)
    S0 = image_quad3(u0, K0, um, Km, u1, K1, a, dz)
    tol_p = min(tol * (hi - lo) / (r1 - r0 + 1e-300),
                IMAGE_SRC_RTOL * max(abs(S0[1]), abs(S0[2]), 1e-300))
    k, Sp = image_source_panel(k, geom, kp, ix, s0, s1, (u0, K0, t0),
                               (um, Km, tm), (u1, K1, t1), a, dz,
                               tol_p, 0.0, 1 / kp.gamma, 40)
    S += Sp
    lo = hi
  end
  return k, S
end

"""
    image_drift_range(k, geom, kp, ix, c, d, a, dz, tol) -> (k, S)

`image_drift_part` over the drift sources (`ix` as there) whose lags
are in `[c, d]`; their distances from the lattice end come from
`upstream_drift_source`/`downstream_drift_source`.

# Arguments
- `k`, `geom`, `kp`: as in `image_kernel_at`.
- `ix`: `0` or `length(geom.ele) + 1`.
- `c`, `d`: lag range [m].
- `a`, `dz`, `tol`: as in `image_drift_part`.

# Returns
- `(k, S)`.
"""
function image_drift_range(k, geom, kp, ix, c, d, a, dz, tol)
  d > c || return k, zero(SVector{2,typeof(k.L)})
  at(u) = convert(typeof(k), merge(k, (; dz_particles = u)))
  # u decreases with the distance from the lattice end
  if ix == 0
    _, sd = upstream_drift_source(at(d), geom, kp)
    _, sc = upstream_drift_source(at(c), geom, kp)
    r0, r1 = max(-sc, 0.0), -sd
  else
    _, tc = downstream_drift_source(at(c), geom, kp)
    _, td = downstream_drift_source(at(d), geom, kp)
    r0, r1 = max(td, 0.0), tc
  end
  return image_drift_part(k, geom, kp, ix, r0, r1, a, dz, tol)
end

"""
    csr_image_hat_kernel!(b, rise, fall, geom, kp, dz, tol, u_min,
                          n_int)

Moments for lag intervals m = -n_bin-1:n_bin (index m + n_bin + 2):
block `b` of `n_int` consecutive intervals (the blocks run in
parallel, `csr_image_table`).

# Arguments
- `rise`, `fall`: vectors of length `2n_bin + 2` (modified),
  allocated by `csr_image_table`: the moments `∫K t` and
  `∫K (1 - t)` of `image_interval_moments`.
- `geom`, `kp`, `dz`: as in `csr_image_kernel!`.
- `tol`: absolute tolerance per interval, from `image_hat_tol`.
- `u_min`: from `image_u_min` (see `image_interval_moments`).
- `n_int`: intervals per work item.
"""
function csr_image_hat_kernel!(b, rise, fall, geom, kp, dz, tol, u_min,
                               n_int)
  n_bin = (length(rise) - 2) ÷ 2
  k = csr_kick1(geom, kp)
  for j in (b - 1) * n_int + 1:min(b * n_int, length(rise))
    k, mom = image_interval_moments(k, geom, kp, j - n_bin - 2, dz,
                                    tol, u_min)
    @inbounds rise[j] = mom[1]
    @inbounds fall[j] = mom[2]
  end
  return nothing
end

"""
    csr_image_hat_combine_kernel!(j, image, rise, fall, dz)

Entry `j` of the hat-weighted image table from the interval moments
(one call per entry): image(l) = (∫
over [(l-1)dz, l dz] of K t + ∫ over [l dz, (l+1)dz] of K (1 - t)) /
dz.

# Arguments
- `image`: vector of length `2n_bin + 1` (modified; overwritten),
  index `l + n_bin + 1`.
- `rise`, `fall`: moments from `csr_image_hat_kernel!`.
- `dz`: bin width [m].
"""
function csr_image_hat_combine_kernel!(j, image, rise, fall, dz)
  @inbounds image[j] = (rise[j] + fall[j+1]) / dz
  return nothing
end
