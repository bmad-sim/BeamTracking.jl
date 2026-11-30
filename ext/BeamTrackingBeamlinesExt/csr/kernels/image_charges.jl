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
(from `N − t`, `t` the source's direction; D43), in both modes.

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
    g_bend = -spline_d2(sp, k.s_chord_source) / sqrt(1 + spline_d1(sp,
        k.s_chord_source)^2)^3
  else
    g_bend = zero(promote_type(eltype(geom.start.r), typeof(k.L)))
  end
  theta = k.floor_s.theta
  # Direction of motion at the source point
  t_vec = SVector(sin(theta), 0.0, cos(theta))
  # Acceleration vector
  G_vec = kp.beta^2 * g_bend * SVector(-cos(theta), 0.0, sin(theta))

  N_vec = (kp.floor_k.r - k.floor_s.r) / k.L
  theta = kp.floor_k.theta
  # β direction at the kick point
  B_vec = SVector(sin(theta), 0.0, cos(theta))

  # 1 - N⋅β′ and N - β′ (β′ = β t) without cancellation,
  # from d = N - t (|N| = |t| = 1) and 1 - β = 1/(γ²(1 + β)): 1 -
  # N⋅β′ = (1 - β) + β|d|²/2 and B⋅(N - β′) = (B - t)⋅d
  # - |d|²/2 + (1 - β) B⋅t
  d_vec = N_vec - t_vec
  dd = dot3(d_vec, d_vec)
  one_m_beta = 1 / (kp.gamma2 * (1 + kp.beta))
  OneNBp3 = (one_m_beta + kp.beta * dd / 2)^3
  NBp_vec = d_vec + one_m_beta * t_vec
  rad_cross_vec = cross3(N_vec, cross3(NBp_vec, G_vec))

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
tolerance on the interval. The intervals touching u = 0 are split
geometrically down to `u_min` first, so that structure finer than the
first Simpson nodes is not missed (on a drift the kernel peaks at |u|
= y/(√2 γ)).

# Arguments
- `k`: work struct (`csr_kick1`), warm start of the source searches,
  from `csr_kick1(geom, kp)` or a previous call.
- `geom`, `kp`: as in `image_kernel_at`.
- `m`: integer lag-interval index (callers: `-n_bin-1:n_bin`).
- `dz`: bin width [m].
- `tol`: absolute tolerance, from `image_hat_tol`.
- `u_min`: lag [m] down to which the intervals touching 0 are split,
  from `image_u_min`; also `image_simpson`'s `h_min`.

# Returns
- `(k, moments)`: the work struct after the last search, and
  `moments = SVector(∫K t, ∫K (1 - t))` (not divided by `dz`).
"""
function image_interval_moments(k, geom, kp, m, dz, tol, u_min)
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
