# Kick tables per lag (host side): free-space wake table and
# image-charge tables.

"""
    table_type(geom, kp, dz)

Number type of the kick tables: promoted from the geometry, the kick
point and the bin width.

# Arguments
- `geom`: `CSRGeometry`.
- `kp`: `csr_kick_point`, from `csr_kick_point(geom, ...)`.
- `dz`: bin width [m] (`bins.dz` from `csr_bin_particles`).

# Returns
- the float type promoted from the number types of `geom` and `kp`
  and `typeof(dz)`.
"""
table_type(geom::CSRGeometry{T}, kp::NamedTuple,
           dz) where {T} = float(promote_type(T, typeof(kp.gamma),
                                              typeof(dz)))

"""
    csr_wake_table(geom, kp, dz, n_bin, backend; n_block,
                   all_bin_quadrature = false) -> (I_csr, I_int,
                       s_source)

Kick integral `I_csr`, its integral over each bin `I_int`, and the
reference s of the source point, for lags `i * dz`, `i = 1:n_bin`, at
kick point `kp`. The lags are split into at most `n_block` blocks (one
CPU thread each, `Threads.@threads`); a block reuses the previous
lag's source element as the start of the next search. Default: 4
blocks per thread. CPU only: `CSRGeometry` is not isbits (its element
vector), and the source search raises errors and recurses (adaptive
quadrature). The tables are in `table_type(geom, kp, dz)`.

`I_int` for bins `i ≥ 2`: trapezoid in `I_csr`, or with
`all_bin_quadrature` Simpson in `u^(1/3)` with 8 intervals (9 nodes)
per bin (`I_csr_quadrature`; 9 source solves per bin, in blocks as
above).

# Arguments
- `geom`: centroid geometry, from `CSRGeometry`.
- `kp`: kick point, from `csr_kick_point(geom, ...)`.
- `dz`: bin width [m] (`bins.dz` from `csr_bin_particles`).
- `n_bin`: number of lags (`params.n_bin`).
- `backend`: KernelAbstractions backend of the tables (the CPU;
  `table_backend`).
- `n_block`: maximum number of blocks (default `min(n_bin, 4 *
  Threads.nthreads())`).
- `all_bin_quadrature`: bin integral by quadrature (above).

# Returns
- `I_csr`, `I_int`, `s_source` [m]: length-`n_bin` arrays on
  `backend`, element type `table_type(geom, kp, dz)`.
"""
function csr_wake_table(geom::CSRGeometry, kp::NamedTuple, dz,
                        n_bin, backend;
                        n_block = min(n_bin, 4 * Threads.nthreads()),
                        all_bin_quadrature::Bool = false)
  T = table_type(geom, kp, dz)
  I_csr = KernelAbstractions.zeros(backend, T, n_bin)
  I_int = KernelAbstractions.zeros(backend, T, n_bin)
  s_source = KernelAbstractions.zeros(backend, T, n_bin)
  n_lag = cld(n_bin, n_block)
  Threads.@threads for b in 1:cld(n_bin, n_lag)
    csr_wake_kernel!(b, I_csr, I_int, s_source, geom, kp, dz, n_lag)
  end
  if n_bin > 1
    if all_bin_quadrature
      n_q = cld(n_bin - 1, min(n_bin - 1, n_block))
      Threads.@threads for b in 1:cld(n_bin - 1, n_q)
        csr_bin_quadrature_kernel!(b, I_int, geom, kp, dz, n_q,
                                   N_BIN_QUAD)
      end
    else
      for j in 1:n_bin-1
        csr_trapezoid_kernel!(j, I_int, I_csr, dz)
      end
    end
  end
  return I_csr, I_int, s_source
end

"""
    csr_image_table(geom, kp, dz, n_bin, backend; n_block,
                    bin_integrate = false, rtol = 1e-6) -> (image,
                        s_source)

Image-charge kick (`image_charge_kick`) and reference s of the source
point for lags `i * dz`, `i = -n_bin:n_bin` (index `i + n_bin + 1`),
at kick point `kp` with `kp.y_source ≠ 0`. Blocks of lags as in
`csr_wake_table`. CPU backend only.

`bin_integrate = false` samples the kernel at the lags (Bmad).
`bin_integrate = true` integrates it against the hat function of width
`2dz` centred on each lag (the charge density interpolated linearly
between bin centres), by adaptive Simpson with absolute tolerance
`rtol * dz * max|K|` per interval (`image_hat_tol`), down to lag
widths of `0.01 y/γ`. The kernel's structure can be much finer than a
bin (`~y/γ` on a drift, `~Ls³/24ρ²` in a bend), which point
sampling does not resolve (docs, "Physics decisions", D20). `s_source`
is at the lags in both cases.

# Arguments
- `geom`: centroid geometry, from `CSRGeometry`.
- `kp`: kick point with `y_source ≠ 0`, from `csr_kick_point(geom,
  ...; y_source)`.
- `dz`: bin width [m] (`bins.dz` from `csr_bin_particles`).
- `n_bin`: number of bins (`params.n_bin`).
- `backend`: KernelAbstractions backend of the tables (the CPU;
  `table_backend`).
- `n_block`: maximum number of blocks (default `min(2n_bin + 1, 4 *
  Threads.nthreads())`).
- `bin_integrate`: hat-weighted bin integral (above).
- `rtol`: relative tolerance of the adaptive Simpson (above).

# Returns
- `image`, `s_source` [m]: length-`2n_bin + 1` arrays on
  `backend`, element type `table_type(geom, kp, dz)`.
"""
function csr_image_table(geom::CSRGeometry, kp::NamedTuple, dz,
                         n_bin, backend;
                         n_block = min(2n_bin + 1,
                                       4 * Threads.nthreads()),
                         bin_integrate::Bool = false,
                         rtol = 1e-6)
  n = 2n_bin + 1
  T = table_type(geom, kp, dz)
  image = KernelAbstractions.zeros(backend, T, n)
  s_source = KernelAbstractions.zeros(backend, T, n)
  n_lag = cld(n, n_block)
  Threads.@threads for b in 1:cld(n, n_lag)
    csr_image_kernel!(b, image, s_source, geom, kp, dz, n_lag)
  end
  bin_integrate || return image, s_source

  u_min = image_u_min(kp)
  tol = image_hat_tol(geom, kp, image, dz, rtol, u_min)
  rise = KernelAbstractions.zeros(backend, T, n + 1)
  fall = KernelAbstractions.zeros(backend, T, n + 1)
  n_int = cld(n + 1, min(n + 1, n_block))
  Threads.@threads for b in 1:cld(n + 1, n_int)
    csr_image_hat_kernel!(b, rise, fall, geom, kp, dz, tol, u_min, n_int)
  end
  for j in 1:n
    csr_image_hat_combine_kernel!(j, image, rise, fall, dz)
  end
  return image, s_source
end
