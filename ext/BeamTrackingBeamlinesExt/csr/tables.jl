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
    csr_n_block()

Default maximum number of blocks of lags of the kick tables: one per
thread (`Threads.nthreads()`). The tables do not depend on the number
of blocks (the source searches end in the same element, on the same
bracket, whatever their warm start; tested in `kernels_test.jl` and
`shielding_test.jl`), so not on the number of threads either. Within a
block the searches are warm-started and bins share quadrature nodes,
so fewer blocks cost less work: with one thread, one block.
"""
csr_n_block() = Threads.nthreads()

"""
    csr_blocks(f, n_blocks)

`f(b)` for `b in 1:n_blocks`, on the threads (`Threads.@threads`),
or directly for a single block (no task overhead).

- `f`: function of the block number.
- `n_blocks`: number of blocks.
"""
function csr_blocks(f::F, n_blocks) where {F}
  if n_blocks == 1
    f(1)
  else
    Threads.@threads for b in 1:n_blocks
      f(b)
    end
  end
  return nothing
end

"""
    csr_wake_table(geom, kp, dz, n_bin; n_block,
                   all_bin_quadrature = false) -> (I_csr, I_int,
                       s_source)

Kick integral `I_csr`, its integral over each bin `I_int`, and the
reference s of the source point, for lags `i * dz`, `i = 1:n_bin`, at
kick point `kp`. The lags are split into at most `n_block` blocks (one
CPU thread each, `csr_blocks`); a block reuses the previous lag's
source element as the start of the next search. Lag 1 with its bin
integral is a task of its own if `n_block > 1`
(`csr_first_bin_kernel!`). Default: `csr_n_block()` blocks; the tables
do not depend on it. CPU only:
`CSRGeometry` is not isbits (its element vector), and the source
search raises errors and recurses (adaptive quadrature). The tables
are in `table_type(geom, kp, dz)`.

`I_int` for bins `i ≥ 2`: trapezoid in `I_csr`, or with
`all_bin_quadrature` Gauss-Legendre in `u^(1/3)` (8 points for bins
`2:CSR_GL8_LAST` and bins with a breakpoint, else 4) on each panel
between breakpoints around the forward-cone peaks and at the element
entrances of the sources (`csr_bin_quadrature_kernel!`, in blocks as
above).

# Arguments
- `geom`: centroid geometry, from `CSRGeometry`.
- `kp`: kick point, from `csr_kick_point(geom, ...)`.
- `dz`: bin width [m] (`bins.dz` from `csr_bin_particles`).
- `n_bin`: number of lags (`params.n_bin`).
- `n_block`: maximum number of blocks (default `min(n_bin,
  csr_n_block())`).
- `all_bin_quadrature`: bin integral by quadrature (above).

# Returns
- `I_csr`, `I_int`, `s_source` [m]: length-`n_bin` CPU arrays of
  element type `table_type(geom, kp, dz)`.
"""
function csr_wake_table(geom::CSRGeometry, kp::NamedTuple, dz,
                        n_bin;
                        n_block = min(n_bin, csr_n_block()),
                        all_bin_quadrature::Bool = false)
  T = table_type(geom, kp, dz)
  I_csr = zeros(T, n_bin)
  I_int = zeros(T, n_bin)
  s_source = zeros(T, n_bin)
  first_bin() = csr_first_bin_kernel!(I_csr, I_int, s_source, geom,
                                      kp, dz)
  task = n_block > 1 ? Threads.@spawn(first_bin()) : first_bin()
  n_lag = cld(n_bin, n_block)
  csr_blocks(cld(n_bin, n_lag)) do b
    csr_wake_kernel!(b, I_csr, s_source, geom, kp, dz, n_lag)
  end
  if all_bin_quadrature && n_bin > 1
    n_q = cld(n_bin - 1, min(n_bin - 1, n_block))
    csr_blocks(cld(n_bin - 1, n_q)) do b
      csr_bin_quadrature_kernel!(b, I_int, geom, kp, dz, n_q)
    end
  end
  isnothing(task) || wait(task)
  if !all_bin_quadrature
    for j in 1:n_bin-1
      csr_trapezoid_kernel!(j, I_int, I_csr, dz)
    end
  end
  return I_csr, I_int, s_source
end

"""
    csr_image_table(geom, kp, dz, n_bin; n_block,
                    bin_integrate = false, rtol = 1e-6) -> (image,
                        s_source)

Image-charge kick (`image_charge_kick`) and reference s of the source
point for lags `i * dz`, `i = -n_bin:n_bin` (index `i + n_bin + 1`),
at kick point `kp` with `kp.y_source ≠ 0`. Blocks of lags as in
`csr_wake_table`, on the CPU.

`bin_integrate = false` samples the kernel at the lags (Bmad).
`bin_integrate = true` integrates it against the hat function of width
`2dz` centred on each lag (the charge density interpolated linearly
between bin centres), over the source position, element by element
(`image_interval_moments`): adaptive panels, to the smaller of the
element's share of `rtol * dz * max|K|` per interval
(`image_hat_tol`) and `IMAGE_SRC_RTOL` of the element's own integral.
Only lattices with an element of zero chord length use adaptive
Simpson in the lag (`image_interval_moments_lag`), to `rtol * dz *
max|K|`, down to lag widths of `0.01 y/γ`. The kernel's structure can
be much finer than a bin (`~y/γ` on a drift, `~Ls³/24ρ²` in a bend),
which point sampling does not resolve. `s_source` is at the lags in
both cases.

# Arguments
- `geom`: centroid geometry, from `CSRGeometry`.
- `kp`: kick point with `y_source ≠ 0`, from `csr_kick_point(geom,
  ...; y_source)`.
- `dz`: bin width [m] (`bins.dz` from `csr_bin_particles`).
- `n_bin`: number of bins (`params.n_bin`).
- `n_block`: maximum number of blocks (default `min(2n_bin + 1,
  csr_n_block())`).
- `bin_integrate`: hat-weighted bin integral (above).
- `rtol`: relative tolerance of the bin integrals (above).

# Returns
- `image`, `s_source` [m]: length-`2n_bin + 1` CPU arrays of
  element type `table_type(geom, kp, dz)`.
"""
function csr_image_table(geom::CSRGeometry, kp::NamedTuple, dz,
                         n_bin;
                         n_block = min(2n_bin + 1, csr_n_block()),
                         bin_integrate::Bool = false,
                         rtol = 1e-6)
  n = 2n_bin + 1
  T = table_type(geom, kp, dz)
  image = zeros(T, n)
  s_source = zeros(T, n)
  n_lag = cld(n, n_block)
  csr_blocks(cld(n, n_lag)) do b
    csr_image_kernel!(b, image, s_source, geom, kp, dz, n_lag)
  end
  bin_integrate || return image, s_source

  u_min = image_u_min(kp)
  tol = image_hat_tol(geom, kp, image, dz, rtol, u_min)
  rise = zeros(T, n + 1)
  fall = zeros(T, n + 1)
  n_int = cld(n + 1, min(n + 1, n_block))
  csr_blocks(cld(n + 1, n_int)) do b
    csr_image_hat_kernel!(b, rise, fall, geom, kp, dz, tol, u_min, n_int)
  end
  for j in 1:n
    csr_image_hat_combine_kernel!(j, image, rise, fall, dz)
  end
  return image, s_source
end
