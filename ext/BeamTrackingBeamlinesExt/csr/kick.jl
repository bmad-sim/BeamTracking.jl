# One CSR kick (host side): bin, build the kick table, convolve. Port
# of the per-step part of Bmad's track1_bunch_csr and csr_bin_kicks
# (CSR only, with image charges); csr_table and csr_pz_kick!
# (csr_bl.jl) apply it.

"""
    csr_convolve!(kick, I_int, edge_grad, coef)

`kick[i] = coef * Σ_{k=1}^{i} I_int[k] * edge_grad[i+1-k]`. One work
item per bin, on the backend of `kick`.

# Arguments
- `kick`: kick per bin (modified: overwritten), length `n_bin`.
- `I_int`: bin integrals of the kick integral, from
  `csr_wake_table` (at least `length(kick)` entries).
- `edge_grad`: charge density gradient at the bin edges
  (`bins.edge_dcharge_density_dz` from `csr_bin_particles`).
- `coef`: kick coefficient, from `csr_kick_coef`.

# Returns
- `kick`.
"""
function csr_convolve!(kick::AbstractVector, I_int::AbstractVector,
                       edge_grad::AbstractVector, coef)
  backend = get_backend(kick)
  n = length(kick)
  csr_launch!(csr_convolve_kernel!, _csr_convolve_kernel!, backend, n,
              kick, I_int, edge_grad, coef)
  return kick
end

"""
    csr_image_convolve!(kick, image, charge, coef)

`kick[i] += coef * Σ_{j=1}^{n_bin} image(i - j) * charge[j]`, with
the image kick for lag `l` stored at `image[l + n_bin + 1]`
(`csr_image_table`). Bmad's image-charge sum (all lags, bin charge
rather than its gradient). One work item per bin. Errors unless
`length(image) == 2length(kick) + 1`.

# Arguments
- `kick`: kick per bin (modified: added to), length `n_bin`.
- `image`: image-charge table for lags `-n_bin:n_bin`, from
  `csr_image_table`.
- `charge`: bin charges [C] (`bins.charge` from
  `csr_bin_particles`).
- `coef`: kick coefficient, from `csr_kick_coef`.

# Returns
- `kick`.
"""
function csr_image_convolve!(kick::AbstractVector,
                             image::AbstractVector,
                             charge::AbstractVector, coef)
  length(image) == 2length(kick) + 1 ||
      error("csr_image_convolve!: image must have 2n_bin + 1 entries")
  backend = get_backend(kick)
  n = length(kick)
  csr_launch!(csr_image_convolve_kernel!, _csr_image_convolve_kernel!,
              backend, n, kick, image, charge, coef)
  return kick
end

"""
    count_outside(backend, z, alive, z_center, dz) -> n_outside

Number of live particles outside the kick table
(`csr_count_outside_kernel!` on `backend`), without kicking.

# Arguments
- `backend`: KernelAbstractions backend of `z` and `alive`.
- `z`: particle `z` coordinates [m].
- `alive`: live-particle mask.
- `z_center`: bin centers [m] (`bin_centers(bins)`).
- `dz`: bin width [m] (`bins.dz`).

# Returns
- `n_outside::Int` (0 for an empty `z`).
"""
function count_outside(backend, z, alive, z_center, dz)
  length(z) == 0 && return 0
  # Int32: no 64-bit atomics on some GPUs
  n_outside = KernelAbstractions.zeros(backend, Int32, 1)
  n = length(z)
  csr_launch!(csr_count_outside_kernel!, _csr_count_outside_kernel!,
              backend, n, n_outside, z, alive, z_center, dz)
  return Int(Array(n_outside)[1])
end

"""
    csr_binned_kick(z, q, alive, geom, ix_ele_kick, ds, s_kick, gamma,
                    species, params; kick_factor = 1.0)

One 1D CSR kick up to the Δpz per bin: bin the live particles, build
the kick tables for the kick point at reference position `s_kick` [m]
from the entrance of element `ix_ele_kick`, and convolve. Tracking
interpolates the result per particle (`csr_table`, `csr_pz_kick!`).
The kick covers one step of length `ds` scaled by `L_chord / L`, as
in Bmad.

With `params.n_shield_images > 0` the image-charge kicks of the
shielding plates are added (Bmad's image part of `csr_bin_kicks`),
with the layer sum averaged per `params.image_sum_order`. `kick`
includes them; `I_csr` and `s_source` are for free space only.

Runs as KernelAbstractions kernels on the backend of `z` (deposit,
edge gradient, convolutions). The wake and image tables are always
computed on the CPU (with `Float64` lags for a GPU backend) and
copied to a GPU backend in `csr_float_type(backend)` (`Float32` where
the backend has no `Float64`, e.g. Metal); scalars passed to the
kernels are converted likewise.

The number inputs `z`, `q`, `geom`, `ds`, `s_kick`, `gamma` and
`kick_factor` may be ForwardDiff `Dual` or GTPSA TPS: they are
scalarized (`Beamlines.scalarize`) and the kick is computed in real
numbers. Errors unless `ds > 0`, if fewer than `params.n_bin`
particles are live, `params.bmad_compat` differs from
`geom.bmad_compat`, or `gamma ≤ 1`; and as `csr_bin_particles`.

# Arguments
- `z`: particle `z` coordinates [m].
- `q`: macroparticle charges [C].
- `alive`: live-particle mask.
- `geom`: centroid geometry, from `CSRGeometry`.
- `ix_ele_kick`: index into `geom.ele` of the kick's element.
- `ds`: step length [m] the kick covers (`> 0`).
- `s_kick`: reference position [m] of the kick, from the entrance
  of element `ix_ele_kick`.
- `gamma`: Lorentz factor of the reference particle at the kick point.
- `species`: particle species (`Species`, AtomicAndPhysicalConstants;
  mass and charge enter `csr_kick_coef`).
- `params`: `CSRSettings`.
- `kick_factor`: scales the kick. Tracking uses `1`.

# Returns
- named tuple `(; bins, kick, I_csr, I_int, s_source, images, coef,
  ds_kick)`: `bins` from `csr_bin_particles`; `kick` the Δpz per
  bin; `I_csr`, `I_int`, `s_source` from `csr_wake_table`; `images`
  a vector of one `csr_image_table` `image` per layer; `coef` from
  `csr_kick_coef`; `ds_kick = kick_factor * ds * L_chord / L`.
  Arrays on the backend of `z`.
"""
function csr_binned_kick(z::AbstractVector, q::AbstractVector,
                         alive::AbstractVector{Bool},
                         geom::CSRGeometry,
                         ix_ele_kick::Integer, ds, s_kick, gamma,
                         species::Species, params::CSRSettings;
                         kick_factor = 1.0)
  z = scalar_array(z)
  q = scalar_array(q)
  geom = Beamlines.scalarize(geom)
  ds = Beamlines.scalarize(ds)
  s_kick = Beamlines.scalarize(s_kick)
  gamma = Beamlines.scalarize(gamma)
  kick_factor = Beamlines.scalarize(kick_factor)
  ds > 0 || error("csr_binned_kick: ds must be > 0 (got $ds)")
  n_bin = params.n_bin
  params.bmad_compat == geom.bmad_compat || error(
    "csr_binned_kick: params.bmad_compat and geom.bmad_compat differ")
  count(alive) >= n_bin || error("csr_binned_kick: number of live " *
    "particles ($(count(alive))) is less than n_bin ($n_bin)")
  bins = csr_bin_particles(z, q, alive, params)
  backend = get_backend(z)

  e = geom.ele[ix_ele_kick]
  actual_track_step = ds * (e.L_chord / e.L)

  kp = csr_kick_point(geom, ix_ele_kick, s_kick, gamma; kick_factor)
  # tables on the CPU; for another backend or Float32 particles,
  # Float64 lags
  dz_t = backend isa CPU && !(bins.dz isa Float32) ? bins.dz :
         Float64(bins.dz)
  I_csr, I_int, s_source = to_backend.(Ref(backend),
    csr_wake_table(geom, kp, dz_t, n_bin;
                   all_bin_quadrature = params.all_bin_quadrature &&
                   !params.bmad_compat))

  coef = device_scalar(backend, csr_kick_coef(species, gamma,
      actual_track_step; params.bmad_compat))
  edge = bins.edge_dcharge_density_dz
  kick = KernelAbstractions.zeros(backend, promote_type(typeof(coef),
      eltype(I_int), eltype(edge)), n_bin)
  csr_convolve!(kick, I_int, edge, coef)
  # Shielding: image layer ns at height ns*h with sign (-1)^ns; the
  # factor 2 counts the images above and below. image_layer_weight
  # averages the slowly converging layer sum (params.image_sum_order).
  # let: the closure captures the scalarized arguments (no Core.Box)
  images = let geom = geom, s_kick = s_kick, gamma = gamma,
               kick_factor = kick_factor
    map(1:params.n_shield_images) do ns
      kp_ns = csr_kick_point(geom, ix_ele_kick, s_kick, gamma;
                           y_source = ns * params.beam_chamber_height,
                           kick_factor = (-1)^ns * 2 *
                           image_layer_weight(ns, params) *
                           kick_factor)
      image, _ = csr_image_table(geom, kp_ns, dz_t, n_bin;
                                 bin_integrate = !params.bmad_compat)
      image = to_backend(backend, image)
      csr_image_convolve!(kick, image, bins.charge, coef)
      image
    end
  end
  return (; bins, kick, I_csr, I_int, s_source, images, coef,
          ds_kick = device_scalar(backend,
                                  kick_factor * actual_track_step))
end

"""
    csr_step_result(st) -> NamedTuple

Diagnostics for one kick, per bin, from the intermediates of
`csr_binned_kick` (mirrors Bmad's `diagnostic_output_file` columns).
Arrays are on the backend of the particle coordinates.

# Arguments
- `st`: named tuple from `csr_binned_kick`.

# Returns
- named tuple `(; z_center, charge_per_meter, kick_per_meter,
  I_csr_per_meter, s_source)`: bin centers [m]; bin charge / bin
  width [C/m]; Δpz per bin divided by `kick_factor * ds * L_chord / L`
  of the kick element [1/m] (`st.ds_kick`); the free-space kick
  integral `I_csr` per lag divided by the same length; the reference
  s [m] of the free-space source point per lag.
"""
csr_step_result(st) = (; z_center = bin_centers(st.bins),
                       charge_per_meter = st.bins.charge ./ st.bins.dz,
                       kick_per_meter = st.kick ./ st.ds_kick,
                       I_csr_per_meter = st.I_csr ./ st.ds_kick,
                       s_source = st.s_source)
