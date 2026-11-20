# Serial reference implementation (phase 1, non-exported): plain
# loops, Float64, one lag after another with the source search
# starting where the previous lag's search ended (as in Bmad). The
# kernels in kernels/ (launched by binning.jl, tables.jl, kick.jl) are
# tested against these (test/kernels_test.jl).

"""
    csr_bin_particles_reference(z, q, alive, params)

Serial reference of `csr_bin_particles`.

# Arguments
- `z`, `q`, `alive`, `params`: as in `csr_bin_particles`.

# Returns
- `CSRBins` with CPU `Vector{Float64}` `charge`, `n_particle` and
  `edge_dcharge_density_dz`.
"""
function csr_bin_particles_reference(z::AbstractVector,
                                     q::AbstractVector,
                                     alive::AbstractVector{Bool},
                                     params::CSRSettings)
  n_bin = params.n_bin
  pbs = params.particle_bin_span
  n_bin_eff = n_bin - 2 - (pbs + 1)

  any(alive) || error("csr_bin_particles: no live particles")
  z_maxval = maximum(z[i] for i in eachindex(z) if alive[i])
  z_minval = minimum(z[i] for i in eachindex(z) if alive[i])
  z_maxval > z_minval ||
      error("csr_bin_particles: longitudinal width of beam is zero")

  # 1.0000001 prevents round-off problems (Bmad)
  dz = 1.0000001 * (z_maxval - z_minval) / n_bin_eff
  z_center = (z_maxval + z_minval) / 2
  z_min = z_center - n_bin * dz / 2
  dz_particle = pbs * dz

  z0_edge = [z_min + (i - 1) * dz for i in 1:n_bin]
  bins = CSRBins(dz, z0_edge, z0_edge .+ dz / 2, zeros(n_bin),
                 zeros(n_bin), zeros(n_bin))

  for i in eachindex(z)
    alive[i] || continue
    zp = z[i]
    zp0 = zp - dz_particle / 2
    # Fortran nint
    ix0 = round(Int, (zp0 - z_min) / dz, RoundNearestTiesAway)
    for j in 0:pbs+1
      ib = j + ix0
      1 <= ib <= n_bin ||
          error("csr_bin_particles: particle outside bin range (internal error)")
      overlap = triangle_overlap(zp, dz_particle, z0_edge[ib],
                                 z0_edge[ib] + dz)
      bins.n_particle[ib] += overlap
      bins.charge[ib] += overlap * q[i]
    end
  end

  for ib in 2:n_bin
    bins.edge_dcharge_density_dz[ib] = (bins.charge[ib] -
                                        bins.charge[ib-1]) / dz^2
  end
  return bins
end

"""
    csr_convolve_reference!(kick, I_int, edge_grad, coef)

Serial reference of `csr_convolve!`.

# Arguments
- `kick` (modified), `I_int`, `edge_grad`, `coef`: as in
  `csr_convolve!`.

# Returns
- `kick`.
"""
function csr_convolve_reference!(kick::AbstractVector,
                                 I_int::AbstractVector,
                                 edge_grad::AbstractVector, coef)
  n = length(kick)
  for i in 1:n
    acc = zero(eltype(kick))
    for k in 1:i
      acc += I_int[k] * edge_grad[i+1-k]
    end
    kick[i] = coef * acc
  end
  return kick
end

"""
    csr_apply_kicks_reference!(pz, z, alive, bins, kick)

Serial reference of `csr_apply_kicks!` (without `pz_scale`).

# Arguments
- `pz` (modified), `z`, `alive`, `bins`, `kick`: as in
  `csr_apply_kicks!`.

# Returns
- `pz`.
"""
function csr_apply_kicks_reference!(pz::AbstractVector,
                                    z::AbstractVector,
                                    alive::AbstractVector{Bool},
                                    bins::CSRBins,
                                    kick::AbstractVector)
  n_bin = length(kick)
  dz = bins.dz
  zc1 = bins.z_center[1]
  for i in eachindex(pz)
    alive[i] || continue
    zp = z[i]
    # Fortran int() truncates toward zero
    i0 = trunc(Int, (zp - zc1) / dz) + 1
    (i0 < 1 || i0 >= n_bin) && error("csr_apply_kicks!: particle outside the bin range (internal error)")
    r1 = (zp - bins.z_center[i0]) / dz
    r0 = 1 - r1
    (r1 < -0.01 || r1 > 1.01) && error("csr_apply_kicks!: particle outside the bin range (internal error)")
    pz[i] += r0 * kick[i0] + r1 * kick[i0+1]
  end
  return pz
end

"""
    csr_kick_reference!(pz, z, q, alive, geom, ix_ele_kick, ds,
                        s_kick, gamma, species, params;
                        kick_factor = 1.0)

Serial reference of `csr_kick!` (free space and image charges, same
layer weights), without `pz_scale`. One warm-started source walk over
the lags, as Bmad. Number inputs are scalarized as in `csr_kick!`.
Errors if `pz` has an `Integer` element type (before any kick).

# Arguments
- `pz` (modified), `z`, `q`, `alive`, `geom`, `ix_ele_kick`, `ds`,
  `s_kick`, `gamma`, `species`, `params`, `kick_factor`: as in
  `csr_kick!`; the tables and kick are `Float64` arrays.

# Returns
- named tuple of per-bin diagnostics, as `csr_kick!`.
"""
function csr_kick_reference!(pz::AbstractVector, z::AbstractVector,
                             q::AbstractVector,
                             alive::AbstractVector{Bool},
                             geom::CSRGeometry, ix_ele_kick::Integer,
                             ds, s_kick, gamma, species::Species,
                             params::CSRSettings; kick_factor = 1.0)
  check_float_pz("csr_kick_reference!", "pz", pz)
  z = scalar_array(z)
  q = scalar_array(q)
  geom = Beamlines.scalarize(geom)
  ds = Beamlines.scalarize(ds)
  s_kick = Beamlines.scalarize(s_kick)
  gamma = Beamlines.scalarize(gamma)
  kick_factor = Beamlines.scalarize(kick_factor)
  ds > 0 || error("csr_kick_reference!: ds must be > 0 (got $ds)")
  n_bin = params.n_bin
  params.bmad_compat == geom.bmad_compat ||
      error(
          "csr_kick!: params.bmad_compat and geom.bmad_compat differ")
  count(alive) >= n_bin || error("csr_kick!: number of live particles ($(count(alive))) is less than n_bin ($n_bin)")

  e = geom.ele[ix_ele_kick]
  ds_step = ds
  actual_track_step = ds_step * (e.L_chord / e.L)

  bins = csr_bin_particles_reference(z, q, alive, params)
  kp = csr_kick_point(geom, ix_ele_kick, s_kick, gamma; kick_factor)

  # Kick table for lags i*dz, i = 1:n_bin. Each search starts in the
  # element where the previous one ended.
  I_int = zeros(n_bin)
  I_csr = zeros(n_bin)
  s_source = zeros(n_bin)
  k = csr_kick1(Float64; ix_ele_source = ix_ele_kick)
  for i in 1:n_bin
    k = convert(typeof(k), merge(k, (; dz_particles = i * bins.dz)))
    k, s_chord = s_source_calc(k, geom, kp)
    k = I_csr_calc(k, i, bins.dz, geom, kp, i == 1 ? 0.0 : I_csr[i-1])
    I_csr[i] = k.I_csr
    I_int[i] = k.I_int_csr
    s_source[i] = source_s(geom, k.ix_ele_source, s_chord)
  end
  # Bins i ≥ 2 by quadrature (one warm-started walk) instead of the
  # trapezoid
  if params.all_bin_quadrature && !params.bmad_compat
    k = csr_kick1(Float64; ix_ele_source = ix_ele_kick)
    for i in 2:n_bin
      k, I_int[i] = I_csr_quadrature(k, (i - 1) * bins.dz,
                                     i * bins.dz, geom, kp,
                                     N_BIN_QUAD)
    end
  end

  coef = csr_kick_coef(species, gamma, actual_track_step;
                       params.bmad_compat)
  kick = zeros(n_bin)
  csr_convolve_reference!(kick, I_int, bins.edge_dcharge_density_dz,
                          coef)

  # Image charges: lags -n_bin:n_bin, one warm-started walk; kick(i)
  # += coef Σ_j image(i - j) charge(j)
  for ns in 1:params.n_shield_images
    kp_ns = csr_kick_point(geom, ix_ele_kick, s_kick, gamma;
                         y_source = ns * params.beam_chamber_height,
                         kick_factor = (-1)^ns * 2 *
                         image_layer_weight(ns, params) * kick_factor)
    image = zeros(2n_bin + 1)
    k = csr_kick1(Float64; ix_ele_source = ix_ele_kick)
    for i in -n_bin:n_bin
      k = convert(typeof(k), merge(k, (; dz_particles = i * bins.dz)))
      k, _ = s_source_calc(k, geom, kp_ns)
      image[i+n_bin+1] = image_charge_kick(k, geom, kp_ns)
    end
    # Default: hat-weighted bin integral of the kernel (moments over
    # lag intervals m = -n_bin-1:n_bin)
    if !params.bmad_compat
      u_min = image_u_min(kp_ns)
      tol = image_hat_tol(geom, kp_ns, image, bins.dz, 1e-6, u_min)
      mom = Vector{SVector{2,Float64}}(undef, 2n_bin + 2)
      for m in -n_bin-1:n_bin
        k, mom[m+n_bin+2] = image_interval_moments(k, geom, kp_ns, m,
            bins.dz, tol, u_min)
      end
      for i in -n_bin:n_bin
        image[i+n_bin+1] = (mom[i+n_bin+1][1] + mom[i+n_bin+2][2]) /
            bins.dz
      end
    end
    for i in 1:n_bin
      acc = 0.0
      for j in 1:n_bin
        acc += image[i-j+n_bin+1] * bins.charge[j]
      end
      kick[i] += coef * acc
    end
  end
  csr_apply_kicks_reference!(pz, z, alive, bins, kick)

  ds_kick = kick_factor * actual_track_step
  return (; z_center = bins.z_center,
          charge_per_meter = bins.charge ./ bins.dz,
          kick_per_meter = kick ./ ds_kick,
          I_csr_per_meter = I_csr ./ ds_kick, s_source)
end
