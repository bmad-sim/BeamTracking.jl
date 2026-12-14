# Interpolation cell of the kick table (port of the CSR-only branch of
# Bmad's csr_and_sc_apply_kicks; csr_dpz in csr_bl.jl applies it) and
# the count of particles outside a table.

"""
    kick_cell(zp, z_center, dz) -> (i0, inside)

Interpolation cell of a particle at `zp` (`csr_dpz`): `i0` from the
scalar value of `zp` (`Beamlines.scalarize`; Fortran `int` truncation
toward zero, as Bmad), and `inside = true` if `1 ≤ i0 < n_bin` and `r1
= (zp - z_center[i0]) / dz` lies in `[-0.01, 1.01]`. A non-finite `zp`
(NaN, ±Inf) or one at least `n_bin + 1` bins from `z_center[1]` gives
`(0, false)`. The count (`csr_count_outside_kernel!`) and the kick use
the same cells.

# Arguments
- `zp`: longitudinal position [m] of one particle, `z[i]`.
- `z_center`: bin centres [m], `bin_centers(bins)`;
  `n_bin = length(z_center)`.
- `dz`: bin width [m], `bins.dz`.

# Returns
- `i0::Int`: `trunc(Int, (zp - z_center[1]) / dz) + 1`.
  If `inside`, the lower bin of the interpolation cell
  (`z_center[i0]`, `z_center[i0+1]`); otherwise it may lie outside
  `1:n_bin-1`. `0` in the early-return `(0, false)` cases above.
- `inside::Bool`: `true` if the particle is kicked.
"""
@inline function kick_cell(zp, z_center, dz)
  zpp = Beamlines.scalarize(zp)
  u = (zpp - z_center[1]) / dz
  # NaN, Inf or far outside the table: outside (trunc(Int, ·) would
  # throw)
  (isfinite(u) && abs(u) < length(z_center) + 1) || return 0, false
  i0 = trunc(Int, u) + 1   # Fortran int() truncates toward zero
  inside = false
  if 1 <= i0 < length(z_center)
    r1p = (zpp - z_center[i0]) / dz
    inside = oftype(r1p, -0.01) <= r1p <= oftype(r1p, 1.01)
  end
  return i0, inside
end

"""
    csr_count_outside_kernel!(n_outside, z, alive, z_center, dz)

One work item per particle (`_csr_count_outside_kernel!`; see
`csr_launch!`): count the live particles that `csr_dpz` would not
kick (outside the table, `kick_cell`) in `n_outside` (`Int32`).
Modifies nothing else. Launched by `count_outside`.

# Arguments
- `n_outside`: one-element `Int32` array (modified: incremented per
  live particle outside the table).
- `z`: particle longitudinal positions [m].
- `alive`: live-particle mask (`Bool`).
- `z_center`: bin centres [m], `bin_centers(bins)`.
- `dz`: bin width [m], `bins.dz`.
"""
@kernel function csr_count_outside_kernel!(n_outside, @Const(z),
    @Const(alive), @Const(z_center), dz)
  i = @index(Global)
  @inline _csr_count_outside_kernel!(i, n_outside, z, alive, z_center,
                                     dz)
end

@inline function _csr_count_outside_kernel!(i, n_outside, z, alive,
                                            z_center, dz)
  @inbounds if alive[i]
    _, inside = kick_cell(z[i], z_center, dz)
    inside || Atomix.@atomic n_outside[1] += one(eltype(n_outside))
  end
  return nothing
end
