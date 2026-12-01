# The CSR kick of a slice in its kernel chain (as ibs_kick): the kick
# table is computed host-side from the bunch at the slice entrance (a
# PreParameter when preparing, so at the call), then csr_pz_kick!
# interpolates it per particle. c is (; st, ix, k, n_slices), st from
# csr_setup (csr/setup.jl).
@inline function csr_kick(kc, bunch, c, s0, L_slice, preparing)
  if preparing
    table = PreParameter(csr_table, (c, s0, L_slice))
  else
    table = csr_table(bunch, c, s0, L_slice)
  end
  return push(kc, make_kernel_call(csr_pz_kick!, (table,)))
end

"""
    csr_table(bunch, c, s0, L_slice) -> (z_center, kick, dz)

Kick table of one slice for the bunch as it is now: the bins and the
Δpz per bin from `csr_binned_kick` (one kick covering `L_slice` at
`s0` from the element entrance, with γ from `bunch.p_over_q_ref`),
or, for a replay, those recorded. Calls `settings.diagnostics` and
appends to `settings.record`. In the number type of the scalar `z`
coordinates, on their device. Errors if the bunch has another number
of particles than at `csr_setup`, fewer than `n_bin` live particles
(computed kick), or a live particle lies outside a replayed table (a
computed table covers the live particles: its grid extends at least
1.5 bins beyond them, `csr_bin_particles`).

# Arguments
- `bunch`: the `Bunch` at the slice entrance.
- `c`: `(; st, ix, k, n_slices)`: `st` from `csr_setup` (or a `Ref`
  of it, `csr_state`), the element index, the slice number and the
  number of slices.
- `s0`: slice entrance [m] from the element entrance.
- `L_slice`: slice length [m].
"""
function csr_table(bunch, c, s0, L_slice)
  st = csr_state(c.st)
  s = st.settings
  v = bunch.coords.v
  size(v, 1) == length(st.q) || error("CSRSettings: the bunch has " *
    "$(size(v, 1)) particles, $(length(st.q)) at the setup")
  alive = bunch.coords.state .== BeamTracking.STATE_ALIVE
  zs = scalar_array(view(v, :, BeamTracking.ZI))
  if isnothing(s.replay)
    n_live = count(alive)
    n_live >= s.n_bin || error("CSRSettings: $n_live live " *
      "particle(s) at the kick of element $(c.ix), slice $(c.k); " *
      "n_bin = $(s.n_bin) needs at least as many")
    species = bunch.species
    gamma = R_to_E(species, Beamlines.scalarize(bunch.p_over_q_ref)) /
            massof(species)
    r = csr_binned_kick(zs, st.q, alive, st.geom, c.ix, L_slice, s0,
                        gamma, species, s)
    bins, kick = r.bins, r.kick
    isnothing(s.diagnostics) ||
      s.diagnostics(c.ix, c.k, float(s0), csr_step_result(r))
    isnothing(s.record) || push!(s.record, (; ix = c.ix, k = c.k,
      n_slices = c.n_slices, bins, kick))
  else
    p = s.replay[st.replay_ix[(c.ix, c.k)]]
    bins, kick = p.bins, p.kick
  end
  zc = bin_centers(bins)
  if !isnothing(s.replay)
    n = count_outside(get_backend(zs), zs, alive, zc, bins.dz)
    n == 0 || error("CSRSettings: $n live particle(s) outside the " *
      "bin range of the replayed kick in element $(c.ix)")
  end
  T = eltype(zs)
  return (csr_table_array(zs, T, zc),
          csr_table_array(zs, T, kick), T(bins.dz))
end

# A table column in the number type T of the particles zs, on their
# device
csr_table_array(zs, T, x) = get_backend(zs) isa CPU ?
  convert(Vector{T}, x) :
  copyto!(similar(zs, T, length(x)), convert(Vector{T}, Array(x)))

# Δpz of one particle at the scalar value of z, and whether it is
# inside the table (kick_cell)
@inline function csr_dpz(zp, z_center, kick, dz)
  zp = Beamlines.scalarize(zp)
  i0, inside = kick_cell(zp, z_center, dz)
  inside || return zero(dz), false
  @inbounds begin
    r1 = (zp - z_center[i0]) / dz
    r0 = 1 - r1
    dk = r0 * kick[i0] + r1 * kick[i0+1]
  end
  return dk, true
end

# A SIMD vector of particles: the same cells and arithmetic per lane,
# the table read by gathers (30% faster than a loop over the lanes for
# 10^5 particles, bitwise equal; 2026-11-29). A NaN, Inf or far-away z
# is outside before the conversion to Int (fptosi)
@inline function csr_dpz(zp::BeamTracking.SIMD.Vec{N}, z_center, kick,
                         dz) where {N}
  S = BeamTracking.SIMD
  T = eltype(zp)
  n = length(z_center)
  u = (zp - z_center[1]) / dz
  ok = abs(u) < T(n + 1)
  # (truncation toward zero, as kick_cell)
  i0 = convert(S.Vec{N,Int}, S.vifelse(ok, u, zero(u))) + 1
  in_range = ok & (i0 >= 1) & (i0 < n)
  j = S.vifelse(in_range, i0, one(i0))
  r1 = (zp - S.vgather(z_center, j)) / dz
  inside = in_range & (r1 >= T(-0.01)) & (r1 <= T(1.01))
  r0 = 1 - r1
  dk = r0 * S.vgather(kick, j) + r1 * S.vgather(kick, j + 1)
  return S.vifelse(inside, dk, zero(dk)), inside
end

# pz += Δpz for live particles inside the table (all, see csr_table).
# The kick is a real number: only the value of pz changes
BeamTracking.@makekernel fastgtpsa=false function csr_pz_kick!(i,
    coords::BeamTracking.Coords, table)
  v = coords.v
  alive = (coords.state[i] == BeamTracking.STATE_ALIVE)
  dk, inside = csr_dpz(v[i, BeamTracking.ZI], table...)
  pz = v[i, BeamTracking.PZI]
  v[i, BeamTracking.PZI] = BeamTracking.vifelse(alive & inside,
                                                pz + dk, pz)
end
