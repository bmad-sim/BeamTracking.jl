# Types: settings, centroid geometry, bins.

# Floor positions are NamedTuples `(; r, theta, s)`: position `r = (X, Y, Z)` [m] (an
# `SVector{3}`), horizontal orientation angle `theta` [rad] and the reference `s` [m] from the
# start of the lattice that the position belongs to (an element end, the kick point or a
# source point). Produced by `planar_survey`, `advance_floor`, `advance_floor_patch`,
# `centroid_floor`, `csr_kick_point` and the source-point functions.

"""
    CSRElementInfo

Per-element centroid geometry (Bmad `csr_ele_info_struct`). The
centroid "chord" is the line from the centroid position at the element
entrance to the centroid position at the exit. `spline` gives the
centroid offset from the chord as a function of distance along the
chord. Number type `T` promoted from the arguments (as a float); the
floor positions are NamedTuples `(; r, theta, s)` (above). Built by
`CSRGeometry` (`geom.ele[i]`).

# Fields
- `L`: element (reference) length [m].
- `g`: reference curvature [1/m] (0 for straight elements).
- `ref_floor0`, `ref_floor1`: reference floor position at the
  entrance and exit (their `s`: the reference s [m] of the element
  ends).
- `floor0`, `floor1`: centroid floor position at the entrance and
  exit.
- `theta_chord`: angle [rad] of the chord in the floor Z-X plane.
- `L_chord`: chord length [m]; negative if the centroid moves
  backwards in the element.
- `spline`: coefficients `c` of the centroid offset from the chord,
  `c[1] + c[2] u + c[3] u² + c[4] u³` at chord distance `u`
  (`spline_val`); zero for a chord shorter than `1e-8`.
- `dL_s`: centroid path length minus `L_chord` [m].
"""
struct CSRElementInfo{T<:Number}
  L::T                         # Element (reference) length
  # Reference curvature (0 for straight elements)
  g::T
  # Reference floor positions at the entrance and exit
  ref_floor0::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  ref_floor1::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  # Centroid floor positions at the entrance and exit
  floor0::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  floor1::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  # Angle of the chord in the floor Z-X plane
  theta_chord::T
  # Chord length. Negative if the centroid moves backwards in the
  # element
  L_chord::T
  # Centroid offset from the chord vs. chord distance
  spline::SVector{4,T}
  dL_s::T                      # Centroid path length minus L_chord
end

function CSRElementInfo(L, g, ref_floor0::NamedTuple,
                        ref_floor1::NamedTuple, floor0::NamedTuple,
                        floor1::NamedTuple, theta_chord, L_chord,
                        spline::StaticVector{4}, dL_s)
  T = float(promote_type(typeof(L), typeof(g),
                         map(f -> promote_type(eltype(f.r), typeof(f.theta),
                                               typeof(f.s)),
                             (ref_floor0, ref_floor1, floor0, floor1))...,
                         typeof(theta_chord), typeof(L_chord),
                         eltype(spline), typeof(dL_s)))
  return CSRElementInfo{T}(L, g, ref_floor0, ref_floor1,
                           floor0, floor1, theta_chord, L_chord,
                           spline, dL_s)
end

"""
    CSRGeometry

Centroid geometry for a beamline: `start` is the centroid floor
position at the start of the lattice (Bmad `eleinfo(0)%floor1`), and
`ele[i]` the information for element `i`. Number type `T` as
`CSRElementInfo`. Built by the `CSRGeometry(L, g, ...)` constructors.

# Fields
- `start`: centroid floor position `(; r, theta, s)` at the start of
  the lattice.
- `ele`: `Vector{CSRElementInfo{T}}`, one entry per element.
- `bmad_compat`: the constructor's `bmad_compat`; must equal
  `CSRSettings` `bmad_compat` in `csr_kick!`.
"""
struct CSRGeometry{T<:Number}
  start::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  ele::Vector{CSRElementInfo{T}}
  bmad_compat::Bool
end

"""
    CSRBins

Longitudinal bins. Bin `i` spans `[z0_edge[i], z0_edge[i] + dz)`.
`edge_dcharge_density_dz[i]` is the charge density gradient at the
left edge of bin `i`: `(charge[i] - charge[i-1]) / dz²` (zero for `i
= 1`). Arrays live on the backend of the particle coordinates.
Produced by `csr_bin_particles` (and `csr_bin_particles_reference`).

# Fields
- `dz`: bin width [m].
- `z0_edge`: left edge [m] of each bin.
- `z_center`: center [m] of each bin, `z0_edge .+ dz / 2`.
- `charge`: charge [C] deposited in each bin.
- `n_particle`: particle weight in each bin (sum of the triangle
  overlaps).
- `edge_dcharge_density_dz`: charge density gradient [C/m²] at the
  left edge of each bin.
"""
struct CSRBins{T,V<:AbstractVector,W<:AbstractVector}
  dz::T
  z0_edge::V
  z_center::V
  charge::W
  n_particle::V
  edge_dcharge_density_dz::W
end

"""
    N_BIN_QUAD

Simpson intervals per bin in `u^(1/3)` for `all_bin_quadrature` (9
nodes per bin).
"""
const N_BIN_QUAD = 8

"""
    CSRSettings(; n_bin = 40, particle_bin_span = 2,
                n_shield_images = 0, beam_chamber_height = 0.0,
                image_sum_order = 8, all_bin_quadrature = true,
                bmad_compat = false, on = ele -> true,
                centroid_start = nothing, diagnostics = nothing,
                record = nothing, replay = nothing)

Settings of 1D CSR: the parameters of the calculation (names follow
Bmad's `space_charge_com` components) and, for CSR kicks during
tracking through a `Beamline`, which elements are kicked, the
centroid orbit, diagnostics and the recording and replay of kicks.
The constructor errors if a constraint below is not met.

During tracking, one kick is applied at the entrance of each slice
(`n_slices` of the element; a whole element is one slice), covering
the slice length, computed for the reference energy of the bunch
there. Kicked are the bending elements (nonzero `g_ref`) and every
element after the first bend of the line, except zero-length elements,
elements tracked with `SaganCavity`, and elements where `on(ele)` is
false. Bunch coordinates and element parameters may be ForwardDiff
`Dual` or GTPSA TPS; no derivatives are tracked through the kick (see
`csr_kick!`). Bends out of the horizontal plane are an error.

# Fields
- `n_bin`: Number of longitudinal bins. Must satisfy `n_bin - 2 -
  (particle_bin_span + 1) ≥ 1`.
- `particle_bin_span`: Width of each particle's triangular charge
  distribution, in units of the bin width. At least 1.
- `n_shield_images`: Number of image-charge layers for shielding by
  parallel plates (0 = free space; must be ≥ 0). Layer `n` is a pair
  of images at heights `±n * beam_chamber_height` with sign
  `(-1)^n`, as in Bmad.
- `beam_chamber_height`: Height of the beam chamber [m], i.e. the
  distance between the plates. Must be positive when `n_shield_images
  > 0`.
- `image_sum_order`: Order `k` of the averaging applied to the
  image-layer sum (0 = plain sum, at most 60). The layer terms
  alternate in sign and decay only as ~1/n, so the plain sum converges
  slowly. With `M = n_shield_images`, the kick is the binomially
  weighted average `2^-k Σ_j C(k, j) S_{M-k+j}` of the partial sums
  `S_m` (free space plus layers 1..m), i.e. layer `n` is weighted by
  `2^-k Σ_{j ≥ n-M+k} C(k, j)` (1 for `n ≤ M - k`); `k` is capped
  at `M`. Default 8: with `M ≥ 32` the steady-state kick agrees with
  a 1024-layer reference to ~1e-6 (docs, "Physics decisions", D24).
  Use `M` of 32–64 when the chamber height is comparable to or
  smaller than the bunch length. Ignored with `bmad_compat = true`
  (Bmad: plain sum).
- `all_bin_quadrature`: Integrate the kick integrand over every bin by
  quadrature (Simpson in `u^(1/3)`, 8 intervals (9 nodes) per bin),
  instead of the trapezoid `(I_csr[i] + I_csr[i-1]) dz / 2` for bins
  `i ≥ 2`. Default `true` (docs, "Physics decisions", V5). `false`
  integrates by quadrature over the first bin only. Ignored with
  `bmad_compat = true` (Bmad: trapezoid).
- `bmad_compat`: If `true`, reproduce Bmad expressions that BeamTracking
  replaces, for like-for-like comparison with Bmad output. Default
  `false`. 1. `dspline_len` s⁴ term: Bmad uses `9c₃²`, the
  integral gives `9c₃²/5` (docs, "Physics decisions", V1). 2.
  First-bin kick integral when the source lies outside the kick
  element: Bmad holds `I_csr` constant over the rest of the bin (2/3
  of the integral in steady state); BeamTracking integrates by quadrature
  (docs, "Physics decisions", V5). 3. Image charges, source ahead of
  the kick point: Bmad gives the source the reverse direction of
  motion, and does not look for sources beyond the end of the kick
  element (docs, "Physics decisions", V8). 4. Image charges: Bmad
  samples the image kernel at the bin centres and sums the layers
  plainly; BeamTracking integrates the kernel against the bin hat function
  and averages the layer sum (`image_sum_order`). 5. Path-length
  excess of the centroid over the source–kick line (retardation):
  Bmad's small-angle form `½∫(x′ - dθ)²` (`dspline_len`);
  BeamTracking the exact form (`path_excess`). They differ by
  `~Ls²/(80ρ²)` relative. 6. Kick coefficient (`csr_kick_coef`):
  Bmad's carries an extra `1/rel_mass` (`rel_mass = m/m_e`) and omits
  the `1/β²` of `Δpz = ΔE/(β²E)` (docs, "Physics decisions",
  V2). 7. Kick point in a bend (`s_ref_to_s_chord`, set by the
  geometry's `bmad_compat`): Bmad's formula places it upstream by `≈
  7L³/(24ρ²)` at the exit of an on-axis bend; BeamTracking takes the
  crossing of the centroid spline with the reference normal plane
  (V3). 8. Retardation condition (`ddz_calc_csr`): Bmad's source in
  the kick element uses the secant slope of the spline as the angle of
  the source–kick line and `2Δs_chord` for sources ahead, and
  `L/(2γ²)` for `L(1 - β)`. These make `ddz` jump at the kick
  element's ends and the lattice ends, giving two roots or none for
  some lags (the source then depends on where the search starts).
  BeamTracking uses the angle, `2 L_plane` and `L/(γ²(1 + β))`: `ddz` is
  continuous and each lag has one source (docs, "Physics decisions",
  seam). 9. First-bin closed form over the kick element: Bmad's
  `log(2γ² z/Ls)` vanishes on a straight line only with its
  `L/(2γ²)` retardation; BeamTracking uses `log(γ²(1 + β) z/Ls)` to
  match item 8 (docs, "Physics decisions", D42).
- `on`: `ele -> Bool`, further restricts the kicked elements.
- `centroid_start`: initial centroid (6 coordinates), or `nothing`
  for the charge-weighted mean of the live particles.
- `diagnostics`: `nothing` or a function
  `(ix, k, s0, result) -> Any` called after each kick with the
  element index, the slice number, the slice entrance [m] from the
  element entrance and the named tuple of `csr_step_result`.
- `record`: `nothing` or a `Vector` that receives every kick, as a
  named tuple `(; ix, k, n_slices, bins, kick)` per kick in tracking
  order: element index, slice number, number of slices of the
  element, the bunch's `CSRBins` and its Δpz per bin. Emptied at the
  start of each `track!(bunch, bl; csr)` call and by
  `prepare(bunch, bl; csr)`; each `track!(bunch, chains)` call of
  the prepared chains appends its kicks.
- `replay`: `nothing` or a `Vector` filled as `record` by an earlier
  tracking call through the same `Beamline`. The recorded kicks (the
  first one of each slice) are then applied instead of computed
  (test particles: they get the bunch's kicks without contributing to
  them), each particle at its scalar `z` (as
  `csr_apply_test_kicks!`). Tracking errors if a recorded
  element has another number of slices than when it was recorded, or
  a live particle is outside the bunch's bin range. Cannot be set
  together with `record`.
"""
Base.@kwdef struct CSRSettings{F,C,D,R,P}
  n_bin::Int = 40
  particle_bin_span::Int = 2
  n_shield_images::Int = 0
  beam_chamber_height::Float64 = 0.0
  image_sum_order::Int = 8
  all_bin_quadrature::Bool = true
  bmad_compat::Bool = false
  on::F = ele -> true
  centroid_start::C = nothing
  diagnostics::D = nothing
  record::R = nothing
  replay::P = nothing
  function CSRSettings(n_bin, particle_bin_span, n_shield_images,
                       beam_chamber_height, image_sum_order,
                       all_bin_quadrature, bmad_compat, on,
                       centroid_start, diagnostics, record, replay)
    n_bin_eff = n_bin - 2 - (particle_bin_span + 1)
    n_bin_eff >= 1 || error("CSRSettings: n_bin (= $n_bin) must be greater than 3 + particle_bin_span (= $particle_bin_span)")
    particle_bin_span >= 1 ||
        error("CSRSettings: particle_bin_span must be at least 1")
    n_shield_images >= 0 ||
        error("CSRSettings: n_shield_images must be non-negative")
    n_shield_images == 0 || beam_chamber_height > 0 ||
      error("CSRSettings: beam_chamber_height must be positive when n_shield_images > 0")
    0 <= image_sum_order <= 60 ||
        error("CSRSettings: image_sum_order must be in 0:60")
    isnothing(centroid_start) || length(centroid_start) == 6 ||
      error("CSRSettings: centroid_start must have length 6 (got $(length(centroid_start)))")
    isnothing(record) || isnothing(replay) ||
      error("CSRSettings: record and replay cannot both be set")
    return new{typeof(on),typeof(centroid_start),typeof(diagnostics),
               typeof(record),typeof(replay)}(n_bin, particle_bin_span,
      n_shield_images, beam_chamber_height, image_sum_order,
      all_bin_quadrature, bmad_compat, on, centroid_start, diagnostics,
      record, replay)
  end
end
