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
  L::T
  g::T
  ref_floor0::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  ref_floor1::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  floor0::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  floor1::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  theta_chord::T
  L_chord::T
  spline::SVector{4,T}
  dL_s::T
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
    CSRSegments{S}

Sums for the path-length excess of runs of whole elements between a
source and a kick point (`middle_excess`). The elements are grouped
into segments of consecutive elements whose chord angles stay within
`CSR_SEGMENT_PHI` of the segment's reference angle (the chord angle of
its first element); elements with a zero-length chord contribute
nothing and do not start a segment. Per element, with `φ` its chord
angle from the reference, `C = 1 - cos φ` and `Δx` the spline offset
between its ends, the cumulative sums within its segment of `(dL,
L, L C, L sin φ, Δx cos φ, Δx sin φ)` (`dL` the slope integral of
`path_excess`, `L` the chord length). Built by `csr_segments`.

# Fields
- `seg`: segment of each element.
- `start`: first element of each segment.
- `theta_ref`: reference angle [rad] of each segment.
- `phi_max`: largest `|φ|` [rad] in each segment.
- `sums`: the cumulative sums above, per element.
- `n_back`: number of elements with a negative chord (a backstep of
  the centroid) before each element (`n_back[i]`, `i = 1:n+1`).
"""
struct CSRSegments{S<:Number}
  seg::Vector{Int}
  start::Vector{Int}
  theta_ref::Vector{S}
  phi_max::Vector{S}
  sums::Vector{NTuple{6,S}}
  n_back::Vector{Int}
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
  `CSRSettings` `bmad_compat` in `csr_binned_kick`.
- `seg`: `CSRSegments{S}` of `ele` (`S` is `T` promoted with
  `Float64`), from `csr_segments`.
"""
struct CSRGeometry{T<:Number,S<:Number}
  start::NamedTuple{(:r, :theta, :s),Tuple{SVector{3,T},T,T}}
  ele::Vector{CSRElementInfo{T}}
  bmad_compat::Bool
  seg::CSRSegments{S}
end

"""
    CSRBins

Longitudinal bins. Bin `i` spans `[z0_edge[i], z0_edge[i] + dz)`.
`edge_dcharge_density_dz[i]` is the charge density gradient at the
left edge of bin `i`: `(charge[i] - charge[i-1]) / dz²` (zero for `i
= 1`). Arrays live on the backend of the particle coordinates.
Produced by `csr_bin_particles`.

# Fields
- `dz`: bin width [m].
- `z0_edge`: left edge [m] of each bin (the centers:
  `bin_centers` in the Beamlines extension).
- `charge`: charge [C] deposited in each bin.
- `n_particle`: particle weight in each bin (sum of the triangle
  overlaps).
- `edge_dcharge_density_dz`: charge density gradient [C/m²] at the
  left edge of each bin.
"""
struct CSRBins{T,V<:AbstractVector,W<:AbstractVector}
  dz::T
  z0_edge::V
  charge::W
  n_particle::V
  edge_dcharge_density_dz::W
end

"""
    CSRSettings(; n_bin = 40, particle_bin_span = 2,
                n_shield_images = 0, beam_chamber_height = 0.0,
                image_sum_order = 8, all_bin_quadrature = true,
                bmad_compat = false, on = ele -> true,
                centroid_start = nothing, diagnostics = nothing,
                record = nothing, replay = nothing)

One-dimensional coherent synchrotron radiation (CSR) kicks during
tracking, ported from Bmad's `csr_method = one_dim`, optionally shielded
by parallel plates: `track!(bunch, bl; csr = CSRSettings(...))`, or
`chains = prepare(bunch, bl; csr)` and `track!(bunch, chains)`
(`prepare` is in the extension: `Base.get_extension(BeamTracking,
:BeamTrackingBeamlinesExt).prepare`).

One kick at the entrance of each slice (`n_slices`), covering the
slice, with γ from `bunch.p_over_q_ref` there (also under a ramp):
slice bends (the field builds up from the entrance). Kicked: bends
(`g_ref ≠ 0`) and every element after the first bend, except
zero-length elements, `SaganCavity` and where `on(ele)` is false.

The centroid path of each element is one cubic spline about its
chord, so a bend element should turn by at most about 0.1 rad.
Compared with analytic results (Saldin et al. 1997) the spline adds
no measurable error up to 0.1 rad per element, ~0.5% at 0.2 rad and
up to 88% near the entrance of a 0.67 rad bend. Split larger bends
into several elements (`n_slices` does not split the spline). Hence a sliced
element is not equal to its pieces (with `bmad_compat` this does not
converge).

Each call computes a centroid orbit and geometry; `prepare` does this
once (with `centroid_start = nothing`, from the bunch at `prepare`),
or at each call if the reference energy or an element parameter
depends on time. The charges (weights and species) are taken from the
bunch at each call. Not in `track!(bunch, ele)`. Errors at a kick
with fewer than `n_bin` live particles or zero bunch length, for
bends out of the horizontal plane and for patches rotating out of it
(`dx_rot`, `dz_rot`). `Dual`/TPS coordinates: kicked at their scalar
values, no derivatives through the kick.

GPU bunches: binning and kicks on the device; the kick tables (cost
independent of the number of particles, threaded) on the CPU. The CPU
results do not depend on the number of threads; on GPUs the bin
charges' last bits vary (atomic adds).

# Fields
- `n_bin`: number of bins; `n_bin ≥ 4 + particle_bin_span`.
- `particle_bin_span`: width [bins] of each particle's triangular
  charge, ≥ 1.
- `n_shield_images`: image layers (0: free space). Layer `n`: images
  at `±n * beam_chamber_height`, sign `(-1)^n`, as Bmad.
- `beam_chamber_height`: plate distance [m], > 0 with images.
- `image_sum_order`: order `k ∈ 0:60` of the binomial average of the
  last `k + 1` partial layer sums (0: plain sum, which converges as
  1/n): an estimate of the sum over infinitely many layers. With
  `n_shield_images ≤ k` the free-space sum (no layer) enters the
  average, so e.g. a single layer counts half; use
  `image_sum_order = 0` for the plain sum of the given layers. Use
  32-64 layers when the chamber height is comparable to or smaller
  than the bunch length.
- `all_bin_quadrature`: every bin's integral by quadrature (default);
  `false`: trapezoid for bins ≥ 2.
- `bmad_compat`: reproduce Bmad where BeamTracking corrects it (Bmad's
  approximations of the path excess, kick coefficient, kick point in
  a bend, retardation and first-bin integral; point-sampled image
  kernel, plain layer sum, no sources ahead of the kick element),
  for comparisons with Bmad. Overrides `image_sum_order` and
  `all_bin_quadrature`.
- `on`: `ele -> Bool`, restricts the kicked elements.
- `centroid_start`: initial centroid (6 coordinates); `nothing`: the
  weighted mean of the live particles.
- `diagnostics`: `(ix, k, s0, r) -> Any`, called after each computed
  kick with the element index, slice, slice entrance [m] and the per-bin
  results `r` (`z_center`, `charge_per_meter`, `kick_per_meter`,
  `I_csr_per_meter`, `s_source`).
- `record`: a `Vector` receiving `(; ix, k, n_slices, bins, kick)` per
  kick; emptied by `track!(bunch, bl)` and `prepare`, appended to by
  each prepared call.
- `replay`: a `record` of the same `Beamline`, whose kicks (the first
  of each slice) are applied instead of computed, e.g. to test
  particles (any weights and number), on the same device; no centroid
  orbit or geometry is computed. Errors for other slicing or a live
  particle outside the recorded bins. Not with `record`;
  `diagnostics` is not called.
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
