const XI  = 1
const PXI = 2
const YI  = 3
const PYI = 4
const ZI  = 5
const PZI = 6
const Q0  = 1
const QX  = 2
const QY  = 3
const QZ  = 4

const STATE_PREBORN                 = UInt8(0)
const STATE_ALIVE                   = UInt8(1)
const STATE_LOST                    = UInt8(2)
const STATE_LOST_NEG_X              = UInt8(3)
const STATE_LOST_POS_X              = UInt8(4)
const STATE_LOST_NEG_Y              = UInt8(5)
const STATE_LOST_POS_Y              = UInt8(6)
const STATE_LOST_PZ                 = UInt8(7)
const STATE_LOST_Z                  = UInt8(8)
const STATE_IMPLICIT_NONCONVERGENCE = UInt8(9)

# Always SOA
struct Coords{S,V,Q,W,T}
  state::S # Array of particle states
  v::V     # Matrix of particle coordinates
  q::Q     # Matrix of particle quaternions if spin else nothing 
  weight::W     # Array of particle weights if weighted else nothing
  callbacks::T  # Tuple of functions to evaluate inside kernels
  function Coords(state, v, q, weight, callbacks)
    if !isnothing(q) && eltype(v) != eltype(q)
      error(lazy"Cannot initialize Coords with orbital coordinates of type $(eltype(v))
             and quaternion coordinates of type $(typeof(q)).")
    end
    return new{typeof(state),typeof(v),typeof(q),typeof(weight),typeof(callbacks)}(state, v, q, weight, callbacks)
  end
end

# The coordinate arrays as the kernels see them in the explicit SIMD loops of `launch!`. SIMD.jl
# indexes with a `VecRange` through `checkbounds` (before 3.9.0 also `LinearIndices`), whose code
# stays in the inferred code of every kernel also under `@inbounds` (only code generation removes
# it), and the package image stores the inferred code: ~54 statements per access (~100 before
# 3.9.0). Here a lane of particles is one load or store at the address of its first particle, and
# the bounds check is a call (_check_lane). SciBmad image with SIMD 3.9.0: 478 MB, 518 without
struct _LaneArray{T,N,A<:AbstractArray{T,N}} <: DenseArray{T,N}
  data::A
end

_lane_array(a::SIMD.FastContiguousArray) = _LaneArray(a)
_lane_array(a) = a
# (built in the kernel, not passed to it: a new Coords passed to each call is written to the stack,
# ~5 ns per element for a native-width lane of Float64)
_lane_coords(i, c::Coords) = c
_lane_coords(::SIMD.VecRange, c::Coords) = Coords(_lane_array(c.state), _lane_array(c.v),
                                                  _lane_array(c.q), c.weight, c.callbacks)

Base.size(a::_LaneArray) = size(a.data)
Base.IndexStyle(::Type{<:_LaneArray}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(a::_LaneArray, i::Int) = a.data[i]
Base.@propagate_inbounds Base.setindex!(a::_LaneArray, x, i::Int) = (a.data[i] = x; a)
Base.unsafe_convert(::Type{Ptr{T}}, a::_LaneArray{T}) where {T} =
  Base.unsafe_convert(Ptr{T}, a.data)
Base.elsize(::Type{<:_LaneArray{T}}) where {T} = sizeof(T)

# first(i) <= n - (N - 1) and not last(i) <= n, which overflows for the largest Int
@inline _in_lane(a, i, ::Tuple{}) = (1 <= first(i)) & (first(i) <= length(a) - (length(i) - 1))
@inline _in_lane(a, i, (c,)::Tuple{Int}) =
  (1 <= first(i)) & (first(i) <= size(a, 1) - (length(i) - 1)) & (1 <= c) & (c <= size(a, 2))
# Not inlined: its code would stay in the inferred code of every kernel. A call per access where
# the bounds are checked, so every kernel and callback that runs in the SIMD loops uses @inbounds
@noinline function _check_lane(a, i, I)
  _in_lane(a, i, I) || throw(BoundsError(a.data, (first(i):last(i), I...)))
  return nothing
end
# No GC.@preserve (as SIMD.jl's indexing): the Coords given to launch! keep the arrays alive, and
# preserving them made the kernels keep GC roots across their calls (+4% instructions in
# integrate_steps!, one more call and ~460 loads and stores)
@inline _lane_pointer(a, i, I) = pointer(a.data, Base._sub2ind(size(a), first(i), I...))

Base.@propagate_inbounds function Base.getindex(a::_LaneArray{T}, i::SIMD.VecRange{N},
                                                I::Vararg{Int,M}) where {T,N,M}
  @boundscheck _check_lane(a, i, I)
  return SIMD.vload(SIMD.Vec{N,T}, _lane_pointer(a, i, I))
end

Base.@propagate_inbounds function Base.setindex!(a::_LaneArray{T}, x::SIMD.Vec{N,T},
                                                 i::SIMD.VecRange{N},
                                                 I::Vararg{Int,M}) where {T,N,M}
  @boundscheck _check_lane(a, i, I)
  SIMD.vstore(x, _lane_pointer(a, i, I))
  return a
end

Base.@propagate_inbounds Base.setindex!(a::_LaneArray{T}, x::Number, i::SIMD.VecRange{N},
                                        I::Vararg{Int,M}) where {T,N,M} =
  setindex!(a, SIMD.Vec{N,T}(x), i, I...)

mutable struct Bunch{B,T,C<:Coords}
  species::Species # Species
  p_over_q_ref::B         # Defines normalization of phase space coordinates
  t_ref::T         # Reference time
  s::T             # s from the beginning of the Beamline (0 at the start of each track! of a Beamline)
  step::Int        # Integration steps from the beginning of the Beamline (as s)
  const coords::C  # GPU compatible structure of particles
end

# At the beginning of a Beamline
Bunch(species, p_over_q_ref, t_ref, coords) = Bunch(species, p_over_q_ref, t_ref, zero(t_ref), 0, coords)

function Base.getproperty(b0::Bunch, key::Symbol)
  if key in (:state, :v, :q, :weight, :callbacks)
    return getproperty(b0.coords, key)
  else
    return getfield(b0, key)
  end
end

Base.propertynames(b0::Bunch) = (:state, :v, :q, :weight, :callbacks, :species, :p_over_q_ref, :t_ref, :s, :step, :coords)

# Necessary for GPU compatibility:
Adapt.@adapt_structure Coords

get_N_particle(bunch::Bunch) = size(bunch.coords.v, 1)

"""
    Bunch(; v, state, spin, q, weight, callbacks, p_over_q_ref, t_ref, species)

Construct a `Bunch` of particles for tracking.

# Required Keyword Arguments
- `v::AbstractMatrix`: Matrix of particle phase space coordinates with shape 
  `(N, 6)`, where `N` is the number of particles and the 6 columns are the 
  canonical coordinates `[x px y py z pz]`.

# Optional Keyword Arguments
- `state`: Array of particle states with length `N`. Each element is a `UInt8` 
  flag indicating the particle status (e.g. `0x1 == STATE_ALIVE`). Defaults to all 
  particles alive.
- `spin::Bool=false`: If `true`, allocate identity quaternions for spin tracking.
- `q`: Matrix of spin quaternions with shape `(N, 4)`, where each row is a 
  unit quaternion `[q0 q1 q2 q3]` (in Float32 and Float16, also in Duals of them, each rotation
  renormalizes it to 1).
  Element type must match that of `v`.
- `weight`: Array of particle weights with length `N`, or `nothing` if 
   even weights for all particles. Defaults to `nothing`.
- `callbacks`: Tuple of functions to evaluate inside tracking kernels at each integration
  step (defaults to `()`), where each callback should be of the form 

```julia
callback(i, coords, p::TrackPoint)
``` 
  where `i` is the particle index, `coords` the `Coords` and `p` the point of the tracking (its s,
  reference time, step, ...; see `TrackPoint`).

- `p_over_q_ref`: Reference momentum-over-charge defining the normalization 
  of the phase space coordinates.
- `t_ref=0.0`: Reference time, a `Float64` also for `Float32`/`Float16` coordinates: it is summed
  over every element and turn, and the kernels get it rounded to the coordinates' type (`s` has
  its type; a `Float32` `t_ref` is summed in `Float32`).
- `species=Species()`: Particle species.

The `Bunch` also holds the position of its reference particle in the `Beamline`, `s` and `step` 
(as the callbacks get them). Tracking a `Beamline` starts them at 0, tracking a single element 
continues from them.

# Example
```julia
N = 1000
v = zeros(N, 6)
bunch = Bunch(v=v, species=Species("electron"), p_over_q_ref=-60.0)

# With spin tracking:
bunch = Bunch(v=v, spin=true, species=Species("electron"), p_over_q_ref=-60.0)
```
"""
function Bunch(;
  v::AbstractMatrix,
  state=(s = similar(v, UInt8, size(v, 1)); s .= STATE_ALIVE; s),
  spin::Bool=false,
  q= spin ? (qs = similar(v, (size(v, 1), 4)); qs .= 0; qs[:,1] .= 1; qs) : nothing,
  weight=nothing,
  callbacks=(),
  p_over_q_ref=(float_type(eltype(v)))(NaN), 
  t_ref=0.0, 
  species=Species(),
)
  size(v, 2) == 6 || error("The number of columns of the particle coordinates vector `v` must be equal to 6")
  return Bunch(species, p_over_q_ref, t_ref, Coords(state, v, q, weight, callbacks))
end

function Bunch(v::AbstractMatrix, q=nothing, weight=nothing;
               p_over_q_ref=(float_type(eltype(v)))(NaN), t_ref=0.0, species=Species(),
               callbacks=())
  size(v, 2) == 6 || error("The number of columns must be equal to 6")
  N_particle = size(v, 1)
  state = similar(v, UInt8, N_particle)
  state .= STATE_ALIVE
  return Bunch(species, p_over_q_ref, t_ref, Coords(state, v, q, weight, callbacks))
end

function Bunch(v::AbstractVector, q=nothing, weight=nothing;
               p_over_q_ref=(float_type(eltype(v)))(NaN), t_ref=0.0, species=Species(),
               callbacks=())
  length(v) == 6 || error(lazy"Bunch accepts a N x 6 matrix of N particle coordinates,
                            or alternatively a single particle as a vector. Received 
                            a vector of length $(length(v))")
  return Bunch(reshape(v, (1,6)), q, weight; p_over_q_ref=p_over_q_ref, t_ref=t_ref, species=species, callbacks=callbacks)
end

struct ParticleView{B,T,S,V,Q,W}
  index::Int
  species::Species
  p_over_q_ref::B  
  t_ref::T   
  state::S
  v::V
  q::Q
  weight::W
  ParticleView(args...) = new{typeof.(args)...}(args...)
end

function ParticleView(bunch::Bunch, i=1)
  v = bunch.coords.v
  q = bunch.coords.q
  weight = bunch.coords.weight
  return ParticleView(i, bunch.species, bunch.p_over_q_ref, bunch.t_ref, bunch.coords.state[i], view(v, :, i), isnothing(q) ? q : view(q, :, i), isnothing(weight) ? weight : weight[i])
end