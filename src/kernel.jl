
const REGISTER_SIZE = register_size()

# This is here in case kernel chain needs to be run 
# but is not fully filled. It does nothing
blank_kernel!(args...) = nothing

@kwdef struct KernelCall{K,A}
  kernel::K = blank_kernel!
  args::A   = ()
end

function make_kernel_call(kernel=blank_kernel!, args=())
  _args = map(t->time_lower(batch_lower(t)), args)
  return KernelCall(kernel, _args)
end

num_lower(::Type, t) = t #(@show typeof(t); @show t; t)
num_lower(::Type{T}, t::Float64) where {T<:Union{Float32,Float16}} = T(t)
num_lower(::Type{T}, t::SArray{S,Float64}) where {T<:Union{Float32,Float16},S} = T.(t)
# Index each tuple member directly so nested field parameters remain inferable
# on Julia 1.10, where recursive map calls can widen the conversion type.
@generated function num_lower(::Type{T}, t::S) where {T<:Union{Float32,Float16},S<:Tuple}
  return Expr(:tuple, [:(num_lower(T, getfield(t, $i))) for i in 1:fieldcount(S)]...)
end
@inline num_lower(::Type{T}, nt::NamedTuple{names}) where {T<:Union{Float32,Float16},names} =
  NamedTuple{names}(num_lower(T, Tuple(nt)))
function num_lower(::Type{T}, tf::TimeFunction) where {T<:Union{Float32,Float16}}
  if captures_lowered_batch(tf) # (batch.jl)
    tf = map_batches(b -> num_lower(T, b), tf)
  end
  tf = lower_captured(T, tf)
  # the kernels evaluate it at times of type T (with a particle's values of captured batches)
  S = typeof(map_batches(b -> zero(eltype(b.batch)), tf)(zero(T)))
  if S != T
    error("
      Failure to lower TimeFunction with output type $S to $T: only the Float64 numbers it
      captures are converted to $T (e.g. not a Float64 literal in a function of t).
    ")
  end
  return tf
end

# Times in seconds are not representable in Float16 (the speed of light is above its floatmax,
# the time of flight through 1 m below its smallest subnormal): the parameters would be evaluated
# at wrong times
num_lower(::Type{Float16}, ::TimeFunction) = error("
  Time dependent parameters cannot be tracked in Float16: times in seconds are not representable
  in it (the speed of light is above floatmax(Float16) = 65504, 1 m of flight below its smallest
  subnormal 6e-8 s). Track in Float32 or Float64.
")

# Operations on TimeDependentParams capture their numbers (e.g. Float64 lattice parameters and 
# species constants) in closures. Rebuild the closures of a TimeFunction with the captured Float64 
# numbers lowered to T once here, so that it is evaluated in T (e.g. Metal has no Float64). A
# closure's type parameters are the types of its captured values (and static parameters, e.g. N 
# of literal_pow); a function that is not such a closure is kept
lowered_type(::Type{T}, ::Type{Float64}) where {T} = T
lowered_type(::Type{T}, ::Type{TimeFunction{F}}) where {T,F} = TimeFunction{lowered_type(T, F)}
function lowered_type(::Type{T}, ::Type{F}) where {T,F}
  F <: Function && isconcretetype(F) && fieldcount(F) > 0 || return F
  G = F.name.wrapper{map(p -> p isa Type ? lowered_type(T, p) : p, F.parameters)...}
  return fieldtypes(G) == map(FT -> lowered_type(T, FT), fieldtypes(F)) ? G : F
end
@generated function lower_captured(::Type{T}, f::F) where {T,F}
  F === Float64 && return :(T(f))
  G = lowered_type(T, F)
  G === F && return :f
  return Expr(:new, G, [:(lower_captured(T, getfield(f, $i))) for i in 1:fieldcount(F)]...)
end

function num_lower(::Type{T}, b::BatchParam) where {T<:Union{Float32,Float16}}
  S = eltype(b)
  if S != T
    return BatchParam(T.(b.batch))
  else
    return b
  end
end

# Kernel calls lower batch wrappers before numeric conversion in _push.
@inline function num_lower(::Type{T}, b::_LoweredBatchParam{N}) where {T<:Union{Float32,Float16},N}
  return eltype(b.batch) == T ? b : _LoweredBatchParam{N}(T.(b.batch))
end

# For ForwardDiff specifically
num_lower(::Type{T}, t::Float64) where {S<:Union{Float32,Float16},T<:ForwardDiff.Dual{<:Any,S}} = S(t)
num_lower(::Type{T}, t::ForwardDiff.Dual{<:Any,Float64}) where {T<:ForwardDiff.Dual{<:Any,<:Union{Float32,Float16}}} = T(t)
num_lower(::Type{T}, t::SArray{SI,Float64}) where {SI,S<:Union{Float32,Float16},T<:ForwardDiff.Dual{<:Any,S}} = S.(t)
num_lower(::Type{T}, t::SArray{SI,ForwardDiff.Dual{TAG,Float64,N}}) where {SI,TAG,N,S<:Union{Float32,Float16},T<:ForwardDiff.Dual{<:Any,S}} = T.(t)
num_lower(::Type{T}, t::S) where {T<:ForwardDiff.Dual{<:Any,<:Union{Float16,Float32}},S<:Tuple} = map(ti->num_lower(T, ti), t)
# Lowered like the value type: evaluated at a Dual time, it returns a Dual of that type
num_lower(::Type{T}, tf::TimeFunction) where {
  S<:Union{Float32,Float16},T<:ForwardDiff.Dual{<:Any,S}} = num_lower(S, tf)

function num_lower(::Type{T}, b::BatchParam) where {S<:Union{Float32,Float16},T<:ForwardDiff.Dual{<:Any,S}}
  B = eltype(b)
  if B == Float64
    return BatchParam(S.(b.batch))
  elseif B <: ForwardDiff.Dual{<:Any,Float64}
    return BatchParam(T.(b.batch))
  else
    return b
  end
end
# Nested Duals (e.g. second derivatives) of Float32/Float16: numbers as for the Dual they contain
# (to Float32/Float16), Dual parameters converted to the nested type. Of Float64: unchanged
const _NestedDual = ForwardDiff.Dual{<:Any,<:ForwardDiff.Dual}
_single(::Type{T}) where {T} = base_type(T) <: Union{Float32,Float16}
num_lower(::Type{T}, t) where {T<:_NestedDual} =
  _single(T) ? num_lower(ForwardDiff.valtype(T), t) : t
num_lower(::Type{T}, t::ForwardDiff.Dual{<:Any,Float64}) where {T<:_NestedDual} =
  _single(T) ? T(t) : t
num_lower(::Type{T}, t::SArray{SI,<:ForwardDiff.Dual{<:Any,Float64}}) where {SI,T<:_NestedDual} =
  _single(T) ? T.(t) : t
num_lower(::Type{T}, t::Tuple) where {T<:_NestedDual} =
  _single(T) ? map(ti -> num_lower(T, ti), t) : t
num_lower(::Type{T}, b::BatchParam) where {T<:_NestedDual} =
  _single(T) && eltype(b) <: ForwardDiff.Dual{<:Any,Float64} ? BatchParam(T.(b.batch)) :
  _single(T) ? num_lower(ForwardDiff.valtype(T), b) : b

# In case KernelCall contains batch GPU array
Adapt.@adapt_structure KernelCall

# Store the state of the reference coordinate system
struct RefState{R,S,T,U,V,W,X,Y,Z,A}
  t_enter::S          # Reference time at entrance
  beta_gamma_enter::T # Reference energy at entrance
  t_exit::U           # Reference time at exit
  beta_gamma_exit::V  # Reference energy at exit
  L::W                
  g::X                
  ds_step::Y    
  s0::Z               # s of the entrance within the element (nonzero for a slice of an element), added to the transforms' s
  s_enter::A          # s of the entrance in the Beamline, added to the callbacks' s
  step0::Int          # Steps before the entrance in the Beamline, added to the callbacks' step
  n_steps::Int        # Steps of the chain (the step of the exit callback)
  function RefState{R}(t_enter::S, beta_gamma_enter::T, t_exit::U, beta_gamma_exit::V, L::W, g::X, ds_step::Y, s0::Z, s_enter::A, step0, n_steps) where {R,S,T,U,V,W,X,Y,Z,A}
    return new{R,S,T,U,V,W,X,Y,Z,A}(t_enter, beta_gamma_enter, t_exit, beta_gamma_exit, L, g, ds_step, s0, s_enter, step0, n_steps)
  end
end

function RefState{T}(; t_enter, beta_gamma_enter, t_exit=t_enter, beta_gamma_exit=beta_gamma_enter, L=0, g=(0,0), ds_step=0, s0=0, s_enter=s0, step0=0, n_steps=1) where {T}
  return RefState{T}(batch_lower(t_enter), batch_lower(beta_gamma_enter), batch_lower(t_exit), batch_lower(beta_gamma_exit), batch_lower(L), batch_lower(g), batch_lower(ds_step), batch_lower(s0), batch_lower(s_enter), step0, n_steps)
end

coordstype(::RefState{T}) where {T} = T

# In case RefState contains batch GPU arrays (batched lengths or reference energies)
Adapt.adapt_structure(to, ref::RefState{T}) where {T} = RefState{T}(
  Adapt.adapt(to, ref.t_enter), Adapt.adapt(to, ref.beta_gamma_enter), Adapt.adapt(to, ref.t_exit),
  Adapt.adapt(to, ref.beta_gamma_exit), Adapt.adapt(to, ref.L), Adapt.adapt(to, ref.g),
  Adapt.adapt(to, ref.ds_step), Adapt.adapt(to, ref.s0), Adapt.adapt(to, ref.s_enter), ref.step0,
  ref.n_steps)

@inline function beval(ref::RefState{T}, i, batch_start) where {T}
  return RefState{T}(
    beval(ref.t_enter, i, batch_start), 
    beval(ref.beta_gamma_enter, i, batch_start), 
    beval(ref.t_exit, i, batch_start), 
    beval(ref.beta_gamma_exit, i, batch_start), 
    beval(ref.L, i, batch_start), 
    beval(ref.g, i, batch_start), 
    beval(ref.ds_step, i, batch_start),
    beval(ref.s0, i, batch_start),
    beval(ref.s_enter, i, batch_start),
    _reg(ref.step0), # not copied from memory next to Vecs: see `_reg` in time.jl
    _reg(ref.n_steps)
  )
end

# Alias
struct KernelChain{C<:Tuple{Vararg{<:KernelCall}}, S<:RefState, TOUT<:Tuple{Vararg{<:KernelCall}}, TIN<:Tuple{Vararg{<:KernelCall}}}
  chain::C  # The tuple of KernelCalls
  ref::S    # A RefState
  batch_start::Int
  transforms_out::TOUT
  transforms_in::TIN
  function KernelChain(chain, ref, batch_start=1, transforms_out=ntuple(t->KernelCall(), Val{3}()), transforms_in=ntuple(t->KernelCall(), Val{3}()))
    new{typeof(chain), typeof(ref), typeof(transforms_out), typeof(transforms_in)}(chain, ref, batch_start, transforms_out, transforms_in)
  end
end

# In case KernelChain contains batch GPU array
Adapt.@adapt_structure KernelChain

KernelChain(
  ::Val{N}, 
  ref, 
  batch_start=1,
  transforms_out=ntuple(t->KernelCall(), Val{3}()), 
  transforms_in=ntuple(t->KernelCall(), Val{3}()), 
) where {N} = KernelChain(ntuple(t->KernelCall(), Val{N}()), ref, batch_start, transforms_out, transforms_in)

push(kc::KernelChain, kcall::Nothing) = kc
push_transforms_out(kc::KernelChain, tout::Nothing) = kc
push_transforms_in(kc::KernelChain, tin::Nothing) = kc

# Not inlined: it runs once per kernel when a chain is built, and inlined, its code was stored again
# in universal! (and body, edge) of every element shape
@noinline push(kc::KernelChain, kcall) =
  @reset kc.chain = _push(kc.chain, kcall, coordstype(kc.ref))
push_transforms_out(kc::KernelChain, tout) = @reset kc.transforms_out = _push(kc.transforms_out, tout, coordstype(kc.ref))
push_transforms_in(kc::KernelChain, tin) = @reset kc.transforms_in = _push(kc.transforms_in, tin, coordstype(kc.ref))

function _push(chain, kcall, T)
  return __push(chain, KernelCall(kcall.kernel, num_lower(T, kcall.args)))
end

@unroll function __push(chain, kcall)
  i = 0
  @unroll for kcalli in chain
    i += 1
    if kcalli.kernel == blank_kernel!
      return @reset chain[i] = kcall
    end
  end
  error("Unable to push KernelCall to kernel chain: kernel chain is full")
end

# KA does not like Vararg
@kernel function generic_kernel!(coords::Coords, @Const(kc::KernelChain))
  i = @index(Global, Linear)
  @inline _generic_kernel!(i, coords, kc)
end

_generic_kernel!(i, coords, kc) = __generic_kernel!(i, _lane_coords(i, coords), kc.chain, beval(kc.ref, i, kc.batch_start), kc.batch_start, kc.transforms_out, kc.transforms_in)

@generated function __generic_kernel!(i, coords, chain::T, ref, batch_start, transforms_out, transforms_in) where {T}
  N = length(T.parameters)
  if N > 0 && first(T.parameters) <: KernelCall{typeof(reference_momentum_shift!),Tuple{<:Any,TimeFunction}}
    # Static check that everything is ok
    if last(T.parameters) <: KernelCall{typeof(reference_momentum_shift!),Tuple{TimeFunction,TimeFunction}}
      return :(__generic_kernel_ramp!(i, coords, chain, ref, batch_start, transforms_out, transforms_in))
    else
      error("
        Kernels with time-dependent reference energies must start and end with `reference_momentum_shift!`,
        where the entering one transforms all particles to have individual reference momenta, and the exiting 
        transforms all particles to a uniform reference momentum at the end of the element equal to 
        p_over_q_ref(bunch.t_ref at end).
      ")
    end
  else
    return :(__generic_kernel_noramp!(i, coords, chain, ref, batch_start, transforms_out, transforms_in))
  end
end

# t: the particle's time at the entrance (see entrance_time), at which every time dependent
# parameter of the chain and of its transforms is evaluated
function __generic_kernel_noramp!(i, coords::Coords, chain, ref, batch_start, transforms_out, transforms_in,
                                  t=entrance_time(i, coords, chain, ref, batch_start, transforms_out, transforms_in))
  body_callback = construct_main_callback(coords, batch_start, transforms_out, transforms_in, ref.t_enter, ref.beta_gamma_enter, ref.ds_step, ref.g, ref.s0, ref.s_enter, ref.step0, t)
  body_coords = Coords(coords.state, coords.v, coords.q, coords.weight, body_callback)
  __generic_kernel_noramp_body!(i, body_coords, _without_callbacks(coords), chain, batch_start, t)
  # note: t_ref only used by transforms, can pass 0 for t_ref_transform 
  # beta_gamma is like ds_step and g, passed to callback, so that can't be 0
  exit_callback = construct_main_callback(coords, batch_start, (), (), 0, ref.beta_gamma_exit, ref.ds_step, ref.g, ref.s0, ref.s_enter, ref.step0)
  _execute_callbacks(i, coords, exit_callback, ref.L, ref.t_exit, ref.n_steps)
  return nothing
end


@unroll function __generic_kernel_noramp_body!(i, body_coords, kcoords, chain, batch_start, t)
  @unroll for kcall in chain
    bargs = process_batch_args(i, kcall.args, batch_start)
    args = process_time_args(bargs, t)
    kcall.kernel(i, _kernel_coords(kcall.kernel, body_coords, kcoords), args...,
                 _kernel_tail(kcall.kernel, kcoords)...) # (see _without_callbacks)
  end
end

# For ramping we need to do something special:
function __generic_kernel_ramp!(i, coords::Coords, chain, ref, batch_start, transforms_out, transforms_in)
  @assert last(chain).kernel == reference_momentum_shift! 
  @assert last(chain).args[1] isa TimeFunction
  @assert last(chain).args[2] isa TimeFunction
  # Have to store each particles initial time:
  t_initial = @inbounds compute_time(coords.v[i,ZI], coords.v[i,PZI], ref.t_enter,
                                     ref.beta_gamma_enter)
  @inline __generic_kernel_noramp!(i, coords, Base.front(chain), ref, batch_start, transforms_out, transforms_in, t_initial)
  # With initial particle's time we now know the dbeta_gamma to evaluate for the last function
  beta_gamma_in_ele = teval(last(chain).args[1], t_initial)
  dbeta_gamma_in_ele = teval(last(chain).args[2], t_initial)
  reference_momentum_shift!(i, coords, beta_gamma_in_ele, dbeta_gamma_in_ele, last(chain).args[3])
  # note: can pass 0 for t_ref_transform because that is not used now 
  # since transforms are empty tuples at the end (back in global frame)
  # However we do now give the user access to reference energy
  exit_callback = construct_main_callback(coords, batch_start, (), (), 0, ref.beta_gamma_exit, ref.ds_step, ref.g, ref.s0, ref.s_enter, ref.step0)
  _execute_callbacks(i, coords, exit_callback, ref.L, ref.t_exit, ref.n_steps)
  return nothing
end

function process_batch_args(i, args, batch_start)
  if static_batchcheck(args) 
    return beval(args, i, batch_start)
  else
    return args
  end
end

# Time dependent arguments evaluated at the time t
@inline process_time_args(args, t) = static_timecheck(args) ? teval(args, t) : args

# The particle's time at the entrance of the element (or slice) of the chain, at which every time
# dependent parameter of its kernels and transforms is evaluated (so they all see the same values,
# e.g. the edges the field of the body): from its coordinates before any kernel of the chain, in the
# reference it arrives with (with a change of the reference momentum at the entrance, the old one:
# the shift keeps the particle's momentum, so the time is that in the new reference). nothing if
# nothing is time dependent
@inline function entrance_time(i, coords, chain, ref, batch_start, transforms_out, transforms_in)
  if timecheck_kcalls(chain) || timecheck_kcalls(transforms_out) || timecheck_kcalls(transforms_in)
    beta_gamma = arrival_beta_gamma(i, chain, ref.beta_gamma_enter, batch_start)
    return @inbounds compute_time(coords.v[i,ZI], coords.v[i,PZI], ref.t_enter, beta_gamma)
  else
    return nothing
  end
end

@unroll function timecheck_kcalls(kcalls)
  @unroll for kcall in kcalls
    if static_timecheck(kcall.args)
      return true
    end
  end
  return false
end

# The reference energy the particle arrives with: the old one of a change of the reference momentum
# in the chain, else that of the element
@unroll function arrival_beta_gamma(i, chain, beta_gamma_enter, batch_start)
  @unroll for kcall in chain
    if kcall.kernel === reference_momentum_shift!
      return first(process_batch_args(i, kcall.args, batch_start))
    end
  end
  return beta_gamma_enter
end

# Generic function to launch a kernel on the bunch coordinates matrix
# Matrix v should ALWAYS be in SoA whether for real or as a view via tranpose(v)
# The keyword arguments of launch! as type parameters, so that they are constants in the launches
# (as launch!'s defaults are): built once for many launches, e.g. for the chains of a Beamline. With
# the values passed to each launch, ESR tracking of one particle was 7% slower than with the defaults
struct LaunchOptions{KA,ES,MT,G}
  groupsize::G
end

# With the defaults of launch!
function LaunchOptions(coords::Coords; groupsize::Union{Nothing,Integer}=nothing,
                       use_cpu_multithreading::Bool=false,
                       use_KA::Bool=!(get_backend(coords.v) isa CPU && isnothing(groupsize)),
                       use_explicit_SIMD::Bool=!use_KA)
  return LaunchOptions{use_KA,use_explicit_SIMD,use_cpu_multithreading,typeof(groupsize)}(groupsize)
end

@inline launch!(coords::Coords, kc::KernelChain, o::LaunchOptions{KA,ES,MT}) where {KA,ES,MT} =
  launch!(coords, kc; groupsize=o.groupsize, use_KA=KA, use_explicit_SIMD=ES, use_cpu_multithreading=MT)
# Only the particles in the range (e.g. a chunk of the particles tracked by one thread)
@inline function launch!(coords::Coords, kc::KernelChain, o::LaunchOptions{KA,ES,MT},
                         particles::UnitRange{Int}) where {KA,ES,MT}
  checkbounds(coords.v, particles, :)
  launch!(coords, kc; groupsize=o.groupsize, use_KA=KA, use_explicit_SIMD=ES,
          use_cpu_multithreading=MT, particles)
end

@inline function launch!(
  coords::Coords{<:Any,V},
  kc::KernelChain;
  groupsize::Union{Nothing,Integer}=nothing, #backend isa CPU ? floor(Int,REGISTER_SIZE/sizeof(eltype(v))) : 256 
  use_cpu_multithreading::Bool=false,
  use_KA::Bool=!(get_backend(coords.v) isa CPU && isnothing(groupsize)),
  use_explicit_SIMD::Bool=!use_KA, #&& (@static VERSION < v"1.11" || Sys.ARCH != :aarch64) # Default to use explicit SIMD on CPU, excepts for Macs above LTS bc SIMD.jl bug
  particles::Union{Nothing,UnitRange{Int}}=nothing # (all if nothing)
) where {V}
  v = coords.v
  N_particle = size(v, 1)
  # The particles launched: f:l
  f, l = isnothing(particles) ? (1, N_particle) : (first(particles), last(particles))

  if use_KA && use_explicit_SIMD
    error("Cannot use both KernelAbstractions (KA) and explicit SIMD")
  end
#=  
  if !use_KA && !(get_backend(v) isa CPU)
    error("For GPU parallelized kernel launching, KernelAbstractions (KA) must be used")
  end
=#
  if !use_KA
    # Float16 particles one at a time: SIMDMathFunctions and SIMD.jl have no sinh, atan, sincos,
    # ... for Vecs of Float16
    if use_explicit_SIMD && V <: SIMD.FastContiguousArray && eltype(V) <: SIMD.ScalarTypes &&
       eltype(V) != Float16 && pick_vector_width(eltype(V)) > 1 # do SIMD
      # 64-byte vectors (8 Float64, 16 Float32) or the native width if wider. Longer than a NEON or
      # AVX2 register: the CPU splits each operation into independent ones it can overlap
      simd_lane_width = max(pick_vector_width(eltype(V)), 64 ÷ sizeof(eltype(V)))
      lane = SIMD.VecRange{Int(simd_lane_width)}(0)
      rmn = rem(l - f + 1, simd_lane_width)
      N_SIMD = l - rmn
      if use_cpu_multithreading
        Threads.@threads for i in f:simd_lane_width:N_SIMD
          @assert last(i) <= N_particle "Out of bounds!"  # Use last because SIMD.VecRange SIMD
          _generic_kernel!(lane+i, coords, kc)
        end
      else
        for i in f:simd_lane_width:N_SIMD
          @assert last(i) <= N_particle "Out of bounds!"  # Use last because SIMD.VecRange SIMD
          _generic_kernel!(lane+i, coords, kc)
        end
      end
      # The remainder: native-width vectors, then one particle at a time (a remainder of up to 15
      # Float32 particles one at a time was up to 1.9x slower than the native width)
      native_lane_width = pick_vector_width(eltype(V))
      N_native = N_SIMD
      if native_lane_width < simd_lane_width
        native_lane = SIMD.VecRange{Int(native_lane_width)}(0)
        N_native = l - rem(l - N_SIMD, native_lane_width)
        for i in N_SIMD+1:native_lane_width:N_native
          @assert last(i) <= N_particle "Out of bounds!"
          _generic_kernel!(native_lane+i, coords, kc)
        end
      end
      for i in N_native+1:l
        @assert last(i) <= N_particle "Out of bounds!"
        _generic_kernel!(i, coords, kc)
      end
    else
      # (TPS serially: GTPSA before v2 is not thread-safe)
      if use_cpu_multithreading && isbitstype(eltype(V))
        Threads.@threads for i in f:l
          @assert last(i) <= N_particle "Out of bounds!"
          _generic_kernel!(i, coords, kc)
        end
      else
        @simd for i in f:l
          @assert last(i) <= N_particle "Out of bounds!"
          _generic_kernel!(i, coords, kc)
        end
      end
    end
  else
    isnothing(particles) || particles == 1:N_particle ||
      error("KernelAbstractions can only launch all particles")
    backend = get_backend(v)
    if backend isa CPU
      # KernelAbstractions on the CPU (PoCL) is only used when asked for: called through an
      # inference barrier, so that it is not compiled (and stored in package images) with every
      # kernel chain that runs on the CPU (44 MB of the SciBmad image)
      Base.inferencebarrier(_launch_KA!)(backend, coords, kc, groupsize, N_particle)
    else
      _launch_KA!(backend, coords, kc, groupsize, N_particle)
    end
  end
  return nothing
end

function _launch_KA!(backend, coords, kc, groupsize, N_particle)
  # GPU backends with an always_inline option (CUDA): every device function inlined into the
  # kernel (integrate_steps!, fringe!, normalized_field, the series): called, their arguments and
  # the coordinates went through local memory (stack frames of 112-328 B per thread). ESR, A100,
  # 1e6 particles: Float64 -26%, Float32 -49% per turn; first compile +0.7 s. Not bitwise (the
  # bend differs at rounding level). No effect on the CPU and Metal (their backends have no field)
  hasfield(typeof(backend), :always_inline) &&
    (backend = Accessors.@set backend.always_inline = true)
  if isnothing(groupsize)
    kernel! = generic_kernel!(backend)
  else
    kernel! = generic_kernel!(backend, groupsize)
  end
  kernel!(coords, kc; ndrange=N_particle)
  return nothing
end

# Kernels launched with KernelAbstractions run asynchronously on a GPU: track! waits for them once
# at its end, not launch! after each kernel (ESR on Metal: 1.0 -> 0.15 s per turn, the GPU waited
# for the host between the kernels). Kernels on one queue run in order
synchronize_launches(coords, ::LaunchOptions{KA}) where {KA} =
  synchronize_launches(coords; use_KA=KA)
function synchronize_launches(coords; groupsize::Union{Nothing,Integer}=nothing,
                              use_KA::Bool=!(get_backend(coords.v) isa CPU && isnothing(groupsize)),
                              kwargs...)
  use_KA && KernelAbstractions.synchronize(get_backend(coords.v))
  return nothing
end

function check_kwargs(mac, kwargs...)
  valid_kwargs = [:(fastgtpsa)=>Bool, :(inbounds)=>Bool]
  for k in kwargs
    if Meta.isexpr(k, :(=))
      pk = Pair(k.args...)
      idx = findfirst(t->t==pk[1], map(t->t[1], valid_kwargs))
      if isnothing(idx)
        error("Unrecognized input to @$(mac) macro: $(pk[1])")
      elseif typeof(pk[2]) != valid_kwargs[idx][2]
        error("Type for keyword argument `$(pk[1])` must be `$(valid_kwargs[idx][2])`")
      end
    else
      error("Unrecognized input to @$(mac) macro: $k")
    end
  end
end

# Also allow launch! on single KernelCalls
@inline launch!(coords::Coords, kcall::KernelCall; kwargs...) = launch!(coords, KernelChain((kcall,), RefState{eltype(coords.v)}(0,0,0,0,0,0,0,0,0,0,1)); kwargs...)

# fastgtpsa=true wraps the body in GTPSA's @FastGTPSA, which must leave the arithmetic of every
# other number type (floats, SIMD lanes, Duals) exactly as written: see agents/kernels.md,
# "Numerical forms that must stay as written"
macro makekernel(args...)
  kwargs = args[1:length(args)-1]
  fcn = last(args)

  fcn.head == :function || error("@makekernel must wrap a function definition")
  body = esc(fcn.args[2])
  signature = fcn.args[1].args

  fcn_name = esc(signature[1])
  args = esc.(signature[2:end])

  # Check if function body contains a return:
  MacroTools.postwalk(body) do x
    !(@capture(x, return _)) || error("Return statement not permitted in a kernel function $(signature[1])")
  end

  check_kwargs(:makekernel, kwargs...)
  kwargnames = map(t->t[1], map(t->Pair(t.args...), kwargs))
  kwargvals = map(t->t[2],map(t->Pair(t.args...), kwargs))

  idx_fastgtpsa = findfirst(t->t==:fastgtpsa, kwargnames)
  idx_inbounds = findfirst(t->t==:inbounds, kwargnames)

   if isnothing(idx_fastgtpsa) || !kwargvals[idx_fastgtpsa] # no fastgtpsa
    if isnothing(idx_inbounds) || kwargvals[idx_inbounds] # inbounds
      return quote
        @inline function $(fcn_name)($(args...))
          @inbounds begin
            $(body)
          end
        end
      end
    else # no inbounds
      return quote
        @inline function $(fcn_name)($(args...))
          $(body)
        end
      end
    end
  else # fastgtpsa
    if isnothing(idx_inbounds) || kwargvals[idx_inbounds] # inbounds
      return quote
        @inline function $(fcn_name)($(args...))
          @inbounds begin @FastGTPSA begin
            $(body)
          end end
        end
      end
    else # no inbounds
      return quote
        @inline function $(fcn_name)($(args...))
          @FastGTPSA begin
            $(body)
          end 
        end
      end

    end
  end

end
