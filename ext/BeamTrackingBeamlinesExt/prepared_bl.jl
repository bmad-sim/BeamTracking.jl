# universal! builds the kernel chain of an element (slice) without launching it, as a
# PreKernelChain, and run! launches it. What depends on the Bunch at the call (bunch.t_ref) is kept
# in the chain as a PreParameter and evaluated by run! just before the launch. track!(bunch, bl)
# builds and runs each chain at every call; prepare builds them once, to track the same Bunch many
# times (e.g. turns of a ring) with track!(bunch, chains).

using BeamTracking: num_lower, time_lower, batch_lower
using StaticArrays: StaticArray

# g(bunch) is the value at the call. Like TimeDependentParam, it is a closure that calls the closures
# of the PreParameters it is computed from directly (a value computed from PreParameters is one):
# evaluating nested PreParameters through one recursive method would defeat type inference (a
# prepared ramp was 10x slower). Captured values must be concrete: a captured type is a DataType,
# and a captured variable assigned twice is boxed
struct PreParameter{G}
  g::G
end

# f(bunch, args...), where the arguments that are PreParameters are evaluated at the call
PreParameter(f, args::Tuple) = (let f = f, gs = map(_getter, args); PreParameter(bunch -> f(bunch, map(g -> g(bunch), gs)...)) end)
_getter(a::PreParameter) = a.g
_getter(a) = (let a = a; bunch -> a end)

process_preparameter(p::PreParameter, bunch) = p.g(bunch)
# Inside the arguments of a kernel (e.g. a tuple of parameters or a vector of strengths), only if
# the type contains a PreParameter
process_preparameter(a::Union{Tuple,NamedTuple,StaticArray}, bunch) =
  has_preparameter(typeof(a)) ? map(x -> process_preparameter(x, bunch), a) : a
process_preparameter(a, bunch) = a

# A static array of kernel arguments whose element type is not concrete (e.g. strengths of which
# some are PreParameters: normalized and unnormalized ones under a ramp) becomes a tuple when the
# chain is stored, so that its PreParameters are found (has_preparameter looks at the element type
# of an array) and evaluated type stably at every call. Other chains are stored as they are
_concrete_args(kc::KernelChain) = KernelChain(map(_concrete_args, kc.chain), kc.ref, kc.batch_start,
  map(_concrete_args, kc.transforms_out), map(_concrete_args, kc.transforms_in))
_concrete_args(c::BeamTracking.KernelCall) = BeamTracking.KernelCall(c.kernel, _concrete_args(c.args))
_concrete_args(a::Tuple) = map(_concrete_args, a)
_concrete_args(a::StaticArray) = isconcretetype(eltype(a)) ? a : map(_concrete_args, Tuple(a))
_concrete_args(a) = a
@generated _has_abstract_array(::Type{T}) where {T} = __has_abstract_array(T)
__has_abstract_array(T) = (T <: StaticArray && !isconcretetype(eltype(T))) ||
  (T <: Tuple && isconcretetype(T) && any(__has_abstract_array, fieldtypes(T))) ||
  (T <: Union{BeamTracking.KernelCall,KernelChain} && isconcretetype(T) && any(__has_abstract_array, fieldtypes(T)))

# A compile-time constant (otherwise every argument of every chain is inspected at every call)
@generated has_preparameter(::Type{T}) where {T} = _has_preparameter(T)
_has_preparameter(T) = T <: PreParameter ||
  (T <: Union{Tuple,NamedTuple} && isconcretetype(T) && any(_has_preparameter, fieldtypes(T))) ||
  (T <: StaticArray && _has_preparameter(eltype(T)))

# Arithmetic as for TimeDependentParam: a value computed from a PreParameter is one, e.g. every
# strength computed from the reference momentum at the element when it is time dependent (without
# the per-particle ramp). Comparisons: see below
for op in (:+, :-, :*, :/, :^)
  @eval begin
    Base.$op(a::PreParameter, b::PreParameter) = (let ga = a.g, gb = b.g; PreParameter(bunch -> $op(ga(bunch), gb(bunch))) end)
    Base.$op(a::PreParameter, b) = (let ga = a.g, b = b; PreParameter(bunch -> $op(ga(bunch), b)) end)
    Base.$op(a, b::PreParameter) = (let a = a, gb = b.g; PreParameter(bunch -> $op(a, gb(bunch))) end)
  end
end
# (Base has ^(x, ::Integer) for any x)
Base.:^(a::PreParameter, b::Integer) = (let ga = a.g, b = b; PreParameter(bunch -> ga(bunch)^b) end)
Base.literal_pow(::typeof(^), a::PreParameter, ::Val{N}) where {N} =
  (let ga = a.g; PreParameter(bunch -> Base.literal_pow(^, ga(bunch), Val{N}())) end)
for f in (:+, :-, :sqrt, :exp, :log, :sin, :cos, :tan, :sinh, :cosh, :tanh, :inv, :asin, :acos, :atan,
          :float, :abs, :sign, :conj)
  @eval Base.$f(a::PreParameter) = (let ga = a.g; PreParameter(bunch -> $f(ga(bunch))) end)
end
for f in (:(Base.atan), :(BeamTracking.atan2))
  @eval begin
    $f(a::PreParameter, b::PreParameter) = (let ga = a.g, gb = b.g; PreParameter(bunch -> $f(ga(bunch), gb(bunch))) end)
    $f(a::PreParameter, b) = (let ga = a.g, b = b; PreParameter(bunch -> $f(ga(bunch), b)) end)
    $f(a, b::PreParameter) = (let a = a, gb = b.g; PreParameter(bunch -> $f(a, gb(bunch))) end)
  end
end
# (the zero of the value's type, e.g. Float32 for Float32 coordinates)
Base.zero(a::PreParameter) = (let ga = a.g; PreParameter(bunch -> zero(ga(bunch))) end)
Base.broadcastable(a::PreParameter) = Ref(a)
# Comparisons as for a TimeDependentParam that is not constant: == and isapprox are false, so the
# lowering takes its general branch, which is right for any value at the call (the strength
# checks only skip work: e.g. no rotation kernels for a zero tilt; no_skew_dipole then decides from
# the stored values). Orderings are errors: a decision that depends on the call cannot be made
# when preparing. (With numbers only: methods for any other argument invalidated every comparison
# inferred for an abstract type, in all packages loaded before. With other values, == falls back
# to === (false); isapprox and the orderings are a MethodError)
for op in (:(==), :isapprox)
  @eval Base.$op(::PreParameter, ::PreParameter; kw...) = false
  @eval Base.$op(::PreParameter, ::Number; kw...) = false
  @eval Base.$op(::Number, ::PreParameter; kw...) = false
end
for op in (:(<), :(<=), :isless)
  @eval Base.$op(::PreParameter, ::Number; kw...) = error("A value that depends on the call cannot be compared when preparing")
  @eval Base.$op(::Number, ::PreParameter; kw...) = error("A value that depends on the call cannot be compared when preparing")
end
# Lowered to the coordinates' number type at the call (as RefState fields and kernel arguments are)
BeamTracking.num_lower(::Type, a::PreParameter) = (let ga = a.g; PreParameter(b -> num_lower(eltype(b.coords.v), ga(b))) end)

# kc is the KernelChain, or a PreParameter whose value is the PreKernelChain (a chain built at the
# call, see universal!). After the launch, bunch.t_ref increases by dt, bunch.p_over_q_ref is
# p_over_q_ref_exit, and the position of the Bunch is s_exit and step_exit. ibs: the chain has an
# IBS kick, which reads the statistics of the whole Bunch (decided once here, so that track! only
# reads a flag per chain)
struct PreKernelChain{K,D,P,S}
  kc::K
  dt::D
  p_over_q_ref_exit::P
  s_exit::S
  step_exit::Int
  ibs::Bool
  PreKernelChain(kc::K, dt::D, p_over_q_ref_exit::P, s_exit::S,
                 step_exit::Integer) where {K,D,P,S} =
    new{K,D,P,S}(kc, dt, p_over_q_ref_exit, s_exit, step_exit, _has_ibs(kc))
end
# (a chain built at the call: not known, so assumed)
_has_ibs(kc::KernelChain) = any(c -> c.kernel === BeamTracking.ibs_damping_and_diffusion!, kc.chain)
_has_ibs(kc) = true

# (see _concrete_args above)
_concrete_args(pc::PreKernelChain) = _has_abstract_array(typeof(pc.kc)) ?
  PreKernelChain(_concrete_args(pc.kc), pc.dt, pc.p_over_q_ref_exit, pc.s_exit, pc.step_exit) : pc

# The PreParameters are lowered as the RefState constructor, and make_kernel_call and push, lower
# what universal! passes there
# (also a tuple of parameters or a vector of strengths that contains PreParameters; the number type
# is that of the coordinates, which the RefState has, not captured: a captured type is a DataType)
process_field(a, bunch) = has_preparameter(typeof(a)) ? batch_lower(process_preparameter(a, bunch)) : a
process_arg(a, bunch) = has_preparameter(typeof(a)) ?
  num_lower(eltype(bunch.coords.v), time_lower(batch_lower(process_preparameter(a, bunch)))) : a

function process_preparameters(kc::KernelChain, bunch)
  T = BeamTracking.coordstype(kc.ref)
  call(c) = BeamTracking.KernelCall(c.kernel, map(a -> process_arg(a, bunch), c.args))
  r = kc.ref
  fields = (r.t_enter, r.beta_gamma_enter, r.t_exit, r.beta_gamma_exit, r.L, r.g, r.ds_step, r.s0, r.s_enter)
  ref = RefState{T}(map(a -> process_field(a, bunch), fields)..., r.step0, r.n_steps)
  return KernelChain(map(call, kc.chain), ref, kc.batch_start, map(call, kc.transforms_out),
                     map(call, kc.transforms_in))
end

# universal! launches its chain with this when tracking (one dynamic call per element)
function run_chain!(bunch::Bunch, kc::KernelChain; kwargs...)
  # noinline necessary here for small binaries and faster execution
  @noinline launch!(bunch.coords, process_preparameters(kc, bunch); kwargs...)
  return nothing
end

# Not with run_chain!: a call with keyword arguments is not inlined, and p.kc passed to a call is
# copied out of p, which is boxed in the Vector of chains (each 8% slower for one particle on ESR).
# The launch! options come as LaunchOptions in a Ref: passed to this dynamic call as keyword
# arguments (or by value) they were allocated for each chain, and as values (not type parameters)
# they made the launches slower (together 10% of an ESR turn for one particle). The position of the
# Bunch is set by track! after the last chain. particles: the range of particles launched (all if
# not given)
function run!(bunch::Bunch, p::PreKernelChain, opts::Base.RefValue, particles...)
  kc = process_preparameters(p.kc, bunch)
  dt = process_preparameter(p.dt, bunch)
  p_over_q_ref_exit = process_preparameter(p.p_over_q_ref_exit, bunch)
  # noinline necessary here for small binaries and faster execution
  @noinline launch!(getfield(bunch, :coords), kc, opts[], particles...)
  bunch.t_ref = bunch.t_ref + dt
  bunch.p_over_q_ref = p_over_q_ref_exit
  return nothing
end


# prepare: the chain is stored, and the next element is built for the reference momentum after
# this one, unless that is only known at the call (with a time dependent reference energy, where
# the next element only uses it at the call too)
function push_chain!(chains::Vector, bunch, pc)
  push!(chains, _concrete_args(pc))
  pc.p_over_q_ref_exit isa PreParameter || (bunch.p_over_q_ref = pc.p_over_q_ref_exit)
  return nothing
end

# The chains of bl for bunch, which is not tracked. The keyword arguments are those of
# track!(bunch, bl) without the launch! ones
function prepare(
  bunch::Bunch,
  bl::Beamline;
  scalar_params::Bool=false,
  ramp_particle_energy_without_rf::Bool=false,
  ramp_update_each_particle::Bool=false,
  rf_on::Bool=true,
  batch_start=1,
  notify::Bool=true,
)
  chains = PreKernelChain[]
  length(bl.line) == 0 && return chains
  # Resolved once for the whole Beamline
  ref = resolve_reference!(bunch, Beamlines.trygetproperty(bl, :species_ref),
                           Beamlines.trygetproperty(bl, :p_over_q_ref), notify)
  context = bl.context
  # These are static for the whole Beamline, so the Vals are built once here and not per element
  v_ramp_particle_energy_without_rf = Val(ramp_particle_energy_without_rf)
  v_ramp_update_each_particle = Val(ramp_update_each_particle)
  v_shift_time = Val(bunch.species != ref.species_ref)
  # Built with a copy (at the beginning of the Beamline), whose reference momentum push_chain! and
  # position universal! change as the elements do
  b = Bunch(bunch.species, bunch.p_over_q_ref, bunch.t_ref, bunch.coords)
  for ele in bl.line
    @noinline _track!(b, ele, context, ref, scalar_params, v_ramp_particle_energy_without_rf,
                      v_ramp_update_each_particle, v_shift_time, rf_on, batch_start, chains)
  end
  return chains
end

# n_turns turns through the chains, calling before_turn(b, turn, particles) before each turn (b is
# the Bunch tracked, particles the range of its particles). With use_cpu_multithreading on the CPU
# (without KernelAbstractions), the threads are started once per call: the particles are split into
# n_chunks chunks (by default one per thread), each tracked through all turns by one task with its
# own copy of the Bunch and serial launches. The copies share the coordinates except the state: each
# has its own, copied back at the end, in which only its rows (particles) are current (before_turn
# must read and write the state of b, not of bunch). A single chunk is tracked serially. With IBS
# (the statistics of the whole Bunch before each kick) and several chunks each launch is threaded
# instead. TPS coordinates are tracked serially (only isbits coordinates are chunked): GTPSA before
# v2 is not thread-safe
function track!(bunch::Bunch, chains::Vector{PreKernelChain}; n_turns::Integer=1,
                before_turn=nothing, n_chunks::Integer=Threads.nthreads(), kwargs...)
  n_chunks >= 1 || throw(ArgumentError("n_chunks must be at least 1"))
  o = BeamTracking.LaunchOptions(bunch.coords; kwargs...)
  N = size(bunch.coords.v, 1)
  # Chunks of len particles (the last takes the rest), len a multiple of M:
  # - of the SIMD lanes of launch! (64 bytes), so that every particle takes the same path (SIMD
  #   lanes, narrower lanes or single) as without chunks, and the results are bitwise the same;
  # - of 128 bytes per coordinate, a multiple of every common cache line (64 B on x86 and most ARM,
  #   128 B on Apple M and POWER), so that two threads do not write the same line of a coordinate
  #   (when its column starts on a line: N*sizeof(T) a multiple of the line size).
  #   (128 B of the byte-sized state too, chunks of 128 particles, ran slower: agents/kernels.md;
  #   each chunk writes the state in its own copy instead, below)
  # Nothing is detected at load or precompile time
  T = eltype(bunch.coords.v)
  M = isbitstype(T) ? max(1, 128 ÷ sizeof(T)) : 1
  len = M*cld(cld(N, n_chunks), M)
  multithreaded = o isa BeamTracking.LaunchOptions{false,<:Any,true}
  # In chunks if there are several, the coordinates are isbits and there is no IBS (the flags are
  # only read then)
  chunked = multithreaded && isbitstype(T) && len < N && !any(pc -> pc.ibs, chains)
  # (see run!) Multithreaded, the launches are serial in chunks and with one chunk; they are
  # threaded only with IBS and several chunks (TPS serially, in launch!)
  opts = Ref(multithreaded && (chunked || len >= N) ?
             BeamTracking.LaunchOptions(bunch.coords; kwargs..., use_cpu_multithreading=false) : o)
  if chunked
    species, p_over_q_ref, t_ref, s, step = bunch.species, bunch.p_over_q_ref, bunch.t_ref, bunch.s,
                                            bunch.step
    track_chunk = c -> begin
      r = (c - 1)*len + 1:min(c*len, N)
      # The state in a copy per chunk (its rows copied in and back), the other arrays shared: the
      # state of a chunk of 16 rows is 16 bytes, so several chunks share each of its cache lines,
      # and the kernels store it at every element (shared, 63 chunks of 16 particles were 1.5x (ESR)
      # to 3.8x (FODO) slower on a 64-core EPYC). The same Coords type (for a Vector state, as
      # Bunch makes it), so the same kernels; the copy is of N bytes, only the chunk's rows touched
      coords = getfield(bunch, :coords)
      state = similar(coords.state)
      copyto!(state, first(r), coords.state, first(r), length(r))
      b = Bunch(species, p_over_q_ref, t_ref, s, step,
                BeamTracking.Coords(state, coords.v, coords.q, coords.weight, coords.callbacks))
      try
        for turn in 1:n_turns
          isnothing(before_turn) || before_turn(b, turn, r)
          for pc in chains
            @noinline run!(b, pc, opts, r)
          end
        end
      finally
        copyto!(coords.state, first(r), state, first(r), length(r))
      end
      if c == 1
        bunch.t_ref = b.t_ref
        bunch.p_over_q_ref = b.p_over_q_ref
      end
    end
    # (:dynamic: it can be nested in another threaded region, unlike :static)
    Threads.@threads :dynamic for c in 1:cld(N, len)
      track_chunk(c)
    end
  else
    for turn in 1:n_turns
      isnothing(before_turn) || before_turn(bunch, turn, 1:N)
      for pc in chains
        @noinline run!(bunch, pc, opts)
      end
    end
  end
  # The position of the Bunch after the last chain (set once, not per chain: 1 ns per element)
  if !isempty(chains)
    pc = last(chains)
    bunch.s = pc.s_exit
    bunch.step = pc.step_exit
  end
  BeamTracking.synchronize_launches(bunch.coords, opts[])
  return bunch
end
