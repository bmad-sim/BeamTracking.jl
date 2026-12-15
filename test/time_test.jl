using Beamlines

# Unless the element already has one, the split it used with the old default tracking method
# (SciBmadStandard): solenoid -> SKS, quadrupole first -> MKM, dipole or higher first -> DKD,
# zero length -> Exact
function default_tracking_method(ele)
  isnothing(ele.tracking_method) || return ele.tracking_method
  ele.L == 0 && return Exact()
  isnothing(ele.BMultipoleParams) && return DriftKick()
  o = first(ele.BMultipoleParams.order)
  return o == 0 ? SolenoidKick() : o == 2 ? MatrixKick() : DriftKick()
end

# The fringe field models a LatElement had before they were set per end (fringe_in, fringe_out):
# both ends, the bend edge (cylindrical_dipole = false) with BendParams
function set_default_fringe!(ele)
  f = isnothing(ele.BendParams) ? HardEdge() : HardEdge(cylindrical_dipole=false)
  ele.fringe_in = f
  ele.fringe_out = f
end

# Given a list of element parameters, tracks
# two elements with same initial particle coordinates,
# but element parameters' signs flipped. Then compares
# that with tracking two particles through a single
# time dependent element where the parameters go with ft
# and the two particles' z coordinates are separated by C_LIGHT*pi
# so one particle sees positive strengths other negative
function test_time(
  dynamic_params, 
  static_params=(;); 
  v=nothing, 
  q=nothing, 
  ft=(v)->v*cos(Time()),
  extra_tests=(),
)

  if isnothing(v)
    v = (rand(1,6).-0.5)*1e-4; v[5] = 0; v[6] = 0;
  end
  if isnothing(q)
    q = rand(1,4)
    q = q/norm(q) # Normalize quaternion to 1
  end
  E_ref = 100e9
  species = Species("electron")

  ele_plus = LatElement()
  ele_minus = LatElement()
  ele_time = LatElement()
  for (k,val) in pairs(dynamic_params)
    setproperty!(ele_plus, k, Beamlines.deval(ft(val))(v[5]))
    setproperty!(ele_minus, k, Beamlines.deval(ft(val))(v[5]/BeamTracking.C_LIGHT-pi))
    setproperty!(ele_time, k, Beamlines.deval(ft(val)))
  end
  for (k,val) in pairs(static_params)
    setproperty!(ele_plus, k, val)
    setproperty!(ele_minus, k, val)
    setproperty!(ele_time, k, val)
  end


  ele_plus.tracking_method = default_tracking_method(ele_plus)
  ele_minus.tracking_method = default_tracking_method(ele_minus)
  ele_time.tracking_method = default_tracking_method(ele_time)
  set_default_fringe!(ele_plus)
  set_default_fringe!(ele_minus)
  set_default_fringe!(ele_time)

  bl_plus = Beamline([ele_plus], E_ref=E_ref, species_ref=species)
  bl_minus = Beamline([ele_minus], E_ref=E_ref, species_ref=species)
  bl_time = Beamline([ele_time], E_ref=E_ref, species_ref=species)

  b0_plus = Bunch(deepcopy(v), deepcopy(q); p_over_q_ref=bl_plus.p_over_q_ref, species=bl_plus.species_ref)
  b0_minus = Bunch(deepcopy(v), deepcopy(q); p_over_q_ref=bl_minus.p_over_q_ref, species=bl_minus.species_ref)
  b0_time = Bunch(vcat(v,v), vcat(q,q); p_over_q_ref=bl_time.p_over_q_ref, species=bl_time.species_ref)
  b0_time.coords.v[2,5] += -BeamTracking.C_LIGHT*pi

  track!(b0_plus, bl_plus)
  track!(b0_minus, bl_minus)
  # Ensure branchlessness of parameters with explicit SIMD
  track!(b0_time, bl_time; use_explicit_SIMD=true, use_KA=false) 
  
  @test b0_time.coords.v[1,1:4] ≈ b0_plus.coords.v[1:4]
  @test b0_time.coords.q[1,:]' ≈ b0_plus.coords.q
  @test b0_time.coords.v[2,1:4] ≈ b0_minus.coords.v[1:4]
  @test b0_time.coords.q[2,:]' ≈ b0_minus.coords.q

  for extra_test in extra_tests
    @test extra_test(b0_plus, b0_minus, b0_time)
  end
end

@testset "Time" begin
  # Right now length is not allowed to be a function of time 
  # It is kind of weird to do so but maybe possible so should 
  # be discussed.

  # Test each of the splits: DKD, MKM, SKS, BKB
  # MKM:
  test_time((;Kn1=0.36), (;L=0.5))
  test_time((;Kn1=0.36, Ks2=-1.2, Kn12=105.), (;L=3.4))

  # SKS:
  test_time((;Ksol=1.2), (;L=3.4)) 
  test_time((;Ksol=0.23, Kn1=0.36, Ks2=-1.2, Kn12=105.), (;L=3.4))

  # DKD:
  test_time((;Kn0=1e-2, Kn1=-2, Kn3=14), (;L=5.1))

  # BKB with time dependent face angles (a SIMD Vec in the kernel: always a face)
  test_time((;Kn0=1e-4, e1=2e-2, e2=3e-2), (;L=1.4))

  # Same but with DefExpr:
  Kn1 = 0.36
  Ks2 = -1.2
  L = 3.4
  Kn12 = 105.
  Kn3 = 14
  Kn0 = 1e-2
  Ksol = -0.23
  # MKM:
  test_time((;Kn1=DefExpr(()->Kn1)), (;L=DefExpr(()->L)))
  test_time((;Kn1=DefExpr(()->Kn1), Ks2=DefExpr(()->Ks2), Kn12=DefExpr(()->Kn12)), (;L=DefExpr(()->L)))

  # SKS:
  test_time((;Ksol=DefExpr(()->Ksol)), (;L=DefExpr(()->L)))
  test_time((;Ksol=DefExpr(()->Ksol), Kn1=DefExpr(()->Kn1), Ks2=DefExpr(()->Ks2), Kn12=DefExpr(()->Kn12)), (;L=DefExpr(()->L)))

  # DKD:
  test_time((;Kn0=DefExpr(()->Kn0), Kn1=DefExpr(()->Kn1), Kn3=DefExpr(()->Kn3)), (;L=DefExpr(()->L)))

  # Now with different types of multipoles entered:
  test_time((;Bn1=DefExpr(()->Kn1)), (;L=DefExpr(()->0.5)))
  test_time((;Bn1L=DefExpr(()->Kn1), Ks2L=DefExpr(()->Ks2), Bn12=DefExpr(()->Kn12)), (;L=DefExpr(()->3.4)))

  # SKS:
  test_time((;Bsol=DefExpr(()->Ksol)), (;L=DefExpr(()->3.4)))
  test_time((;BsolL=DefExpr(()->Ksol)), (;L=DefExpr(()->3.4)))
  test_time((;KsolL=DefExpr(()->Ksol), Bn1L=DefExpr(()->Kn1), Bs2=DefExpr(()->Ks2), Kn12L=DefExpr(()->Kn12)), (;L=DefExpr(()->3.4)))

  # DKD:
  test_time((;Bn0L=DefExpr(()->Kn0), Kn1L=DefExpr(()->Kn1), Bn3=DefExpr(()->Kn3)), (;L=DefExpr(()->L)))
  test_time((;Bn0L=Kn0, Kn1L=DefExpr(()->Kn1), Bn3=DefExpr(()->Kn3)), (;L=DefExpr(()->L)))
  test_time((;Bn0L=DefExpr(()->Kn0), Kn1L=DefExpr(()->Kn1), Bn3=DefExpr(()->Kn3)), (;L=0))
  test_time((;Bn0L=Kn0, Kn1L=DefExpr(()->Kn1), Bn3=DefExpr(()->Kn3)), (;L=0))

  # Aperture:
  # let's make a time-dependent aperture which oscillates but will allow both
  # particles through
  function check_state(p, m, t, state=BeamTracking.STATE_ALIVE)
    if !all(p.coords.state .== m.coords.state .== t.coords.state .== state)
      error("Test failed: p.coords.state = $(p.coords.state), m.coords.state = $(m.coords.state),
      t.coords.state = $(t.coords.state), state = $state")
    else
      return true
    end
  end

  test_time(
    (;x2_limit=1), 
    (;aperture_shape = ApertureShape.Rectangular); 
    v=[0.5 0 0 0 0 0],
    ft=(v)->v*cos(2*Time()),
    extra_tests=(check_state,)
  )

  # now one where all particle should die
  test_time(
    (;x2_limit=1), 
    (;aperture_shape = ApertureShape.Rectangular); 
    v=[0.5 0 0 0 0 0],
    ft=(v)->v*sin(2*Time()),
    extra_tests=((p,m,t)->check_state(p,m,t,BeamTracking.STATE_LOST_POS_X),)
  )

#=
  # Test that time evaluation works for structs
  # This tests time_lower, teval, and static_timecheck on structs with TimeDependentParam fields
  @testset "Time evaluation for structs" begin
    # Create a simple struct with flexible types - one TimeDependentParam field, one constant
    struct TimeTestStruct{T1,T2}
      x::T1
      y::T2
    end

    # Create test data
    tdp_x = 3.0 * Time()
    test_struct = TimeTestStruct(tdp_x, 5.0)

    # Test 1: time_lower converts TimeDependentParam to TimeFunction
    # constant field remains unchanged
    lowered = BeamTracking.time_lower(test_struct)
    @test lowered.x isa BeamTracking.TimeFunction
    @test lowered.y == 5.0

    # Test 2: static_timecheck detects TimeFunction in lowered struct
    @test BeamTracking.static_timecheck(lowered) == true

    # Test 3: teval evaluates struct at given time
    for t in [0.0, 1.0, 2.5, -1.0]
      evaluated = BeamTracking.teval(lowered, t)
      @test evaluated isa TimeTestStruct
      @test evaluated.x ≈ 3.0 * t
      @test evaluated.y == 5.0
    end

    # Test 4: No time params - static_timecheck returns false
    test_struct_no_time = TimeTestStruct(1.0, 2.0)
    @test BeamTracking.static_timecheck(test_struct_no_time) == false

    # Test 5: time_lower returns same object when no fields changed
    @test BeamTracking.time_lower(test_struct_no_time) === test_struct_no_time

    # Test 6: Nested structs
    struct TimeOuterStruct{T}
      inner::T
      scale::Float64
    end

    nested_struct = TimeOuterStruct(test_struct, 2.0)
    lowered_nested = BeamTracking.time_lower(nested_struct)
    @test lowered_nested.inner.x isa BeamTracking.TimeFunction
    @test BeamTracking.static_timecheck(lowered_nested) == true

    for t in [0.0, 1.0, 2.5]
      evaluated = BeamTracking.teval(lowered_nested, t)
      @test evaluated isa TimeOuterStruct
      @test evaluated.inner isa TimeTestStruct
      @test evaluated.inner.x ≈ 3.0 * t
      @test evaluated.inner.y == 5.0
      @test evaluated.scale == 2.0
    end
  end
=#
  
end
@testset "Float32 time dependence" begin
  # Float64 numbers captured by time functions are lowered with them, so Float32 tracking evaluates 
  # them in Float32 (also through literal_pow, whose closure has the static parameter N)
  tf = BeamTracking.time_lower(sqrt((0.3 + 1e5*Time())^2 + 0.2*Time()))
  tf32 = BeamTracking.num_lower(Float32, tf)
  @test tf32(1f-6) isa Float32
  @test tf32(1f-6) ≈ tf(1e-6) rtol=1e-6
  @test BeamTracking.num_lower(Float64, tf) === tf

  # Float32 tracking of a lattice with Float64 time dependent strengths (MatrixKick with a time 
  # dependent tilt, BendKick, DriftKick) and a per-particle ramp agrees with Float64 tracking
  e = Species("electron")
  R = Beamlines.E_to_R(e, 10e9)
  lat() = [Quadrupole(L=0.5, Kn1=-0.2 + 1e5*Time(), Ks1=0.05), Drift(L=1.0), 
           SBend(L=1.0, g=0.01, Kn1=0.01*(1 + 1e5*Time())), Sextupole(L=0.2, Kn2=1.0 + 1e5*Time())]
  v0 = 1e-3 .* [1 2 -1 0.5 3 1; -2 0 1 -1 0 -2; 0.5 -1 2 1 -3 0.5; 1 1 1 1 1 1]
  for (kw, p_over_q_ref) in (((;), R), ((; ramp_update_each_particle=true), R*(1 + 1e4*Time())))
    bl = Beamline(lat(); p_over_q_ref, species_ref=e)
    b64 = Bunch(copy(v0); species=e, p_over_q_ref=R)
    track!(b64, bl; kw...)
    for use_explicit_SIMD in (false, true)
      b32 = Bunch(Float32.(v0); species=e, p_over_q_ref=Float32(R))
      track!(b32, bl; use_explicit_SIMD, kw...)
      @test eltype(b32.coords.v) == Float32
      @test maximum(abs.(b32.coords.v .- b64.coords.v)) < 1e-6
      @test maximum(abs.(b64.coords.v .- v0)) > 1e-3 # the lattice does something
    end
  end
end

@testset "Dual and Float16 time dependence" begin
  # Dual{Float32} coordinates evaluate time functions lowered like Float32 at their Dual times: the
  # values are bitwise those of Float32 tracking, the derivatives (with dpx/dz from Kn1(t)) those
  # of Dual{Float64} to Float32 precision. Float16 cannot represent times in seconds: it errors
  e = Species("electron")
  R = Beamlines.E_to_R(e, 10e9)
  lat() = [Quadrupole(L=0.5, Kn1=-0.2 + 1e8*Time()), Drift(L=1.0),
           Sextupole(L=0.2, Kn2=1.0 + 1e8*Time())]
  v0 = 1e-3 .* [1 2 -1 0.5 3 1; -2 0 1 -1 0 -2]
  for (kw, p_over_q_ref) in (((;), R), ((; ramp_update_each_particle=true), R*(1 + 1e4*Time())))
    bl = Beamline(lat(); p_over_q_ref, species_ref=e)
    for use_explicit_SIMD in (false, true)
      jac = Dict()
      for T in (Float64, Float32)
        vd = [ForwardDiff.Dual{Nothing}(T(v0[i,j]), ntuple(k -> T(k == j), 6))
              for i in 1:2, j in 1:6]
        bd = Bunch(vd; species=e, p_over_q_ref=T(R))
        track!(bd, bl; use_explicit_SIMD, kw...)
        b = Bunch(T.(v0); species=e, p_over_q_ref=T(R))
        track!(b, bl; use_explicit_SIMD, kw...)
        @test eltype(bd.coords.v) == ForwardDiff.Dual{Nothing,T,6}
        @test isequal(ForwardDiff.value.(bd.coords.v), b.coords.v)
        jac[T] = [ForwardDiff.partials(bd.coords.v[1,i])[j] for i in 1:6, j in 1:6]
      end
      @test abs(jac[Float64][2,5]) > 2e-4 # the time dependence (dpx/dz) is seen
      @test maximum(abs.(jac[Float32] .- jac[Float64])) < 1e-6
    end
    for T in (Float16, ForwardDiff.Dual{Nothing,Float16,1})
      b = Bunch(T.(v0); species=e, p_over_q_ref=Float16(R))
      @test_throws "cannot be tracked in Float16" track!(b, bl; kw...)
    end
  end
end

@testset "Time dependent dipole in a bend" begin
  # A time dependent dipole strength in a bend tracks each particle like the constant strength at 
  # its own time (its rotated skew strength is time dependent too, but zero)
  e = Species("electron")
  R = Beamlines.E_to_R(e, 1e9)
  t0 = 1e-3
  f(t) = 0.01 + 1e7*(t - t0) # Changes by ~10% over the bunch
  v0 = [1e-3 1e-4 -1e-3 2e-4 1e-2 1e-3; -2e-3 0 1e-3 -1e-4 -3e-2 -2e-3]
  beta_gamma = abs(R)*BeamTracking.C_LIGHT/massof(e)
  for tm in (BendKick(), Exact())
    bend(Kn0) = Beamline([SBend(L=1.0, g_ref=0.01, Kn0=Kn0, tracking_method=tm)]; p_over_q_ref=R, species_ref=e)
    b = Bunch(copy(v0); species=e, p_over_q_ref=R, t_ref=t0)
    track!(b, bend(f(Time())))
    for i in 1:size(v0, 1)
      bi = Bunch(v0[i:i,:]; species=e, p_over_q_ref=R, t_ref=t0)
      track!(bi, bend(f(BeamTracking.compute_time(v0[i,5], v0[i,6], t0, beta_gamma))))
      @test bi.coords.v ≈ b.coords.v[i:i,:] atol=1e-17
    end
    b0 = Bunch(copy(v0); species=e, p_over_q_ref=R, t_ref=t0)
    track!(b0, bend(f(t0)))
    @test maximum(abs.(b0.coords.v .- b.coords.v)) > 1e-4 # the time dependence matters
  end
end

@testset "Time dependent parameters at the entrance time" begin
  # Every time dependent parameter of an element (strengths, also of the edges after the body,
  # misalignments, also in the transforms of the callbacks, and with the per-particle ramp) is
  # evaluated at the particle's time at the entrance of the element (of each slice): each particle
  # tracks exactly like the element with the constant values at its own entrance time. (Before
  # Dec 2026 each kernel computed the time from its own coordinates: the kernels after the body and
  # the callbacks saw it shifted by the slip of the particle)
  e = Species("electron")
  R = Beamlines.E_to_R(e, 1e9)
  t0 = 1e-3
  v0 = [1e-3 1e-4 -1e-3 2e-4 1e-2 1e-3; -2e-3 0 1e-3 -1e-4 -3e-2 -2e-3; 5e-4 -2e-4 2e-4 1e-4 2e-2 5e-4]
  beta_gamma = abs(R)*BeamTracking.C_LIGHT/massof(e)
  t_in(i) = BeamTracking.compute_time(v0[i,5], v0[i,6], t0, beta_gamma)
  # The coordinates in the lab frame at the steps inside the element (particle, coordinates)
  function tracked(eles, v; p_over_q_ref=R, cb=true, kw...)
    steps = Tuple{Int,Matrix{Float64}}[]
    save!(i, c, p) = (transforms_out!(i, c, p); push!(steps, (i, c.v[i:i,:])); transforms_in!(i, c, p))
    b = Bunch(copy(v), repeat([1.0 0 0 0], size(v, 1)); species=e, p_over_q_ref=R, t_ref=t0,
              callbacks=cb ? (save!,) : ())
    track!(b, Beamline(eles; p_over_q_ref, species_ref=e); use_explicit_SIMD=false, kw...)
    return b.coords.v, b.coords.q, steps
  end
  x_offset(t) = 1e-3 + 1e5*(t - t0)
  tilt(t) = 0.01 + 1e6*(t - t0)
  Kn0(t) = 0.01 + 1e7*(t - t0)
  Kn1(t) = 0.3 + 1e8*(t - t0)
  P(t) = R*(1 + 1e4*(t - t0))
  cases = (
    # misaligned bend with a time dependent field (edges, callbacks inside)
    (f -> [SBend(L=1.0, g_ref=0.01, Kn0=Kn0(f), x_offset=x_offset(f), tilt=tilt(f), n_steps=4)], (;)),
    # per-particle ramp of the reference energy with a time dependent quadrupole (callbacks with
    # transforms are not supported there)
    (f -> [Quadrupole(L=0.5, Kn1=Kn1(f), n_steps=3)],
     (; p_over_q_ref=P(Time()), ramp_update_each_particle=true, cb=false)),
  )
  for (line, kw) in cases
    v, q, steps = tracked(line(Time()), v0; kw...)
    for i in axes(v0, 1)
      vi, qi, si = tracked(line(t_in(i)), v0[i:i,:]; kw...)
      @test vi == v[i:i,:] && qi == q[i:i,:]
      steps_i = [s for (j, s) in steps if j == i]
      @test length(steps_i) == length(si) && all(s == s1 for (s, (_, s1)) in zip(steps_i, si))
    end
  end
end

@testset "Slow reference momentum ramp" begin
  # A linear ramp of the reference momentum through drifts: a particle with pz = 0 keeps its
  # momentum, so after the line pz = p_start/p_end - 1 with the reference momenta the Bunch stores.
  # Steps below the tolerance of an approximate comparison (1.5e-8 per element, 3.4e-4 with a
  # Float32 reference) were lost, and the Float32 per-particle ramp ended at an unrounded reference
  e = Species("electron")
  R = Beamlines.pc_to_R(e, 18e9)
  bg(p) = Beamlines.R_to_beta_gamma(e, p)
  for T in (Float64, Float32), upd in (false, true), (n, a) in ((1000, 1.0), (1000, 10.0), (10, 1.0))
    bl = Beamline([LatElement(L=1000.0/n, tracking_method=DriftKick()) for i in 1:n];
                  p_over_q_ref=R*(1 + a*Time()), species_ref=e)
    b = Bunch(zeros(T, 1, 6))
    track!(b, bl; notify=false, ramp_update_each_particle=upd)
    expected = bg(T(R))/bg(b.p_over_q_ref) - 1
    # Float64 to round-off. Float32 below its precision: the per-particle ramp evaluates p(t) in
    # Float32 (2.3e-8 here, independent of the number of elements)
    if T == Float64
      @test b.coords.v[1,6] ≈ expected rtol=1e-9
    else
      @test abs(b.coords.v[1,6] - expected) < 5e-8
    end
  end
end

@testset "Float32 coordinates, Float64 reference time" begin
  # The reference time and s of a Bunch are Float64 by default also for Float32 coordinates: they
  # are the sums of the Float64 time steps of the elements, bitwise those of a Float64 Bunch, and the
  # error of the time of a time dependent strength does not grow with the turns (the kernels get the
  # time rounded to Float32). 1000 turns of a 1000 m ring with a 1 urad AC kick at 100 kHz: px off
  # by 1.6e-10 (of 3.6e-7). With a Float32 reference time (t_ref=0f0, the default before Dec 2026)
  # the time is 4.1e-8 s off and px 1.5e-8
  e = Species("electron")
  R = Beamlines.pc_to_R(e, 18e9)
  ext = Base.get_extension(BeamTracking, :BeamTrackingBeamlinesExt)
  ring = Beamline([Drift(L=1000.0), Multipole(L=0.0, Kn0L=1e-6*sin(2pi*1e5*Time()))];
                  p_over_q_ref=R, species_ref=e)
  b64 = Bunch(zeros(1, 6); species=e, p_over_q_ref=R)
  b32 = Bunch(zeros(Float32, 1, 6); species=e, p_over_q_ref=Float32(R))
  @test b32.t_ref isa Float64 && b32.s isa Float64
  @test Bunch(v=zeros(Float32, 1, 6)).t_ref isa Float64
  for b in (b64, b32)
    track!(b, ext.prepare(b, ring; notify=false); n_turns=1000)
  end
  @test b32.t_ref == b64.t_ref && b32.s == b64.s
  @test abs(b32.coords.v[1,2] - b64.coords.v[1,2]) < 1e-9
  @test abs(b64.coords.v[1,2]) > 1e-7 # the kicks do something
  # Not prepared
  b64 = Bunch(zeros(1, 6); species=e, p_over_q_ref=R)
  b32 = Bunch(zeros(Float32, 1, 6); species=e, p_over_q_ref=Float32(R))
  for b in (b64, b32), turn in 1:3
    track!(b, ring; notify=false)
  end
  @test b32.t_ref == b64.t_ref && b32.s == b64.s
end

@testset "BatchParam in a time-dependent parameter" begin
  # An AC kicker with a different frequency for each particle: particle i sees element i of the
  # batch (wrapping around, as for other BatchParams), exactly as if it were tracked alone with that
  # frequency (bitwise without explicit SIMD; the SIMD lanes evaluate sin in vector form, which
  # rounds differently)
  e = Species("electron")
  N = 37 # 64-byte lanes and a remainder
  f = collect(range(1e6, 3e6, length=N))
  t = Time()
  line(Ks0) = (k = VKicker(L=0.5, Ks0=Ks0);
    Beamline([Drift(L=1.0), k, Quadrupole(L=0.5, Kn1=0.3), k, Drift(L=2.0)];
             species_ref=e, E_ref=18e9))
  v0 = 1e-4 .* [sin(i + 3j) for i in 1:N, j in 1:6]
  function run(T, bl, v; kw...)
    b = Bunch(v=T.(v), species=e, p_over_q_ref=bl.p_over_q_ref)
    for _ in 1:3; track!(b, bl; kw...); end
    return b.coords.v
  end
  for T in (Float64, Float32)
    bl = line(1e-4*sin(2pi*BatchParam(f)*t + 0.3))
    alone = reduce(vcat, [run(T, line(1e-4*sin(2pi*f[i]*t + 0.3)), v0[i:i, :]) for i in 1:N])
    @test run(T, bl, v0; use_explicit_SIMD=false) == alone
    @test maximum(abs.(run(T, bl, v0) .- alone)) < 100*eps(T)*1e-3
    # negative control: the frequencies in reverse order
    reversed = reduce(vcat, [run(T, line(1e-4*sin(2pi*f[N+1-i]*t + 0.3)), v0[i:i, :]) for i in 1:N])
    @test maximum(abs.(reversed .- alone)) > 1e-5
  end
  # A shorter batch wraps around: particle i sees element mod1(i, 10)
  bl = line(1e-4*sin(2pi*BatchParam(f[1:10])*t + 0.3))
  alone = reduce(vcat, [run(Float64, line(1e-4*sin(2pi*f[mod1(i, 10)]*t + 0.3)), v0[i:i, :])
                        for i in 1:N])
  @test run(Float64, bl, v0; use_explicit_SIMD=false) == alone
end

@testset "SolenoidKick without a solenoid, time dependent strengths" begin
  # SolenoidKick prepends a zero solenoid component when the element has none: with time
  # dependent or prepared strengths the zero is of another type than them. Tracked like the same
  # element with an explicit zero solenoid (the same inputs; Bsol for unnormalized strengths), and
  # unlike a small one (control)
  ext = Base.get_extension(BeamTracking, :BeamTrackingBeamlinesExt)
  t = Time()
  v0 = [1e-3 2e-4 -1e-3 1e-4 1e-3 1e-4; 2e-3 0 1e-3 0 -1e-3 -1e-4]
  q0 = [1.0 0 0 0; 0.8 0.6 0 0]
  function run(kw, ramp, each, prepared)
    bl = Beamline([Quadrupole(; L=0.4, tracking_method=SolenoidKick(), kw...), Drift(L=0.1)],
                  species_ref=Species("electron"), E_ref=5e9)
    ramp && (bl.E_ref = 5e9*(1 + 10*Time()))
    b = Bunch(copy(v0), copy(q0))
    if prepared
      track!(b, ext.prepare(b, bl; notify=false, ramp_update_each_particle=each))
    else
      track!(b, bl; notify=false, ramp_update_each_particle=each)
    end
    return b.coords.v, b.coords.q
  end
  for (kw, ramp, each, prepared) in (((; Kn1=0.2 + 1e4*t), false, false, false),
                                     ((; Kn1=0.2 + 1e4*t, Ks2=0.3*cos(1e5*t)), false, false, false),
                                     ((; Kn1=0.2, Ks2=0.3), true, true, false),
                                     ((; Bn1=1.0, Bs2=2.0), true, false, true),
                                     ((; Bn1=1.0, Bs2=2.0), true, true, true))
    sol = haskey(kw, :Bn1) ? :Bsol : :Ksol
    r = run(kw, ramp, each, prepared)
    @test isequal(r, run((; sol => 0.0, kw...), ramp, each, prepared))
    @test !isequal(r, run((; sol => 1e-3, kw...), ramp, each, prepared))
  end
end
