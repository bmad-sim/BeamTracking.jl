using Beamlines
using BeamTracking
using Test
using LinearAlgebra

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

# Pushes 4 equal particles with 4 batched parameters (val times each of factors)
# compares when particle is pushed through 4 different elements, for each keyword set of paths
function test_batch(
  batch_params,
  nonbatch_params=(;);
  v=nothing,
  q=nothing,
  extra_tests=(),
  factors=(-1, -0.5, 0.5, 1),
  paths=((; use_explicit_SIMD=true),),
)

  if isnothing(v)
    v = repeat((rand(1,6).-0.5)*1e-4, 4, 1) 
  end
  if isnothing(q)
    q = repeat(mapslices(normalize, rand(1,4), dims=2), 4, 1)
  end

  E_ref = 5e9
  species = Species("electron")

  ele_1 = LatElement()
  ele_2 = LatElement()
  ele_3 = LatElement()
  ele_4 = LatElement()
  ele_batch = LatElement()
  for (k,val) in pairs(batch_params)
    val_1, val_2, val_3, val_4 = factors .* val
    setproperty!(ele_1, k, val_1)
    setproperty!(ele_2, k, val_2)
    setproperty!(ele_3, k, val_3)
    setproperty!(ele_4, k, val_4)
    setproperty!(ele_batch, k, BatchParam([val_1, val_2, val_3, val_4]))
  end
  for (k,val) in pairs(nonbatch_params)
    setproperty!(ele_1, k, val)
    setproperty!(ele_2, k, val)
    setproperty!(ele_3, k, val)
    setproperty!(ele_4, k, val)
    setproperty!(ele_batch, k, val)
  end

  ele_1.tracking_method = default_tracking_method(ele_1)
  ele_2.tracking_method = default_tracking_method(ele_2)
  ele_3.tracking_method = default_tracking_method(ele_3)
  ele_4.tracking_method = default_tracking_method(ele_4)
  ele_batch.tracking_method = default_tracking_method(ele_batch)
  set_default_fringe!(ele_1)
  set_default_fringe!(ele_2)
  set_default_fringe!(ele_3)
  set_default_fringe!(ele_4)
  set_default_fringe!(ele_batch)

  bl_1 = Beamline([ele_1], E_ref=E_ref, species_ref=species)
  bl_2 = Beamline([ele_2], E_ref=E_ref, species_ref=species)
  bl_3 = Beamline([ele_3], E_ref=E_ref, species_ref=species)
  bl_4 = Beamline([ele_4], E_ref=E_ref, species_ref=species)
  bl_batch = Beamline([ele_batch], E_ref=E_ref, species_ref=species)

  b0_1 = Bunch(v[1,:]', q[1,:]'; p_over_q_ref=bl_1.p_over_q_ref, species=bl_1.species_ref)
  b0_2 = Bunch(v[1,:]', q[1,:]'; p_over_q_ref=bl_2.p_over_q_ref, species=bl_2.species_ref)
  b0_3 = Bunch(v[1,:]', q[1,:]'; p_over_q_ref=bl_3.p_over_q_ref, species=bl_3.species_ref)
  b0_4 = Bunch(v[1,:]', q[1,:]'; p_over_q_ref=bl_4.p_over_q_ref, species=bl_4.species_ref)

  track!(b0_1, bl_1)
  track!(b0_2, bl_2)
  track!(b0_3, bl_3)
  track!(b0_4, bl_4)

  # (batched lengths need a batched reference time)
  t_ref = haskey(batch_params, :L) ? BatchParam(zeros(4)) : 0.0
  for path in paths
    b0_batch = Bunch(copy(v), copy(q); p_over_q_ref=bl_batch.p_over_q_ref, species=bl_batch.species_ref, t_ref)

    # Ensure branchlessness of parameters with explicit SIMD
    track!(b0_batch, bl_batch; path...)

    @test b0_batch.coords.v[1,:]' ≈ b0_1.coords.v
    @test b0_batch.coords.v[2,:]' ≈ b0_2.coords.v
    @test b0_batch.coords.v[3,:]' ≈ b0_3.coords.v
    @test b0_batch.coords.v[4,:]' ≈ b0_4.coords.v

    @test b0_batch.coords.q[1,:]' ≈ b0_1.coords.q
    @test b0_batch.coords.q[2,:]' ≈ b0_2.coords.q
    @test b0_batch.coords.q[3,:]' ≈ b0_3.coords.q
    @test b0_batch.coords.q[4,:]' ≈ b0_4.coords.q
  end

  for extra_test in extra_tests
    @test extra_test(b0_plus, b0_minus, b0_time)
  end
end

@testset "Batch" begin
  # Test each of the splits: DKD, MKM, SKS, BKB
  # MKM:
  test_batch((;Kn1=0.36), (;L=0.5))
  test_batch((;Kn1=0.36, Ks2=-1.2, Kn12=105.), (;L=3.4))

  # SKS:
  test_batch((;Ksol=1.2), (;L=3.4)) 
  test_batch((;Ksol=0.23, Kn1=0.36, Ks2=-1.2, Kn12=105.), (;L=3.4))

  # DKD:
  test_batch((;Kn0=1e-2, Kn1=-2, Kn3=14), (;L=5.1))

  # SKS without a solenoid (a zero solenoid component is prepended):
  test_batch((;Kn1=0.36, Ks2=-1.2), (;tracking_method=SolenoidKick(), L=3.4))

  # BKB with batched face angles (a SIMD Vec in the kernel: always a face; a lane with e = 0
  # through the face and wedge equals the element without a face)
  test_batch((;Kn0=1e-4, e1=2e-2, e2=3e-2), (;L=1.4);
             paths=((; use_explicit_SIMD=true), (; use_KA=true, use_explicit_SIMD=false)))
  test_batch((;Kn0=1e-4, e1=2e-2, e2=3e-2), (;L=1.4); factors=(-1, 0, 0.5, 1))
  
  Kn1 = 0.36
  Ks2 = -1.2
  L = 3.4
  Kn12 = 105.
  Kn3 = 14
  Kn0 = 1e-2
  Ksol = -0.23
  test_batch((;Kn1=Kn1), (;L=L))
  test_batch((;Kn1=Kn1, Ks2=Ks2, Kn12=Kn12), (;L=L))

  # SKS:
  test_batch((;Ksol=Ksol), (;L=L))
  test_batch((;Ksol=Ksol, Kn1=Kn1, Ks2=Ks2, Kn12=Kn12), (;L=L))

  # DKD:
  test_batch((;Kn0=Kn0, Kn1=Kn1, Kn3=Kn3), (;L=L))

  # Now with different types of multipoles entered:
  test_batch((;Bn1=Kn1), (;L=0.5))
  test_batch((;Bn1L=Kn1, Ks2L=Ks2, Bn12=Kn12), (;L=L))

  # SKS:
  test_batch((;Bsol=Ksol), (;L=L))
  test_batch((;BsolL=Ksol), (;L=L))
  test_batch((;KsolL=Ksol, Bn1L=Kn1, Bs2=Ks2, Kn12L=Kn12), (;L=L))

  # DKD:
  test_batch((;Bn0L=Kn0, Kn1L=Kn1, Bn3=Kn3), (;L=L))
  test_batch((;Bn0L=Kn0, Kn1L=Kn1, Bn3=Kn3), (;L=L))
  test_batch((;Bn0L=Kn0, Kn1L=Kn1, Bn3=Kn3), (;L=0))
  test_batch((;Bn0L=Kn0, Kn1L=Kn1, Bn3=Kn3), (;L=0))

  # Batched lengths: each particle has its own steps and reference times. With explicit SIMD
  # these are Vecs in the kernels, and through KernelAbstractions (which compiles its CPU kernels
  # as for a GPU in KA 0.10) the RefState holding them is adapted to the device
  Lf = (0.5, 0.75, 1, 1.25)
  Lp = ((; use_explicit_SIMD=true), (; use_KA=true, use_explicit_SIMD=false))
  test_batch((;L=0.6), (;); factors=Lf, paths=Lp)                                  # drift
  test_batch((;L=0.6), (;tracking_method=Exact()); factors=Lf, paths=Lp)
  test_batch((;L=0.6), (;Kn1=0.36); factors=Lf, paths=Lp)                          # MKM
  test_batch((;L=0.6), (;Kn1=0.36, Ks2=-1.2, Kn12=105.); factors=Lf, paths=Lp)
  test_batch((;L=0.6), (;Ksol=0.23, Kn1=0.36, Ks2=-1.2); factors=Lf, paths=Lp)     # SKS
  test_batch((;L=0.6), (;Kn1=0.36, Ks2=-1.2, tracking_method=SolenoidKick()); factors=Lf,
             paths=Lp)
  test_batch((;L=0.6), (;Kn0=1e-2, Kn1=-2, Kn3=14); factors=Lf, paths=Lp)          # DKD
  test_batch((;L=0.6), (;g_ref=0.05, Kn0=0.05, Kn2=0.2, tracking_method=BendKick()); # BKB
             factors=Lf, paths=Lp)
  test_batch((;L=0.6), (;voltage=1e6, rf_frequency=5e8, Kn1=0.01,                  # RF
             tracking_method=SolenoidKick()); factors=Lf, paths=Lp)
  test_batch((;L=0.6), (;voltage=1e6, rf_frequency=5e8, tracking_method=DriftKick()); factors=Lf,
             paths=Lp)
  # misaligned, sliced, with radiation damping
  test_batch((;L=0.6), (;Kn1=0.36, Ks2=-1.2, x_offset=1e-4, tilt=0.1, n_slices=2,
             rad_damping=true); factors=Lf, paths=Lp)

  # A float is compared with a batch in the batch's precision (a Float64 constant can't be used
  # with a Float32 GPU batch); a Float64 batch exactly
  @test BatchParam(Float32[0.1, 0.1]) == 0.1 && 0.1 == BatchParam(Float32[0.1])
  @test !(BatchParam(Float32[0.1]) < 0.1) && BatchParam(Float32[0.1]) <= 0.1
  @test !(BatchParam([Float64(0.1f0)]) == 0.1) && BatchParam([0.1]) == 0.1
  # isapprox passes its keywords on to every lane
  @test isapprox(BatchParam([1.0, 1.1]), 1.05; atol=0.1) &&
        !isapprox(BatchParam([1.0, 2.0]), 1.05; atol=0.1)
  @test isapprox(1.05, BatchParam([1.0, 1.1]); atol=0.1)
  @test isapprox(BatchParam([1.0, 2.0]), BatchParam([1.05, 2.05]); atol=0.1) &&
        !isapprox(BatchParam([1.0, 2.0]), BatchParam([1.05, 2.05]))
  @test_throws "operation atan2" BeamTracking.atan2(BatchParam([1.0, 2.0]),
                                                    BatchParam([1.0, 2.0, 3.0]))

  # Subtracting a batch from scalar zero negates every lane:
  @test (0 - BatchParam([1.0, -2.0])).batch ≈ [-1.0, 2.0]

  # Test MapParams with batch:
  function map(v, q, p)
    x  = p[1]*v[1] + p[2]*v[2]
    px = p[3]*v[3] + p[4]*v[4]
    return ((x, px, v[3], v[4], v[5], v[6]), q)
  end

  ele_batch = LatElement(
    tracking_method=Exact(),
    transport_map=map, 
    transport_map_params=(
      BatchParam(Float64[1,2,3,4]), 
      BatchParam(Float64[5,6,7,8]), 
      BatchParam(Float64[9,10,11,12]),
      BatchParam(Float64[13,14,15,16])
    )
  )

  ele_1 = LatElement(
    tracking_method=Exact(),
    transport_map=map, 
    transport_map_params=(
      1.,
      5.,
      9.,
      13.,
    )
  )

  ele_2 = LatElement(
    tracking_method=Exact(),
    transport_map=map, 
    transport_map_params=(
      2.,
      6.,
      10.,
      14.,
    )
  )

  ele_3 = LatElement(
    tracking_method=Exact(),
    transport_map=map, 
    transport_map_params=(
      3.,
      7.,
      11.,
      15.,
    )
  )
  
  ele_4 = LatElement(
    tracking_method=Exact(),
    transport_map=map, 
    transport_map_params=(
      4.,
      8.,
      12.,
      16.,
    )
  )

  v = repeat((rand(1,6).-0.5)*1e-4, 4, 1) 
  E_ref = 5e9
  species = Species("electron")

  bl_1 = Beamline([ele_1], E_ref=E_ref, species_ref=species)
  bl_2 = Beamline([ele_2], E_ref=E_ref, species_ref=species)
  bl_3 = Beamline([ele_3], E_ref=E_ref, species_ref=species)
  bl_4 = Beamline([ele_4], E_ref=E_ref, species_ref=species)
  bl_batch = Beamline([ele_batch], E_ref=E_ref, species_ref=species)

  b0_1 = Bunch(v[1,:]', nothing; p_over_q_ref=bl_1.p_over_q_ref, species=bl_1.species_ref)
  b0_2 = Bunch(v[1,:]', nothing; p_over_q_ref=bl_2.p_over_q_ref, species=bl_2.species_ref)
  b0_3 = Bunch(v[1,:]', nothing; p_over_q_ref=bl_3.p_over_q_ref, species=bl_3.species_ref)
  b0_4 = Bunch(v[1,:]', nothing; p_over_q_ref=bl_4.p_over_q_ref, species=bl_4.species_ref)


  b0_batch = Bunch(copy(v), nothing; p_over_q_ref=bl_batch.p_over_q_ref, species=bl_batch.species_ref)

  track!(b0_1, bl_1)
  track!(b0_2, bl_2)
  track!(b0_3, bl_3)
  track!(b0_4, bl_4)

  # Ensure branchlessness of parameters with explicit SIMD
  use_explicit_SIMD=true
  track!(b0_batch, bl_batch; use_explicit_SIMD) 
  
  @test b0_batch.coords.v[1,:]' ≈ b0_1.coords.v
  @test b0_batch.coords.v[2,:]' ≈ b0_2.coords.v
  @test b0_batch.coords.v[3,:]' ≈ b0_3.coords.v
  @test b0_batch.coords.v[4,:]' ≈ b0_4.coords.v

  # Now check batch_start
  batch_start=3
  b01_batch = Bunch(circshift(v, (batch_start-1,0)), nothing; p_over_q_ref=bl_batch.p_over_q_ref, species=bl_batch.species_ref)
  track!(b01_batch, bl_batch; batch_start, use_explicit_SIMD) 
  @test b01_batch.coords.v[1,:]' ≈ b0_batch.coords.v[3,:]'
  @test b01_batch.coords.v[2,:]' ≈ b0_batch.coords.v[4,:]'
  @test b01_batch.coords.v[3,:]' ≈ b0_batch.coords.v[1,:]'
  @test b01_batch.coords.v[4,:]' ≈ b0_batch.coords.v[2,:]'

  # BatchParams of different lengths each wrap around on their own: particle i sees entry mod1(i, 2)
  # of one and mod1(i, 3) of the other, as when tracked alone through the element with those values
  kn1s, offs = [0.3, 0.36], [0.0, 1e-4, 2e-4]
  mixed(k, x) = Beamline([Quadrupole(L=0.4, Kn1=k, x_offset=x), Drift(L=0.5)];
                         species_ref=Species("electron"), E_ref=5e9)
  vw = repeat([1e-3 0 2e-4 0 0 1e-4], 6, 1)
  bw = Bunch(copy(vw); p_over_q_ref=mixed(0.3, 0.0).p_over_q_ref, species=Species("electron"))
  track!(bw, mixed(BatchParam(kn1s), BatchParam(offs)); use_explicit_SIMD=true)
  for i in 1:6
    bi = Bunch(vw[i:i, :]; p_over_q_ref=bw.p_over_q_ref, species=Species("electron"))
    track!(bi, mixed(kn1s[mod1(i, 2)], offs[mod1(i, 3)]))
    @test bw.coords.v[i, :]' ≈ bi.coords.v
  end

  #=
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

  test_batch(
    (;x2_limit=1), 
    (;aperture_shape = ApertureShape.Rectangular); 
    v=[0.5 0 0 0 0 0],
    ft=(v)->v*cos(2*Time()),
    extra_tests=(check_state,)
  )

  # now one where all particle should die
  test_batch(
    (;x2_limit=1), 
    (;aperture_shape = ApertureShape.Rectangular); 
    v=[0.5 0 0 0 0 0],
    ft=(v)->v*sin(2*Time()),
    extra_tests=((p,m,t)->check_state(p,m,t,BeamTracking.STATE_LOST_POS_X),)
  )

=#
#=
  # Test that batch evaluation works for structs
  # This tests batch_lower, beval, and static_batchcheck on structs with BatchParam fields
  @testset "Batch evaluation for structs" begin
    # Create a simple struct with flexible types - one BatchParam field, one constant
    struct TestStruct{T1,T2}
      x::T1
      y::T2
    end

    # Create test data
    batch_values_x = [1.0, 2.0, 3.0, 4.0]
    batch_x = BatchParam(batch_values_x)
    test_struct = TestStruct(batch_x, 5.0)
    
    # Test 1: batch_lower converts BatchParam to _LoweredBatchParam
    # constant field remains unchanged
    lowered = BeamTracking.batch_lower(test_struct)
    @test lowered.x isa BeamTracking._LoweredBatchParam
    @test lowered.y == 5.0
    @test length(lowered.x.batch) == 4
    
    # Test 2: static_batchcheck detects _LoweredBatchParam in lowered struct
    @test BeamTracking.static_batchcheck(lowered) == true
    
    # Test 3: beval evaluates struct per particle index
    for i in 1:4
      evaluated = BeamTracking.beval(lowered, i)
      @test evaluated isa TestStruct
      @test evaluated.x == batch_values_x[i]
      @test evaluated.y == 5.0
    end
    
    # Test 4: No batch params - static_batchcheck returns false
    test_struct_no_batch = TestStruct(1.0, 2.0)
    @test BeamTracking.static_batchcheck(test_struct_no_batch) == false

    # Test 5: batch_lower returns same object when no fields changed
    @test BeamTracking.batch_lower(test_struct_no_batch) === test_struct_no_batch
    
    # Test 5: Nested structs
    struct OuterStruct{T}
      inner::T
      scale::Float64
    end
    
    nested_struct = OuterStruct(test_struct, 2.0)
    lowered_nested = BeamTracking.batch_lower(nested_struct)
    @test lowered_nested.inner.x isa BeamTracking._LoweredBatchParam
    @test BeamTracking.static_batchcheck(lowered_nested) == true
    
    for i in 1:4
      evaluated = BeamTracking.beval(lowered_nested, i)
      @test evaluated isa OuterStruct
      @test evaluated.inner isa TestStruct
      @test evaluated.inner.x == batch_values_x[i]
      @test evaluated.inner.y == 5.0
      @test evaluated.scale == 2.0
    end
  end
  =#
end