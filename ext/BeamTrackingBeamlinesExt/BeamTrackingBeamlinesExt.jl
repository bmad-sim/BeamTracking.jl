module BeamTrackingBeamlinesExt
using Beamlines, BeamTracking, GTPSA, StaticArrays, KernelAbstractions, AtomicAndPhysicalConstants, LinearAlgebra
using Beamlines: isactive, deval, R_to_E, R_to_beta_gamma, R_to_pc, R_to_v, E_to_R, E_to_v, LatElement, AbstractSymplectic
using BeamTracking: beta_gamma_to_v, make_kernel_call, KernelChain, push, TimeDependentParam, RefState, 
                    launch!, rot_quaternion, inv_rot_quaternion, atan2, exact_wedge!,
                    mean_and_cov, ibs_integrals, push_transforms_in, push_transforms_out, @set
                    
import BeamTracking: track!
# CSR (copied from CSR.jl 6c73ad8): the types are in BeamTracking (src/csr/types.jl), the
# computation here, so that it can use Beamlines.scalarize
import BeamTracking: CSRElementInfo, CSRGeometry, CSRSegments, CSRBins,
                     CSRSettings
import Atomix
using QuadGK: quadgk, gauss

function track!( 
  bunch::Bunch, 
  ele::LatElement;
  scalar_params::Bool=false,
  ramp_particle_energy_without_rf::Bool=false,
  ramp_update_each_particle::Bool=false,
  rf_on::Bool=true,
  context=(haskey(getfield(ele, :pdict), BeamlineParams) ? ele.beamline.context : Beamlines.DEFAULT_CONTEXT),
  batch_start=1,
  notify::Bool=true,
  csr=nothing,
  kwargs...
)
  isnothing(csr) || error("CSRSettings: CSR needs the whole Beamline: " *
                          "use track!(bunch, bl; csr)")
  if haskey(getfield(ele, :pdict), BeamlineParams)
    bl = ele.beamline
    ref = resolve_reference!(bunch, Beamlines.trygetproperty(bl, :species_ref), Beamlines.trygetproperty(bl, :p_over_q_ref), notify)
  else
    # Standalone element: everything from the Bunch
    ref = resolve_reference!(bunch, nothing, nothing, notify)
  end
  # The Bunch species differing from the reference species is static for the whole track! call
  shift_time = bunch.species != ref.species_ref
  @noinline _track!(bunch, ele, context, ref, scalar_params, Val(ramp_particle_energy_without_rf), Val(ramp_update_each_particle), Val(shift_time), rf_on, batch_start, bunch, nothing; kwargs...)
  BeamTracking.synchronize_launches(bunch.coords; kwargs...)
  return bunch
end


function track!(
  bunch::Bunch, 
  bl::Beamline; 
  scalar_params::Bool=false,
  ramp_particle_energy_without_rf::Bool=false,
  ramp_update_each_particle::Bool=false,
  rf_on::Bool=true,
  batch_start=1,
  notify::Bool=true,
  csr=nothing,
  kwargs...
)
  if length(bl.line) == 0
    return bunch
  end
  # Resolved once for the whole Beamline
  ref = resolve_reference!(bunch, Beamlines.trygetproperty(bl, :species_ref), Beamlines.trygetproperty(bl, :p_over_q_ref), notify)
  context = bl.context
  # CSR (csr::CSRSettings): survey, centroid orbit and geometry, once
  # per call (csr/setup.jl)
  st = isnothing(csr) ? nothing :
    csr_setup(csr, bunch, bl; scalar_params,
              ramp_particle_energy_without_rf,
              ramp_update_each_particle, rf_on, batch_start,
              kwargs...)
  # These are static for the whole track! call, so the Vals are built once here and not per element
  shift_time = bunch.species != ref.species_ref
  v_ramp_particle_energy_without_rf = Val(ramp_particle_energy_without_rf)
  v_ramp_update_each_particle = Val(ramp_update_each_particle)
  v_shift_time = Val(shift_time)

  # The position of the Bunch starts at the beginning of the Beamline
  bunch.s = zero(bunch.s)
  bunch.step = 0
  # (Two loops: the iteration of enumerate allocates per element, 48
  # bytes more than that of bl.line)
  if isnothing(st)
    for ele in bl.line
      @noinline _track!(bunch, ele, context, ref, scalar_params,
                        v_ramp_particle_energy_without_rf,
                        v_ramp_update_each_particle, v_shift_time, rf_on,
                        batch_start, bunch, nothing; kwargs...)
    end
  else
    for (ix, ele) in enumerate(bl.line)
      @noinline _track!(bunch, ele, context, ref, scalar_params,
                        v_ramp_particle_energy_without_rf,
                        v_ramp_update_each_particle, v_shift_time, rf_on,
                        batch_start, bunch, (st, ix); kwargs...)
    end
  end
  BeamTracking.synchronize_launches(bunch.coords; kwargs...)

  return bunch
end

include("utils_bl.jl")
include("prepared_bl.jl")
include("unpack_bl.jl")
include("general_bl.jl")
include("csr_bl.jl")
include("symplectic_bl.jl")
include("driftkick_bl.jl")
include("matrixkick_bl.jl")
include("solenoidkick_bl.jl")
include("bendkick_bl.jl")
include("implicit_bl.jl")
include("exact_bl.jl")
include("rk4_bl.jl")
include("sagancavity_bl.jl")

include("csr/utils/math.jl")
include("csr/utils/backend.jl")
include("csr/utils/spline.jl")
include("csr/utils/floor.jl")
include("csr/utils/chord_coordinates.jl")
include("csr/utils/root_finding.jl")
include("csr/utils/image_layers.jl")
include("csr/utils/kick_setup.jl")
include("csr/geometry.jl")
include("csr/binning.jl")
include("csr/tables.jl")
include("csr/kick.jl")
include("csr/setup.jl")
include("csr/kernels/binning.jl")
include("csr/kernels/source_point.jl")
include("csr/kernels/wake.jl")
include("csr/kernels/image_charges.jl")
include("csr/kernels/convolve.jl")
include("csr/kernels/kick.jl")

end