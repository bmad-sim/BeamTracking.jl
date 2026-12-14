# CSR (copied from CSR.jl 6c73ad8, test/). The computation is in the Beamlines extension: `CSR.x`
# in these tests is the extension's `x`.
using BeamTracking: CSRGeometry, CSRElementInfo, CSRBins
const CSR = Base.get_extension(BeamTracking, :BeamTrackingBeamlinesExt)
using .CSR: planar_survey, csr_bin_particles, csr_kick_coef, dspline_len,
            csr_kick_point

include("csr/utils.jl")

@testset "CSR" begin
  include("csr/geometry_test.jl")
  include("csr/binning_test.jl")
  include("csr/wake_test.jl")
  include("csr/kick_test.jl")
  include("csr/kernels_test.jl")
  include("csr/shielding_test.jl")
  include("csr/tps_collective_test.jl")
  include("csr/type_stability_test.jl")
  include("csr/input_checks_test.jl")
  include("csr/track_test.jl")
  include("csr/track_cases_test.jl")
  include("csr/track_edge_cases_test.jl")
  include("csr/wiggler_test.jl")
end
