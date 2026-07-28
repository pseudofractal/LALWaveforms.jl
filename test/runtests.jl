include("common.jl")

@testset "LALWaveforms.jl" begin
    include("waveforms.jl")
    include("detectors.jl")
    include("pipeline.jl")
    include("psd.jl")
    include("strain.jl")
    include("noise.jl")
    include("time_utils.jl")
end
