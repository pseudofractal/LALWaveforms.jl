const TD_APPROXIMANTS = [
    (TaylorT4, lalsim.TaylorT4),
    (IMRPhenomD, lalsim.IMRPhenomD),
    (SEOBNRv4, lalsim.SEOBNRv4),
    (IMRPhenomPv2, lalsim.IMRPhenomPv2),
    (IMRPhenomXAS, lalsim.IMRPhenomXAS),
]

const FD_APPROXIMANTS = [
    (IMRPhenomD, lalsim.IMRPhenomD),
    (IMRPhenomPv2, lalsim.IMRPhenomPv2),
    (IMRPhenomXAS, lalsim.IMRPhenomXAS),
]

function python_td_waveform(
        m1,
        m2,
        approximant;
        S₁x = 0.0,
        S₁y = 0.0,
        S₁z = 0.0,
        S₂x = 0.0,
        S₂y = 0.0,
        S₂z = 0.0,
    )
    hp, hc = lalsim.SimInspiralChooseTDWaveform(
        m1,
        m2,
        S₁x,
        S₁y,
        S₁z,
        S₂x,
        S₂y,
        S₂z,
        1.0e6 * PC_SI,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        1 / 16384,
        40.0,
        0.0,
        lal.CreateDict(),
        approximant,
    )
    return (
        h₊ = pyconvert(Vector{Float64}, hp.data.data),
        hₓ = pyconvert(Vector{Float64}, hc.data.data),
        δt = pyconvert(Float64, hp.deltaT),
        epoch = pyconvert(Float64, hp.epoch.gpsSeconds) +
            1.0e-9 * pyconvert(Float64, hp.epoch.gpsNanoSeconds),
    )
end

function python_fd_waveform(
        m1,
        m2,
        approximant;
        S₁x = 0.0,
        S₁y = 0.0,
        S₁z = 0.0,
        S₂x = 0.0,
        S₂y = 0.0,
        S₂z = 0.0,
    )
    hp, hc = lalsim.SimInspiralChooseFDWaveform(
        m1,
        m2,
        S₁x,
        S₁y,
        S₁z,
        S₂x,
        S₂y,
        S₂z,
        1.0e6 * PC_SI,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        1 / 16384,
        40.0,
        0.0,
        0.0,
        lal.CreateDict(),
        approximant,
    )
    return (
        h̃₊ = pyconvert(Vector{ComplexF64}, hp.data.data),
        h̃ₓ = pyconvert(Vector{ComplexF64}, hc.data.data),
        δf = pyconvert(Float64, hp.deltaF),
        epoch = pyconvert(Float64, hp.epoch.gpsSeconds) +
            1.0e-9 * pyconvert(Float64, hp.epoch.gpsNanoSeconds),
    )
end

function compare_td_waveform(
        jl_approximant,
        py_approximant;
        S₁x = 0.0,
        S₁y = 0.0,
        S₁z = 0.0,
        S₂x = 0.0,
        S₂y = 0.0,
        S₂z = 0.0,
    )
    m1 = 30 * MSUN
    m2 = 30 * MSUN

    jl = generate_td_waveform(jl_approximant, m1, m2; S₁x, S₁y, S₁z, S₂x, S₂y, S₂z)
    py = python_td_waveform(m1, m2, py_approximant; S₁x, S₁y, S₁z, S₂x, S₂y, S₂z)

    @test jl.δt ≈ py.δt atol = 1.0e-15
    @test jl.epoch ≈ py.epoch atol = 1.0e-8
    @test jl.h₊ ≈ py.h₊ rtol = 1.0e-12 atol = 1.0e-15
    return @test jl.hₓ ≈ py.hₓ rtol = 1.0e-12 atol = 1.0e-15
end

function compare_fd_waveform(
        jl_approximant,
        py_approximant;
        S₁x = 0.0,
        S₁y = 0.0,
        S₁z = 0.0,
        S₂x = 0.0,
        S₂y = 0.0,
        S₂z = 0.0,
    )
    m1 = 30 * MSUN
    m2 = 30 * MSUN

    jl = generate_fd_waveform(jl_approximant, m1, m2; S₁x, S₁y, S₁z, S₂x, S₂y, S₂z)
    py = python_fd_waveform(m1, m2, py_approximant; S₁x, S₁y, S₁z, S₂x, S₂y, S₂z)

    @test jl.δf ≈ py.δf atol = 1.0e-15
    @test jl.epoch ≈ py.epoch atol = 1.0e-8
    @test jl.h̃₊ ≈ py.h̃₊ rtol = 1.0e-12 atol = 1.0e-15
    return @test jl.h̃ₓ ≈ py.h̃ₓ rtol = 1.0e-12 atol = 1.0e-15
end

@testset "CBCSource" begin
    src = CBCSource(30.0 * MSUN, 30.0 * MSUN)
    @test src.m1 ≈ 30.0 * MSUN
    @test src.m2 ≈ 30.0 * MSUN
    @test src.distance ≈ 1.0e6 * PC_SI
    @test src.eccentricity == 0.0
    @test src isa CBCSource

    src2 = CBCSource(30.0 * MSUN, 30.0 * MSUN; inclination = 0.5, eccentricity = 0.1)
    @test src2.inclination == 0.5
    @test src2.eccentricity == 0.1
end

@testset "WaveformGenerator" begin
    m1 = 30.0 * MSUN
    m2 = 30.0 * MSUN
    src = CBCSource(m1, m2)

    gen = WaveformGenerator(IMRPhenomD)
    @test gen.approximant == IMRPhenomD
    @test gen.δt ≈ 1 / 16384
    @test gen.f_min ≈ 40.0

    wf = gen(src)
    @test wf isa GWTimeSeries
    @test length(wf.h₊) > 0
    @test wf.δt ≈ 1 / 16384

    py = python_td_waveform(m1, m2, lalsim.IMRPhenomD)
    @test wf.h₊ ≈ py.h₊ rtol = 1.0e-12 atol = 1.0e-15
    @test wf.hₓ ≈ py.hₓ rtol = 1.0e-12 atol = 1.0e-15
    @test wf.δt ≈ py.δt atol = 1.0e-15
    @test wf.epoch ≈ py.epoch atol = 1.0e-8
end

@testset "FDWaveformGenerator" begin
    m1 = 30.0 * MSUN
    m2 = 30.0 * MSUN
    src = CBCSource(m1, m2)

    gen = FDWaveformGenerator(IMRPhenomD; δf = 1 / 16384)
    @test gen.approximant == IMRPhenomD
    @test gen.δf ≈ 1 / 16384
    @test gen.f_min ≈ 40.0

    wf = gen(src)
    @test wf isa GWFrequencySeries
    @test length(wf.h̃₊) > 0
    @test wf.δf ≈ 1 / 16384

    py = python_fd_waveform(m1, m2, lalsim.IMRPhenomD)
    @test wf.h̃₊ ≈ py.h̃₊ rtol = 1.0e-12 atol = 1.0e-15
    @test wf.h̃ₓ ≈ py.h̃ₓ rtol = 1.0e-12 atol = 1.0e-15
    @test wf.δf ≈ py.δf atol = 1.0e-15
    @test wf.epoch ≈ py.epoch atol = 1.0e-8
end

@testset "Waveforms" begin
    @testset "Time domain" begin
        @testset "Non-spinning" begin
            for (jl, py) in TD_APPROXIMANTS
                @testset "$jl" begin
                    compare_td_waveform(jl, py)
                end
            end
        end

        @testset "Spinning" begin
            compare_td_waveform(IMRPhenomPv2, lalsim.IMRPhenomPv2; S₁z = 0.5, S₂z = -0.3)
        end
    end

    @testset "Frequency domain" begin
        @testset "Non-spinning" begin
            for (jl, py) in FD_APPROXIMANTS
                @testset "$jl" begin
                    compare_fd_waveform(jl, py)
                end
            end
        end

        @testset "Spinning" begin
            compare_fd_waveform(IMRPhenomPv2, lalsim.IMRPhenomPv2; S₁z = 0.5, S₂z = -0.3)
        end
    end
end
