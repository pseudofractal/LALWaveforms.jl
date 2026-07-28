"""
    GWTimeSeries

Time-domain gravitational-wave strain data.

A `GWTimeSeries` stores the plus and cross polarisations,
``h_+`` and ``h_\\times``, sampled on a uniform time grid.

# Fields

- `h₊::AbstractVector{Real}`: Samples of the plus polarisation.
- `hₓ::AbstractVector{Real}`:Samples of the cross polarisation.
- `δt::Real`: Sampling interval in seconds.
- `epoch::GPSTime`: [`GPSTime`](@ref) of the first sample in seconds.
"""
struct GWTimeSeries{T <: Real, V <: AbstractVector{T}} <: AbstractTimeSeries
    h₊::V
    hₓ::V
    δt::T
    epoch::GPSTime
end
Base.show(io::IO, series::GWTimeSeries) = print(
    io,
    "GWTimeSeries {",
    "  h₊=$(series.h₊), ",
    "  hₓ=$(series.hₓ), ",
    "  δt=$(series.δt) s, ",
    "  epoch=$(series.epoch)",
    "}",
)

"""
    GWFrequencySeries
Frequency-domain gravitational-wave strain data.

A `GWFrequencySeries` stores the plus and cross polarisations,
``h̃_+`` and ``h̃_\\times``, sampled on a uniform frequency grid.

# Fields

- `h̃₊::AbstractVector{Complex}`: Samples of the plus polarisation.
- `h̃ₓ::AbstractVector{Complex}`: Samples of the cross polarisation.
- `δf::Real`: Frequency resolution in Hz.
- `epoch::GPSTime`: [`GPSTime`](@ref) of the first sample in seconds.
"""
struct GWFrequencySeries{T <: Complex, R <: Real, V <: AbstractVector{T}} <: AbstractFrequencySeries
    h̃₊::V
    h̃ₓ::V
    δf::R
    epoch::GPSTime
end
Base.show(io::IO, series::GWFrequencySeries) = print(
    io,
    "GWFrequencySeries {",
    "  h̃₊=$(series.h̃₊), ",
    "  h̃ₓ=$(series.h̃ₓ), ",
    "  δf=$(series.δf) Hz, ",
    "  epoch=$(series.epoch)",
    "}",
)

"""
    CBCSource{T}

Compact binary coalescence source parameters.

Stores the intrinsic and extrinsic parameters describing a compact binary
system. The type parameter ``T`` is promoted from the supplied arguments.

# Fields

- `m1::T`, `m2::T`: Component masses (``M_\\odot``).
- `distance::T`: Luminosity distance (pc).
- `inclination::T`: Inclination angle of the orbital plane (rad).
- `ϕref::T`: Reference orbital phase at `f_ref` (rad).
- `longAscNodes::T`: Longitude of the ascending node (rad).
- `S1x::T`, `S1y::T`, `S1z::T`: Dimensionless spin vector of object 1.
- `S2x::T`, `S2y::T`, `S2z::T`: Dimensionless spin vector of object 2.
- `eccentricity::T`: Orbital eccentricity at `f_ref`.
- `meanPerAno::T`: Mean anomaly at ``t = 0`` (rad), used when
  ``\\mathtt{eccentricity} > 0``.

# Keyword constructor

    CBCSource(m1, m2; distance=1Mpc, inclination=0, ϕref=0,
              longAscNodes=0, S1x=0, S1y=0, S1z=0,
              S2x=0, S2y=0, S2z=0, eccentricity=0, meanPerAno=0)

Returns a [`CBCSource`](@ref) with type ``T`` promoted from all arguments.
"""
struct CBCSource{T <: Real}
    m1::T; m2::T
    distance::T
    inclination::T; ϕref::T
    longAscNodes::T
    S1x::T; S1y::T; S1z::T
    S2x::T; S2y::T; S2z::T
    eccentricity::T; meanPerAno::T
end

function CBCSource(
        m1, m2; distance = 1.0e6 * 3.085677581491367e16,
        inclination = 0.0, ϕref = 0.0, longAscNodes = 0.0,
        S1x = 0.0, S1y = 0.0, S1z = 0.0, S2x = 0.0, S2y = 0.0, S2z = 0.0,
        eccentricity = 0.0, meanPerAno = 0.0
    )
    T = promote_type(
        typeof(m1), typeof(m2), typeof(distance),
        typeof(inclination), typeof(ϕref), typeof(longAscNodes),
        typeof(S1x), typeof(S1y), typeof(S1z),
        typeof(S2x), typeof(S2y), typeof(S2z),
        typeof(eccentricity), typeof(meanPerAno)
    )
    return CBCSource{T}(
        m1, m2, distance, inclination, ϕref, longAscNodes,
        S1x, S1y, S1z, S2x, S2y, S2z, eccentricity, meanPerAno
    )
end

"""
    AbstractWaveformGenerator

Abstract type for gravitational-waveform generators parameterised by an
[`Approximant`](@ref).

Concrete subtypes are [`WaveformGenerator`](@ref) (time-domain) and
[`FDWaveformGenerator`](@ref) (frequency-domain). They are callable:
``\\mathtt{gen}(\\mathtt{src})`` returns a [`GWTimeSeries`](@ref) or
[`GWFrequencySeries`](@ref).
"""
abstract type AbstractWaveformGenerator end

"""
    WaveformGenerator{T} <: AbstractWaveformGenerator

Time-domain waveform generator.

# Fields

- `approximant::Approximant`: Waveform approximant ([`Approximant`](@ref)).
- `δt::T`: Sampling interval (s).
- `f_min::T`: Starting frequency (Hz).
- `f_ref::T`: Reference frequency (Hz). Zero means the reference
  frequency is set internally.

# Keyword constructor

    WaveformGenerator(approximant; δt=1/16384, f_min=40.0, f_ref=0.0)

Returns a [`WaveformGenerator`](@ref) with type ``T`` promoted from the
keyword arguments. Calling ``\\mathtt{gen}(\\mathtt{src})`` on a
[`CBCSource`](@ref) dispatches to
[`generate_td_waveform`](@ref).
"""
struct WaveformGenerator{T <: Real} <: AbstractWaveformGenerator
    approximant::Approximant
    δt::T
    f_min::T
    f_ref::T
end

"""
    FDWaveformGenerator{T} <: AbstractWaveformGenerator

Frequency-domain waveform generator.

# Fields

- `approximant::Approximant`: Waveform approximant ([`Approximant`](@ref)).
- `δf::T`: Frequency resolution (Hz).
- `f_min::T`: Starting frequency (Hz).
- `f_max::T`: Maximum frequency (Hz). Zero means the maximum
  frequency is set internally.
- `f_ref::T`: Reference frequency (Hz). Zero means the reference
  frequency is set internally.

# Keyword constructor

    FDWaveformGenerator(approximant; δf=1/32, f_min=40.0, f_max=0.0, f_ref=0.0)

Returns an [`FDWaveformGenerator`](@ref) with type ``T`` promoted from the
keyword arguments. Calling ``\\mathtt{gen}(\\mathtt{src})`` on a
[`CBCSource`](@ref) dispatches to
[`generate_fd_waveform`](@ref).
"""
struct FDWaveformGenerator{T <: Real} <: AbstractWaveformGenerator
    approximant::Approximant
    δf::T
    f_min::T
    f_max::T
    f_ref::T
end

function WaveformGenerator(approximant::Approximant; δt = 1 / 16384, f_min = 40.0, f_ref = 0.0)
    T = promote_type(typeof(δt), typeof(f_min), typeof(f_ref))
    return WaveformGenerator{T}(approximant, T(δt), T(f_min), T(f_ref))
end

function FDWaveformGenerator(approximant::Approximant; δf = 1 / 32, f_min = 40.0, f_max = 0.0, f_ref = 0.0)
    T = promote_type(typeof(δf), typeof(f_min), typeof(f_max), typeof(f_ref))
    return FDWaveformGenerator{T}(approximant, T(δf), T(f_min), T(f_max), T(f_ref))
end

function (gen::WaveformGenerator)(src::CBCSource)
    return generate_td_waveform(
        gen.approximant, src.m1, src.m2;
        δt = Float64(gen.δt), f_min = Float64(gen.f_min), f_ref = Float64(gen.f_ref),
        distance = Float64(src.distance), inclination = Float64(src.inclination),
        ϕref = Float64(src.ϕref), longAscNodes = Float64(src.longAscNodes),
        S₁x = Float64(src.S1x), S₁y = Float64(src.S1y), S₁z = Float64(src.S1z),
        S₂x = Float64(src.S2x), S₂y = Float64(src.S2y), S₂z = Float64(src.S2z),
        eccentricity = Float64(src.eccentricity), meanPerAno = Float64(src.meanPerAno)
    )
end

function (gen::FDWaveformGenerator)(src::CBCSource)
    return generate_fd_waveform(
        gen.approximant, src.m1, src.m2;
        δf = Float64(gen.δf), f_min = Float64(gen.f_min), f_max = Float64(gen.f_max),
        f_ref = Float64(gen.f_ref),
        distance = Float64(src.distance), inclination = Float64(src.inclination),
        ϕref = Float64(src.ϕref), longAscNodes = Float64(src.longAscNodes),
        S₁x = Float64(src.S1x), S₁y = Float64(src.S1y), S₁z = Float64(src.S1z),
        S₂x = Float64(src.S2x), S₂y = Float64(src.S2y), S₂z = Float64(src.S2z),
        eccentricity = Float64(src.eccentricity), meanPerAno = Float64(src.meanPerAno)
    )
end
