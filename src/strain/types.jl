"""
    DetectorStrain

Time-domain gravitational-wave strain measured by a detector.

A `DetectorStrain` represents the response of a single gravitational-wave
detector to an incident gravitational wave. The strain is obtained by
projecting the plus and cross polarisations of a
[`GWTimeSeries`](@ref) onto the detector tensor using the detector's
antenna response.

The stored strain is dimensionless and sampled uniformly in time.

# Fields

- `h::AbstractVector{Real}`: Measured detector strain.
- `δt::Real`: Sampling interval.
- `epoch::GPSTime`: [`GPSTime`](@ref) of the first sample.
- `detector::Detector`: [`Detector`](@ref) at which the strain was evaluated.
"""
struct DetectorStrain{T <: Real, V <: AbstractVector{T}, D <: Detector} <: AbstractTimeSeries
    h::V
    δt::T
    epoch::GPSTime
    detector::D
end

"""
    DetectorFrequencyStrain

Frequency-domain gravitational-wave strain measured by a detector.

A `DetectorFrequencyStrain` represents the response of a single
gravitational-wave detector to an incident gravitational wave in the
frequency domain. The strain is obtained by projecting the plus and
cross polarisations of a [`GWFrequencySeries`](@ref) onto the detector
tensor using the detector's antenna response.

The stored strain is dimensionless and sampled on a uniform frequency
grid.

# Fields

- `h̃::AbstractVector{Complex}`: Measured detector strain.
- `δf::Real`: Frequency resolution.
- `epoch::GPSTime`: [`GPSTime`](@ref) of the first sample.
- `detector::Detector`: [`Detector`](@ref) at which the strain was evaluated.
"""
struct DetectorFrequencyStrain{T <: Complex, V <: AbstractVector{T}, R <: Real, D <: Detector} <:
    AbstractFrequencySeries
    h̃::V
    δf::R
    epoch::GPSTime
    detector::D
end


"""
    SNRTimeSeries

Time series of matched-filter signal-to-noise ratio (SNR).

An `SNRTimeSeries` represents the matched-filter signal-to-noise ratio
evaluated as a function of time for a single gravitational-wave detector.
Each sample corresponds to the SNR obtained by correlating the detector
strain with a template at the corresponding time offset.

# Fields

- `ρ::AbstractVector{Real}`: Matched-filter signal-to-noise ratio.
- `δt::Real`: Sampling interval.
- `epoch::GPSTime`: [`GPSTime`](@ref) of the first sample.
- `detector::Detector`: [`Detector`](@ref) at which the SNR was evaluated.
  """
struct SNRTimeSeries{T <: Real, V <: AbstractVector{T}, D <: Detector} <: AbstractTimeSeries
    ρ::V
    δt::T
    epoch::GPSTime
    detector::D
end

Base.length(s::SNRTimeSeries) = length(s.ρ)
Base.getindex(s::SNRTimeSeries, i) = s.ρ[i]
Base.iterate(s::SNRTimeSeries, state...) = iterate(s.ρ, state...)
Base.eltype(::Type{<:SNRTimeSeries{T, V}}) where {T, V} = eltype(V)
Base.maximum(s::SNRTimeSeries) = maximum(s.ρ)
Base.argmax(s::SNRTimeSeries) = argmax(s.ρ)


"""
    QPlane

Time-frequency representation of a detector strain computed via the
Q-transform.

A `QPlane` stores the energy spectrogram and the corresponding time
and frequency grids. It subtypes `AbstractMatrix` so standard plotting
and matrix operations work directly.

# Fields

- `energy::AbstractMatrix{Real}`: Time-frequency energy matrix (time × frequency).
- `time::Vector{Float64}`: Time bin centres relative to `epoch` (s).
- `frequency::Vector{Float64}`: Frequency bin centres (Hz).
- `Q::Int`: Quality factor of the transform.
- `sd::Int`: Number of wavelet standard deviations.
- `δt::Real`: Original sampling interval (s).
- `epoch::GPSTime`: [`GPSTime`](@ref) of the first sample.
- `detector::Detector`: [`Detector`](@ref) at which the strain was measured.
"""
struct QPlane{
        T <: Real,
        M <: AbstractMatrix{T},
        Vf <: AbstractVector{Float64},
        D <: Detector,
    } <: AbstractMatrix{T}
    energy::M
    time::Vf
    frequency::Vf
    Q::Int
    sd::Int
    δt::Float64
    epoch::GPSTime
    detector::D
end

Base.size(q::QPlane) = size(q.energy)
Base.getindex(q::QPlane, i::Int) = q.energy[i]
Base.getindex(q::QPlane, i::Int, j::Int) = q.energy[i, j]
Base.setindex!(q::QPlane, v, i::Int) = setindex!(q.energy, v, i)
Base.setindex!(q::QPlane, v, i::Int, j::Int) = setindex!(q.energy, v, i, j)
Base.eltype(::Type{<:QPlane{T}}) where {T} = T
