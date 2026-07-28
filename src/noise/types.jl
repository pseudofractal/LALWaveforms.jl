"""
    AbstractNoiseModel

Abstract supertype for detector noise models.

Subtypes of `AbstractNoiseModel` describe the statistical properties of
detector noise and may be used to generate noise realizations or apply
noise-related transformations.
"""
abstract type AbstractNoiseModel end

"""
    GaussianNoise

Stationary Gaussian detector noise characterized by a one-sided strain
noise power spectral density.

A `GaussianNoise` model represents zero-mean stationary Gaussian noise
whose frequency-domain power is described by the supplied
[`AbstractPSD`](@ref).

# Fields

- `psd::AbstractPSD`: One-sided strain noise power spectral density.
"""
struct GaussianNoise{P <: AbstractPSD} <: AbstractNoiseModel
    psd::P
end

"""
    NoiseTimeSeries

Time-domain detector noise.

A `NoiseTimeSeries` represents a realization of detector noise sampled
uniformly in time.

# Fields

- `n::AbstractVector{Real}`: Noise samples.
- `δt::Real`: Sampling interval.
- `epoch::GPSTime`: [`GPSTime`](@ref) of the first sample.
"""
struct NoiseTimeSeries{T <: Real, V <: AbstractVector{T}} <: AbstractTimeSeries
    n::V
    δt::T
    epoch::GPSTime
end
