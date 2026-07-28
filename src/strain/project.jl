"""
    project(detector, waveform, α, δ, ψ)

Project a gravitational-wave signal onto a detector.

Computes the strain measured by a [`Detector`](@ref) or a collection
 of detectors for a gravitational wave incident from the specified
 sky location and polarisation. The projection uses the detector
 antenna pattern functions evaluated at the Greenwich
 mean sidereal time corresponding to the waveform epoch.

This method is defined for both [`GWTimeSeries`](@ref) and
[`GWFrequencySeries`](@ref).

# Arguments

- `detector::Detector` or `detectors`: [`Detector`](@ref) or collection of detectors receiving the signal.
- `waveform`: Gravitational-wave plus and cross polarisations stored as a [`GWTimeSeries`](@ref) or [`GWFrequencySeries`](@ref).
- `α::Real`: Right ascension of the source (rad).
- `δ::Real`: Declination of the source (rad).
- `ψ::Real`: Polarization angle (rad).

# Returns

Returns a detector strain with the same sampling as the input waveform.
Time-domain waveforms return a [`DetectorStrain`](@ref), while
frequency-domain waveforms return a
[`DetectorFrequencyStrain`](@ref).
"""
function project(detector::Detector, waveform::GWTimeSeries, α::Real, δ::Real, ψ::Real)
    θ = greenwich_sidereal_time(waveform.epoch)
    F₊, Fₓ = antenna_response(detector, α, δ, ψ, θ)
    h = similar(waveform.h₊)
    @. h = F₊ * waveform.h₊ + Fₓ * waveform.hₓ
    return DetectorStrain(h, waveform.δt, waveform.epoch, detector)
end

function project(detector::Detector, waveform::GWFrequencySeries, α::Real, δ::Real, ψ::Real)
    θ = greenwich_sidereal_time(waveform.epoch)
    F₊, Fₓ = antenna_response(detector, α, δ, ψ, θ)
    h̃ = similar(waveform.h̃₊)
    @. h̃ = F₊ * waveform.h̃₊ + Fₓ * waveform.h̃ₓ
    return DetectorFrequencyStrain(h̃, waveform.δf, waveform.epoch, detector)
end

project(detectors::DetectorCollection, waveform::GWTimeSeries, α::Real, δ::Real, ψ::Real) =
    map(det -> project(det, waveform, α, δ, ψ), detectors)
project(detectors::DetectorCollection, waveform::GWFrequencySeries, α::Real, δ::Real, ψ::Real) =
    map(det -> project(det, waveform, α, δ, ψ), detectors)

"""
    inject(signal, noise)

Add a gravitational-wave signal to a noise realisation.

Superimposes two detector strains, or injects a signal into a noise
background described by [`NoiseTimeSeries`](@ref).

# Arguments

- `signal::DetectorStrain`: Gravitational-wave signal
  ([`DetectorStrain`](@ref)).
- `noise::DetectorStrain or NoiseTimeSeries`: Noise realisation, either as
  a [`DetectorStrain`](@ref) or a [`NoiseTimeSeries`](@ref) sampled at the
  same rate.

# Returns

A [`DetectorStrain`](@ref) containing ``\\mathtt{signal} + \\mathtt{noise}``.
"""
inject(a::DetectorStrain, b::DetectorStrain) = DetectorStrain(a.h .+ b.h, a.δt, a.epoch, a.detector)
inject(a::DetectorStrain, b::NoiseTimeSeries) = DetectorStrain(a.h .+ b.n, a.δt, a.epoch, a.detector)

"""
    simulate(detector, generator, source, α, δ, ψ, psd)

Simulate a complete gravitational-wave observation.

Chains waveform generation, detector projection, and additive Gaussian
noise injection in a single call.

# Arguments

- `detector::Detector or DetectorCollection`: Receiving detector(s)
  ([`Detector`](@ref) or [`DetectorCollection`](@ref)).
- `generator`: Waveform generator (e.g. [`WaveformGenerator`](@ref)
  or [`FDWaveformGenerator`](@ref)).
- `src::CBCSource`: Compact binary source parameters
  ([`CBCSource`](@ref)).
- `α::Real`: Right ascension of the source (rad).
- `δ::Real`: Declination of the source (rad).
- `ψ::Real`: Polarisation angle (rad).
- `psd::AbstractPSD`: One-sided strain noise power spectral density
  ([`AbstractPSD`](@ref)).

# Returns

A [`DetectorStrain`](@ref) containing the simulated observation.
"""
function simulate(detector::Detector, gen::WaveformGenerator, src::CBCSource, α::Real, δ::Real, ψ::Real, psd::AbstractPSD)
    wf = gen(src)
    strain = project(detector, wf, α, δ, ψ)
    n = length(strain.h)
    noise_data = noise(GaussianNoise(psd), n, strain.δt; epoch = strain.epoch)
    return inject(strain, noise_data)
end
