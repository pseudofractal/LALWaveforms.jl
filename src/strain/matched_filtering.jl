"""
    matched_filter(data, template, psd)

Compute the matched-filter signal-to-noise ratio (SNR) time series.

The matched filter computes the signal-to-noise ratio as a function of
time by correlating the detector data with a template weighted by the
inverse of the detector noise power spectral density. In the frequency
domain, the matched-filter output is

```math
z(t) = 4\\mathcal{F}^{-1}
\\left[
\\frac{\\tilde{d}^*(f)\\tilde{h}(f)}{S_n(f)}
\\right]
```

where ``\\tilde{d}(f)`` and ``\\tilde{h}(f)`` are the Fourier transforms of
the detector data and template, respectively, and ``S_n(f)`` is the
one-sided strain noise power spectral density. The returned signal-to-noise
ratio is obtained by normalizing the matched-filter output by the
noise-weighted norm of the template,

```math
\\rho(t) = \\frac{z(t)}{\\sqrt{(h|h)}}
```

# Arguments

- `data::DetectorFrequencyStrain or DetectorStrain`: Detector data ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `template::DetectorFrequencyStrain or DetectorStrain`: Template detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density ([`AbstractPSD`](@ref)).

# Returns

Returns an [`SNRTimeSeries`](@ref) containing the matched-filter
signal-to-noise ratio as a function of time.
"""
function matched_filter(
        data::DetectorFrequencyStrain,
        template::DetectorFrequencyStrain,
        psd::AbstractPSD,
    )
    data.δf == template.δf || throw(ArgumentError("Frequency resolutions must match."))

    length(data.h̃) == length(template.h̃) ||
        throw(ArgumentError("Frequency series must have the same length."))

    data.detector == template.detector ||
        throw(ArgumentError("Detector strains must come from the same detector."))

    f = (0:(length(data.h̃) - 1)) .* data.δf
    Sₙ = psd.(max.(f, minimum_frequency(psd)))

    z = 4 .* ifft(conj.(data.h̃) .* template.h̃ ./ Sₙ)
    ρ = real.(z) ./ norm(template, psd)

    return SNRTimeSeries(ρ, inv(length(ρ) * data.δf), data.epoch, data.detector)
end

matched_filter(data::DetectorStrain, template::DetectorStrain, psd::AbstractPSD) =
    matched_filter(fft(data), fft(template), psd)

matched_filter(data::DetectorStrain, template::DetectorFrequencyStrain, psd::AbstractPSD) =
    matched_filter(fft(data), template, psd)

matched_filter(data::DetectorFrequencyStrain, template::DetectorStrain, psd::AbstractPSD) =
    matched_filter(data, fft(template), psd)


"""
    peak_snr(snr)

Return the peak matched-filter signal-to-noise ratio.

# Arguments

- `snr::SNRTimeSeries`: Matched-filter signal-to-noise ratio time series ([`SNRTimeSeries`](@ref)).

# Returns

Returns the maximum signal-to-noise ratio in the time series.
"""
peak_snr(snr::SNRTimeSeries) = maximum(snr)

"""
    coalescence_time(snr)

Return the estimated coalescence time of a matched-filter signal.

The coalescence time is estimated as the time corresponding to the peak
of the matched-filter signal-to-noise ratio.

# Arguments

- `snr::SNRTimeSeries`: Matched-filter signal-to-noise ratio time series ([`SNRTimeSeries`](@ref)).

# Returns

Returns the estimated coalescence time as a [`GPSTime`](@ref).
"""
coalescence_time(snr::SNRTimeSeries) = snr.epoch + Duration(round(Int64, (argmax(snr) - 1) * snr.δt * 1_000_000_000))
