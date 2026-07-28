import DSP: blackman, hamming, hanning, tukey

function _apply_window(strain::DetectorStrain, f::Function, args...)
    w = f(length(strain.h), args...)
    data = strain.h .* w
    return DetectorStrain(data, strain.δt, strain.epoch, strain.detector)
end

"""
    hann(strain)

Apply a Hann window to a detector strain time series.

Windowing tapers the beginning and end of the time series to reduce spectral
leakage in subsequent frequency-domain analyses, such as Fourier transforms
and power spectral density estimation.

The Hann window smoothly reduces the signal amplitude to zero at both ends of
the time series.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).

# Returns

Returns a new [`DetectorStrain`](@ref) containing the windowed strain.
"""
hann(strain::DetectorStrain) = _apply_window(strain, hanning)

"""
    hamming(strain)

Apply a Hamming window to a detector strain time series.

Windowing tapers the beginning and end of the time series to reduce spectral
leakage in subsequent frequency-domain analyses, such as Fourier transforms
and power spectral density estimation.

The Hamming window smoothly tapers the signal while preserving slightly more
amplitude near the ends than the Hann window.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).

# Returns

Returns a new [`DetectorStrain`](@ref) containing the windowed strain.
"""
hamming(strain::DetectorStrain) = _apply_window(strain, hamming)

"""
    blackman(strain)

Apply a Blackman window to a detector strain time series.

Windowing tapers the beginning and end of the time series to reduce spectral
leakage in subsequent frequency-domain analyses, such as Fourier transforms
and power spectral density estimation.

The Blackman window provides stronger suppression of spectral leakage than the
Hann or Hamming windows, at the expense of a wider main lobe in the frequency
domain.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).

# Returns

Returns a new [`DetectorStrain`](@ref) containing the windowed strain.
"""
blackman(strain::DetectorStrain) = _apply_window(strain, blackman)

"""
    tukey(strain; α = 0.5)

Apply a Tukey window to a detector strain time series.

Windowing tapers the beginning and end of the time series to reduce spectral
leakage in subsequent frequency-domain analyses, such as Fourier transforms
and power spectral density estimation.

The Tukey window combines a flat central region with cosine tapers at both
ends. The taper fraction is controlled by `α`, with `α = 0` corresponding to a
rectangular window and `α = 1` corresponding to a Hann window.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).
- `α = 0.5` (kwarg): Fraction of the window occupied by the cosine tapers.

# Returns

Returns a new [`DetectorStrain`](@ref) containing the windowed strain.
"""
tukey(strain::DetectorStrain; α::Real = 0.5) = _apply_window(strain, tukey, α)
