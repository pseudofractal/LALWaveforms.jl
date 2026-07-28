import DSP: nextfastfft
import DSP.Periodograms: freq, periodogram, power, welch_pgram

"""
    SampledPSD(
        strain::DetectorStrain;
        method=:welch,
        segmentlength=length(strain.h) ÷ 8,
        overlap=0.5,
        window=hanning,
        nfft=nextfastfft(segmentlength),
    )

Estimate the noise spectrum of a detector strain time series ([`DetectorStrain`](@ref)).

The power spectral density (PSD) is estimated directly from the time-domain
strain using either [Welch's method](https://en.wikipedia.org/wiki/Welch's_method) or a standard periodogram. The resulting
spectrum is returned as a [`SampledPSD`](@ref), allowing it to be evaluated at
arbitrary frequencies through piecewise linear interpolation.

By default, the PSD is estimated using Welch's method with eight segments, a
50% overlap between adjacent segments, and a Hann window. These defaults provide
a good balance between frequency resolution and variance reduction for typical
gravitational-wave detector data.

# Arguments

- `strain::DetectorStrain`: Time-domain detector strain from which the spectrum
  is estimated.

# Keyword Arguments

- `method::Symbol = :welch`: Spectral estimation method. Supported methods are
  `:welch` and `:periodogram`.

- `segmentlength::Int = length(strain.h) ÷ 8`: Number of samples in each
  segment when using Welch's method.

- `overlap::Real = 0.5`: Overlap between adjacent Welch segments. Values in
  the interval `[0, 1)` are interpreted as a fraction of the segment length,
  while integer values are interpreted as the number of overlapping samples.

- `window = hann`: Window function applied to the detector strain
  prior to spectral estimation. Supported window functions include
  [`hann`](@ref), [`hamming`](@ref), [`blackman`](@ref), and
  [`tukey`](@ref).

- `nfft::Int = nextfastfft(segmentlength)`: Length of the FFT used during the
  spectral estimation.

# Notes

The `segmentlength` and `overlap` keyword arguments are only applicable when
`method = :welch`. Supplying either keyword with `method = :periodogram` will
result in an `ArgumentError`.
"""
function SampledPSD(
        strain::DetectorStrain;
        method::Symbol = :welch,
        segmentlength::Int = length(strain.h) ÷ 8,
        overlap::Real = 0.5,
        window::Function = hann,
        nfft::Int = nextfastfft(segmentlength),
    )
    method ∈ (:welch, :periodogram) ||
        throw(ArgumentError("`method` must be either :welch or :periodogram."))

    frequency, psd = if method === :welch
        _welch_psd(strain; segmentlength, overlap, window, nfft)
    elseif method === :periodogram
        _periodogram_psd(strain; window, nfft = max(nfft, nextfastfft(length(strain.h))))
    end
    return SampledPSD(frequency, psd)
end

"""
    _welch_psd(strain; segmentlength, overlap, window, nfft)

Estimate the one-sided power spectral density of a detector strain using
Welch's method.

This is an internal helper used by [`SampledPSD`](@ref) and shouldn't
be used directly. The detector strain is first windowed before the PSD
is estimated using the specified segment length, overlap, and FFT length.

This uses `welch_pgram` from `DSP.jl`.

# Arguments

- `strain::DetectorStrain`: Time-domain detector strain.

# Keyword Arguments

- `segmentlength::Int`: Number of samples in each Welch segment.
- `overlap`: Segment overlap specified either as a fraction of the segment
  length or as an integer number of samples.
- `window`: Window function applied to the strain.
- `nfft::Int`: FFT length used during spectral estimation.

# Returns

Returns a tuple `(frequency, psd)` containing the sampled frequencies and
the estimated power spectral density.
"""
function _welch_psd(strain::DetectorStrain; segmentlength::Int, overlap, window, nfft::Int)
    strain = window(strain)
    noverlap = overlap isa Integer ? overlap : round(Int, overlap * segmentlength)
    p = welch_pgram(strain.h, segmentlength, noverlap; fs = inv(strain.δt), nfft, window = nothing)
    return freq(p), power(p)
end

"""
    _periodogram_psd(
        strain;
        window,
        nfft,
    )

Estimate the one-sided power spectral density of a detector strain using a
standard periodogram.

This is an internal helper used by [`SampledPSD`](@ref) and shouldn't
be used directly. The detector strain is windowed prior to estimating
the power spectral density.

This uses `periodogram` from `DSP.jl`.

# Arguments

- `strain::DetectorStrain`: Time-domain detector strain.

# Keyword Arguments

- `window`: Window function applied to the strain.
- `nfft::Int`: FFT length used during spectral estimation.

# Returns

Returns a tuple `(frequency, psd)` containing the sampled frequencies
and the estimated power spectral density.
"""
function _periodogram_psd(strain::DetectorStrain; window, nfft::Int)
    strain = window(strain)
    p = periodogram(strain.h; fs = inv(strain.δt), nfft, window = nothing)
    return freq(p), power(p)
end
