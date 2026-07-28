import LinearAlgebra: dot

"""
    qtransform(strain; Q=8, frequency_range=(20, 500), sd=3, frange=:log)

Compute the Q-transform of a detector strain time series.

The Q-transform decomposes the strain into a time-frequency
representation using constant-Q Morlet wavelets (Gabor atoms).
The resulting energy spectrogram is normalised by the noise power
spectral density so that white noise produces uniform energy ≈ 1.

# Arguments

- `strain::DetectorStrain`: Time-domain detector strain.

# Keyword Arguments

- `Q::Int = 8`: Quality factor. Higher Q gives better frequency
  resolution at the cost of time resolution. Typical values: 4–64.
- `frequency_range::Tuple{Real,Real} = (20, 500)`: Frequency band (Hz)
  over which to compute the transform.
- `sd::Int = 3`: Number of standard deviations for the Morlet wavelet
  envelope. Controls the time-frequency tiling.
- `frange::Symbol = :log`: Frequency grid spacing. `:log` for
  logarithmic (standard for burst searches), `:linear` for linear.

# Returns

Returns a [`QPlane`](@ref) containing the time-frequency energy
spectrogram and the corresponding time and frequency grids.

# Notes

The transform slides a Morlet wavelet (Gaussian-enveloped cosine)
across the strain at each frequency. The window length is
`n_w = Q * fs / (π * f)` and the hop size is `n_w / (2 * sd)`.
The energy at each time-frequency tile is `|⟨h, ψ⟩|²`, normalised
by the PSD estimate in a band `f ± f/(2Q)` so that white noise
produces unit expectation.

The time resolution varies across frequency as `Δt = Q / (π f)`,
so low-frequency tiles are wider in time than high-frequency tiles.
"""
function qtransform(
        strain::DetectorStrain;
        Q::Int = 8,
        frequency_range::Tuple{Real, Real} = (20.0, 500.0),
        sd::Int = 3,
        frange::Symbol = :log,
    )
    fs = inv(Float64(strain.δt))
    n_samples = length(strain.h)

    fmin, fmax = Float64(frequency_range[1]), Float64(frequency_range[2])
    fmin > 0 || throw(ArgumentError("fmin must be positive."))
    fmax > fmin || throw(ArgumentError("fmax must be greater than fmin."))

    n_freqs = max(1, ceil(Int, Q * log2(fmax / fmin)))
    freqs = if frange === :log
        2.0 .^ range(log2(fmin), log2(fmax); length = n_freqs)
    elseif frange === :linear
        collect(range(fmin, fmax; length = n_freqs))
    else
        throw(ArgumentError("frange must be :log or :linear."))
    end

    psd_est = _estimate_psd_bands(strain.h, freqs, Q, fs)

    f_lo = first(freqs)
    n_w_lo = ceil(Int, Q * fs / (π * f_lo))
    hop_lo = max(1, n_w_lo ÷ (2 * sd))
    n_times = max(1, (n_samples - n_w_lo) ÷ hop_lo + 1)

    energy = zeros(Float64, n_times, n_freqs)
    times = Vector{Float64}(undef, n_times)

    for (j, f) in enumerate(freqs)
        n_w = ceil(Int, Q * fs / (π * f))
        n_w = min(n_w, n_samples)
        n_w < 4 && continue

        hop = max(1, n_w ÷ (2 * sd))

        sigma_t = Q / (π * f)
        t_axis = ((0:(n_w - 1)) .- (n_w - 1) / 2) .* Float64(strain.δt)
        window = @. exp(-0.5 * (t_axis / sigma_t)^2) * cos(2π * f * t_axis)

        win_norm = sqrt(sum(window .^ 2))
        win_norm > 0 || continue
        window ./= win_norm

        idx = 1
        for start in 1:hop:(n_samples - n_w + 1)
            if idx > n_times
                break
            end

            if j == 1
                times[idx] = (start - 1 + (n_w - 1) / 2) * strain.δt
            end

            segment = @views strain.h[start:(start + n_w - 1)]
            e = abs2(dot(segment, window))
            energy[idx, j] = e
            idx += 1
        end
    end

    actual_times = times[1:min(n_times, size(energy, 1))]
    actual_energy = energy[1:length(actual_times), :]

    for j in 1:n_freqs
        psd_val = max(psd_est[j], 1.0e-30)
        actual_energy[:, j] ./= psd_val
    end

    return QPlane(
        actual_energy,
        actual_times,
        freqs,
        Q,
        sd,
        Float64(strain.δt),
        strain.epoch,
        strain.detector,
    )
end

"""
Estimate PSD in narrow bands around each frequency.
"""
function _estimate_psd_bands(h::AbstractVector{<:Real}, freqs::AbstractVector{Float64}, Q::Real, fs::Real)
    n = length(h)
    h_fft = fft(h)
    freq_bins = (0:(n - 1)) .* (fs / n)

    nyquist_idx = n ÷ 2 + 1
    pos_freqs = freq_bins[2:nyquist_idx]
    pos_power = abs2.(h_fft[2:nyquist_idx])

    psd = Vector{Float64}(undef, length(freqs))
    for (j, f) in enumerate(freqs)
        f_lo = f * (1 - 1 / (2 * Q))
        f_hi = f * (1 + 1 / (2 * Q))
        mask = (pos_freqs .>= f_lo) .& (pos_freqs .<= f_hi)
        count = sum(mask)
        psd[j] = count > 0 ? sum(pos_power[mask]) / count : 1.0
    end
    return psd
end
