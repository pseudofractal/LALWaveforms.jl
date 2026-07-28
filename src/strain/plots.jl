import RecipesBase: @recipe

# ---------------------------------------------------------------------------
# QPlane — time-frequency heatmap
# ---------------------------------------------------------------------------

"""
    qplane(qp; norm=:log)

Plot a Q-transform spectrogram as a heatmap.

# Keyword Arguments

- `norm::Symbol = :log`: Colour-scale normalisation. `:log` for
  log₁₀ (standard for GW burst analysis), `:linear` for linear,
  `:dB` for decibels (10 log₁₀).
"""
@recipe function f(qp::QPlane; norm = :log)
    seriestype := :heatmap
    xlabel --> "Time [s]"
    ylabel --> "Frequency [Hz]"
    title --> "Q-transform (Q=$(qp.Q))"
    colorbar_title --> _qplane_colorbar_title(norm)
    colormap --> :viridis

    z = _qplane_z(qp.energy, norm)
    qp.time, qp.frequency, z'
end

function _qplane_colorbar_title(norm::Symbol)
    norm === :log && return "log₁₀ Energy"
    norm === :dB && return "Energy [dB]"
    return "Energy [σ²]"
end

function _qplane_z(energy::AbstractMatrix{<:Real}, norm::Symbol)
    norm === :log && return log10.(max.(energy, 1.0e-10))
    norm === :dB && return 10.0 .* log10.(max.(energy, 1.0e-10))
    return energy
end

# ---------------------------------------------------------------------------
# DetectorStrain — time-domain strain
# ---------------------------------------------------------------------------

"""
Plot a detector strain time series.
"""
@recipe function f(strain::DetectorStrain)
    xlabel --> "Time [s]"
    ylabel --> "Strain"
    title --> "Detector strain ($(strain.detector.name))"
    t = (0:(length(strain.h) - 1)) .* strain.δt
    t, strain.h
end

# ---------------------------------------------------------------------------
# DetectorFrequencyStrain — amplitude spectrum
# ---------------------------------------------------------------------------

"""
Plot the amplitude (or power) spectrum of a frequency-domain strain.

# Keyword Arguments

- `asd::Bool = true`: If `true` plot the amplitude spectral density
  (√S); if `false` plot the power spectral density (S).
"""
@recipe function f(strain::DetectorFrequencyStrain; asd = true)
    xscale --> :log10
    yscale --> :log10
    xlabel --> "Frequency [Hz]"
    ylabel --> asd ? "ASD [1/√Hz]" : "PSD [1/Hz]"
    title --> "Frequency-domain strain ($(strain.detector.name))"
    label --> asd ? "Amplitude spectral density" : "Power spectral density"
    n = length(strain.h̃)
    freqs = (0:(n - 1)) .* strain.δf
    vals = asd ? sqrt.(abs2.(strain.h̃)) : abs2.(strain.h̃)
    freqs, vals
end

# ---------------------------------------------------------------------------
# SNRTimeSeries — matched-filter SNR
# ---------------------------------------------------------------------------

"""
Plot a matched-filter signal-to-noise ratio time series.
"""
@recipe function f(snr::SNRTimeSeries)
    xlabel --> "Time [s]"
    ylabel --> "SNR"
    title --> "Matched-filter SNR"
    t = (0:(length(snr.ρ) - 1)) .* snr.δt
    t, snr.ρ
end

# ---------------------------------------------------------------------------
# NoiseTimeSeries — noise realisation
# ---------------------------------------------------------------------------

"""
Plot a noise time series.
"""
@recipe function f(noise::NoiseTimeSeries)
    xlabel --> "Time [s]"
    ylabel --> "Strain"
    title --> "Noise realisation"
    t = (0:(length(noise.n) - 1)) .* noise.δt
    t, noise.n
end
