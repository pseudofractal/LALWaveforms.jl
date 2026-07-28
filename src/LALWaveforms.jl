module LALWaveforms

include("utlities.jl")

include("c_libs/ctypes.jl")
include("types.jl")
include("generation/approximants.jl")
include("generation/types.jl")

include("strain/types.jl")
include("psd/types.jl")
include("noise/types.jl")
include("noise/generate.jl")

include("c_libs/cfunctions.jl")
include("datetime.jl")
include("antenna.jl")
include("detectors.jl")

include("generation/inspiral.jl")
include("generation/plots.jl")

include("strain/project.jl")
include("strain/filters.jl")
include("strain/detrend.jl")
include("strain/windows.jl")
include("strain/fourier.jl")
include("strain/whitening.jl")
include("strain/inner_product.jl")
include("strain/norm.jl")
include("strain/overlap.jl")
include("strain/snr.jl")
include("strain/matched_filtering.jl")
include("strain/qtransform.jl")
include("strain/plots.jl")

include("psd/models.jl")
include("psd/prepare.jl")
include("psd/presets.jl")
include("psd/quantum.jl")
include("psd/thermal.jl")
include("psd/noise.jl")
include("psd/empirical.jl")
include("psd/io.jl")
include("psd/plots.jl")
include("psd/sampled.jl")
include("psd/coherence.jl")


# Public API
export check_lalsuite

# Time
export Duration, GPSTime
export arrival_time_difference, greenwich_sidereal_time
export source_direction, time_delay

# Waveforms
export AbstractFrequencySeries, AbstractSeries, AbstractTimeSeries
export GWFrequencySeries, GWTimeSeries
export AbstractWaveformGenerator, WaveformGenerator, FDWaveformGenerator
export CBCSource
export generate_fd_waveform, generate_td_waveform
# Approximants
export Approximant
export TaylorF2
export TaylorT1, TaylorT2, TaylorT3, TaylorT4
export IMRPhenomD, IMRPhenomD_NRTidalv2
export IMRPhenomPv2
export IMRPhenomXAS, IMRPhenomXP, IMRPhenomXPHM
export SEOBNRv4, SEOBNRv4P, SEOBNRv4PHM

# Detectors
export Arm, CachedDetector, Detector, DetectorType
export KAGRA, LHO_4K, LLO_4K, VIRGO
export antenna_response, project
export inject, simulate

# Strain
export DetectorFrequencyStrain, DetectorStrain, SNRTimeSeries
export bandpass, bandstop, highpass, lowpass
export demean, detrend
export blackman, hamming, hann, tukey
export fft, ifft
export shift, shift!
export inner, inner_whitened, norm, norm_whitened, whiten, unwhiten
export mismatch, mismatch_whitened, overlap, overlap_whitened, match
export optimal_snr, optimal_snr_whitened, snr, snr_whitened, network_snr
export coalescence_time, matched_filter, peak_snr

# Cross-spectral density and coherence
export cross_spectral_density, cross_spectral_density_whitened
export coherence, coherence_whitened

# Q-transform
export QPlane, qtransform

# PSD models
export AbstractPSD, AnalyticPSD, SampledPSD
export amplitude_spectral_density, maximum_frequency, minimum_frequency
# Interferometer noise model
export ALIGO_DESIGN, InterferometerModel
export precompute, strain_noise
export _frequency_quantities,
    _transfer_matrix_Q,
    _transfer_matrix_N,
    _project_noise,
    _signal_response,
    _transfer_matrix_C,
    _transfer_vector_D,
    _transfer_matrix_P
# Empirical PSDs
export AdvVirgoPSD, VirgoPSD
export GEOHFPSD, GEOPSD, KAGRAPSD, TAMAPSD
# I/O
export write_psd

# Noise
export AbstractNoiseModel, GaussianNoise, NoiseTimeSeries, noise

# C types for testing
export LALDetector, LALDetectorType

end
