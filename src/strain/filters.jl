import DSP: Bandpass, Bandstop, Butterworth, Highpass, Lowpass, digitalfilter, filtfilt

function _apply_filter(strain::DetectorStrain, filter)
    data = filtfilt(filter, strain.h)
    return DetectorStrain(data, strain.δt, strain.epoch, strain.detector)
end

"""
    bandpass(strain, f_low, f_high; order = 4)

Apply a zero-phase Butterworth band-pass filter to a detector strain time
series.

Band-pass filtering suppresses low-frequency seismic noise and high-frequency
instrumental noise while preserving the frequency band of interest.

Filtering is performed forwards and backwards to eliminate phase distortion.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).
- `f_low::Real`: Lower cutoff frequency (Hz).
- `f_high::Real`: Upper cutoff frequency (Hz).
- `order = 4` (kwarg): Butterworth filter order.

# Returns

Returns a new [`DetectorStrain`](@ref) containing the filtered strain.
"""
function bandpass(strain::DetectorStrain, f_low::Real, f_high::Real; order::Integer = 4)
    filter = digitalfilter(Bandpass(f_low, f_high), Butterworth(order); fs = inv(strain.δt))
    return _apply_filter(strain, filter)
end

"""
    highpass(strain, f_low; order = 4)

Apply a zero-phase Butterworth high-pass filter to a detector strain time
series.

High-pass filtering suppresses low-frequency seismic noise while preserving
the frequency band of interest.

Filtering is performed forwards and backwards to eliminate phase distortion.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).
- `f_low::Real`: Lower cutoff frequency (Hz).
- `order = 4` (kwarg): Butterworth filter order.

# Returns

Returns a new [`DetectorStrain`](@ref) containing the filtered strain.
"""
function highpass(strain::DetectorStrain, f_low::Real; order::Integer = 4)
    filter = digitalfilter(Highpass(f_low), Butterworth(order); fs = inv(strain.δt))
    return _apply_filter(strain, filter)
end

"""
    lowpass(strain, f_high; order = 4)

Apply a zero-phase Butterworth low-pass filter to a detector strain time
series.

Low-pass filtering suppresses high-frequency instrumental noise while preserving
the frequency band of interest.

Filtering is performed forwards and backwards to eliminate phase distortion.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).
- `f_high::Real`: Upper cutoff frequency (Hz).
- `order = 4` (kwarg): Butterworth filter order.

# Returns

Returns a new [`DetectorStrain`](@ref) containing the filtered strain.
"""
function lowpass(strain::DetectorStrain, f_high::Real; order::Integer = 4)
    filter = digitalfilter(Lowpass(f_high), Butterworth(order); fs = inv(strain.δt))
    return _apply_filter(strain, filter)
end

"""
    bandstop(strain, f_low, f_high; order = 4)

Apply a zero-phase Butterworth band-stop filter to a detector strain time
series.

Band-stop filtering suppresses signals within a specified frequency band while
preserving frequencies outside that band. It is commonly used to remove narrow-
band instrumental noise, such as power-line interference.

Filtering is applied forward and backward using `filtfilt`, resulting in
zero-phase filtering with no phase distortion.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).
- `f_low::Real`: Lower cutoff frequency (Hz).
- `f_high::Real`: Upper cutoff frequency (Hz).
- `order = 4` (kwarg): Butterworth filter order. Higher orders produce a
  steeper transition between the stopband and passbands.

# Returns

Returns a new [`DetectorStrain`](@ref) containing the filtered strain.
"""
function bandstop(strain::DetectorStrain, f_low::Real, f_high::Real; order::Integer = 4)
    filter = digitalfilter(Bandstop(f_low, f_high), Butterworth(order); fs = inv(strain.δt))
    return _apply_filter(strain, filter)
end
