"""
    whiten(strain, psd)

Whiten a detector strain in the frequency or time domain.

The input strain is divided by the amplitude spectral density (ASD)
corresponding to the supplied noise model. If
``\\tilde{h}(f)`` denotes the Fourier transform of the strain and
``S_n(f)`` the one-sided power spectral density, the whitened strain is

```math
\\tilde{h}_\\mathrm{w}(f) =
\\frac{\\tilde{h}(f)}{\\sqrt{S_n(f)}}.
```

# Arguments

- `strain::DetectorFrequencyStrain or DetectorStrain`: Detector strain in frequency or time domain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density ([`AbstractPSD`](@ref)).

# Returns

Returns a new [`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref) containing the whitened strain.
"""
function whiten(strain::DetectorFrequencyStrain, psd::AbstractPSD)
    frequency = _fftfrequencies(length(strain.h̃), strain.δf)
    frequency = max.(abs.(frequency), minimum_frequency(psd))
    asd = sqrt.(psd.(abs.(frequency)))
    return DetectorFrequencyStrain(strain.h̃ ./ asd, strain.δf, strain.epoch, strain.detector)
end
whiten(strain::DetectorStrain, psd::AbstractPSD) = ifft(whiten(fft(strain), psd))

"""
    unwhiten(strain, psd)

Reverse the whitening transformation on a detector strain.

The input strain is multiplied by the amplitude spectral density (ASD)
corresponding to the supplied noise model, recovering the original
unwhitened strain. If ``\\tilde{h}_\\mathrm{w}(f)`` denotes the whitened
strain and ``S_n(f)`` the one-sided power spectral density, the
unwhitened strain is

```math
\\tilde{h}(f) =
\\tilde{h}_\\mathrm{w}(f) \\, \\sqrt{S_n(f)}.
```

# Arguments

- `strain::DetectorFrequencyStrain or DetectorStrain`: Whitened detector
  strain in frequency or time domain ([`DetectorFrequencyStrain`](@ref) or
  [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density
  ([`AbstractPSD`](@ref)).

# Returns

Returns a new [`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)
containing the unwhitened strain.
"""
function unwhiten(strain::DetectorFrequencyStrain, psd::AbstractPSD)
    frequency = _fftfrequencies(length(strain.h̃), strain.δf)
    frequency = max.(abs.(frequency), minimum_frequency(psd))
    asd = sqrt.(psd.(abs.(frequency)))
    return DetectorFrequencyStrain(strain.h̃ .* asd, strain.δf, strain.epoch, strain.detector)
end
unwhiten(strain::DetectorStrain, psd::AbstractPSD) = ifft(unwhiten(fft(strain), psd))
