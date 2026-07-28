"""
    snr(data, template, psd)

Compute the matched-filter signal-to-noise ratio (SNR).

The matched-filter SNR is defined as the noise-weighted inner product of
the detector data with a template, normalized by the noise-weighted norm
of the template,

```math
\\rho = \\frac{(d|h)}{\\sqrt{(h|h)}}
```

# Arguments

- `data::DetectorFrequencyStrain or DetectorStrain`: Detector data ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `template::DetectorFrequencyStrain or DetectorStrain`: Template detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density ([`AbstractPSD`](@ref)).

# Returns

Returns the matched-filter signal-to-noise ratio.
"""
snr(data, template, psd) = inner(data, template, psd) / norm(template, psd)

"""
    snr_whitened(data, template)

Compute the matched-filter signal-to-noise ratio (SNR) of whitened
detector strains.

The matched-filter SNR is defined as the inner product of the whitened
detector data with a whitened template, normalized by the norm of the
template,

```math
\\rho = \\frac{(d_w|h_w)}{\\sqrt{(h_w|h_w)}}
```

This is equivalent to the matched-filter SNR of the corresponding
unwhitened detector strains.

# Arguments

- `data::DetectorFrequencyStrain or DetectorStrain`: Whitened detector data ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `template::DetectorFrequencyStrain or DetectorStrain`: Whitened template detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).

# Returns

Returns the matched-filter signal-to-noise ratio.

## Warning

This function assumes that both input strains have already been
whitened. Passing unwhitened strains will produce incorrect
results. Use [`snr`](@ref) to compute the matched-filter
signal-to-noise ratio of unwhitened detector strains.
"""
snr_whitened(data, template) = inner_whitened(data, template) / norm_whitened(template)

"""
    optimal_snr(strain, psd)

Compute the optimal signal-to-noise ratio (SNR) of a detector strain.

The optimal SNR is defined as the noise-weighted norm of the detector
strain,

```math
\\rho_\\mathrm{opt} = \\sqrt{(h|h)}
```

# Arguments

- `strain::DetectorFrequencyStrain or DetectorStrain`: Detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density ([`AbstractPSD`](@ref)).

# Returns

Returns the optimal signal-to-noise ratio.
"""
optimal_snr(strain, psd) = norm(strain, psd)

"""
    optimal_snr_whitened(strain)

Compute the optimal signal-to-noise ratio (SNR) of a whitened detector
strain.

The optimal SNR is defined as the norm of the whitened detector strain,

```math
\\rho_\\mathrm{opt} = \\sqrt{(h_w|h_w)}
```

This is equivalent to the optimal signal-to-noise ratio of the
corresponding unwhitened detector strain.

# Arguments

- `strain::DetectorFrequencyStrain or DetectorStrain`: Whitened detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).

# Returns

Returns the optimal signal-to-noise ratio.

## Warning

This function assumes that the input strain has already been
whitened. Passing an unwhitened strain will produce incorrect
results. Use [`optimal_snr`](@ref) to compute the optimal
signal-to-noise ratio of an unwhitened detector strain.
"""
optimal_snr_whitened(strain) = norm_whitened(strain)

"""
    network_snr(snrs)

Compute the network signal-to-noise ratio.

The network SNR is the quadrature sum of the individual detector SNRs,

```math
\\mathrm{SNR}_\\mathrm{net} =
\\sqrt{\\sum_i \\mathrm{SNR}_i^2}.
```

# Arguments

- `snrs::AbstractVector{<:Real} or Tuple`: Signal-to-noise ratios from
  individual detectors.

# Returns

Returns a scalar ``\\mathrm{SNR}_\\mathrm{net}``.

# Examples

```julia
network_snr([8.0, 6.0, 6.0])  # ≈ 11.66
```
"""

network_snr(snrs::AbstractVector{<:Real}) = sqrt(sum(abs2, snrs))
network_snr(snrs::Tuple) = sqrt(sum(abs2, snrs))
