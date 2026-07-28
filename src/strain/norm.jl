"""
    norm(strain, psd)

Compute the noise-weighted norm of a detector strain.

The noise-weighted norm is defined as the square root of the
noise-weighted inner product of the strain with itself,

```math
\\abs(h) = \\sqrt{(h|h)}.
```

# Arguments

- `strain::DetectorFrequencyStrain or DetectorStrain`: Detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density ([`AbstractPSD`](@ref)).

# Returns

Returns the noise-weighted norm of the detector strain.
"""
norm(a, psd) = sqrt(inner(a, a, psd))

"""
    norm_whitened(strain)

Compute the norm of a whitened detector strain.

The norm is defined as the square root of the inner product of the
whitened strain with itself,

```math
\\abs(h_w) = \\sqrt{(h_w|h_w)}.
```

This is equivalent to the noise-weighted norm of the corresponding
unwhitened detector strain.

# Arguments

- `strain::DetectorFrequencyStrain or DetectorStrain`: Whitened detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).

# Returns

Returns the norm of the whitened detector strain.

## Warning

This function assumes that the input strain has already been
whitened. Passing an unwhitened strain will produce incorrect
results. Use [`norm`](@ref) to compute the noise-weighted norm of
an unwhitened detector strain.
"""
norm_whitened(a) = sqrt(inner_whitened(a, a))
