"""
    inner(a, b, psd)

Compute the noise-weighted inner product of two detector strains.

If ``\\tilde{a}(f)`` and ``\\tilde{b}(f)`` denote the Fourier transforms of the
input strains and ``S_n(f)`` is the one-sided strain noise power spectral
density, the inner product is

```math
(a|b) = 4\\,\\mathrm{Re} \\int_0^\\infty
\\frac{\\tilde{a}^*(f)\\tilde{b}(f)}{S_n(f)}
\\,df
```

For already whitened strains, use [`inner_whitened`](@ref) instead.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `b::DetectorFrequencyStrain or DetectorStrain`: Second detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density ([`AbstractPSD`](@ref)).

# Returns

Returns the noise-weighted inner product of the two detector strains.
"""
function inner(a::DetectorFrequencyStrain, b::DetectorFrequencyStrain, psd::AbstractPSD)
    a.δf == b.δf || throw(ArgumentError("Frequency resolutions must match."))
    length(a.h̃) == length(b.h̃) ||
        throw(ArgumentError("Frequency series must have the same length."))
    a.detector == b.detector ||
        throw(ArgumentError("Detector strains must come from the same detector."))


    f = (0:(length(a.h̃) - 1)) .* a.δf
    f = max.(f, minimum_frequency(psd))
    Sₙ = psd.(f)
    return 4 * a.δf * real(sum(conj.(a.h̃) .* b.h̃ ./ Sₙ))
end

inner(a::DetectorStrain, b::DetectorStrain, psd::AbstractPSD) = inner(fft(a), fft(b), psd)
inner(a::DetectorStrain, b::DetectorFrequencyStrain, psd::AbstractPSD) = inner(fft(a), b, psd)
inner(a::DetectorFrequencyStrain, b::DetectorStrain, psd::AbstractPSD) = inner(a, fft(b), psd)


"""
    inner_whitened(a, b)

Compute the inner product of two whitened detector strains.

This function computes the standard Euclidean inner product between two
whitened strains in the frequency domain. If ``a_w(f)`` and ``b_w(f)`` denote
the whitened strains, the inner product is

```math
(a_w|b_w)
=
4 \\, \\mathrm{Re} \\int_0^\\infty \\tilde{a}_w^*(f)\\tilde{b}_w(f) \\, df.
```

This is equivalent to the standard noise-weighted inner product applied to
the corresponding unwhitened strains.
For non-whitened strains, use [`inner`](@ref) instead.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First whitened detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `b::DetectorFrequencyStrain or DetectorStrain`: Second whitened detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).

# Returns

Returns the inner product of the two whitened detector strains.

## Warning

This function assumes that both input strains have already been whitened.
Passing unwhitened strains will produce incorrect results. Use
[`inner`](@ref) to compute the noise-weighted inner product of
unwhitened detector strains.
"""
function inner_whitened(a::DetectorFrequencyStrain, b::DetectorFrequencyStrain)
    a.δf == b.δf || throw(ArgumentError("Frequency resolutions must match."))
    length(a.h̃) == length(b.h̃) ||
        throw(ArgumentError("Frequency series must have the same length."))
    a.detector == b.detector ||
        throw(ArgumentError("Detector strains must come from the same detector."))

    return 4 * a.δf * real(sum(conj.(a.h̃) .* b.h̃))
end

inner_whitened(a::DetectorStrain, b::DetectorStrain) = inner_whitened(fft(a), fft(b))
inner_whitened(a::DetectorStrain, b::DetectorFrequencyStrain) = inner_whitened(fft(a), b)
inner_whitened(a::DetectorFrequencyStrain, b::DetectorStrain) = inner_whitened(a, fft(b))
