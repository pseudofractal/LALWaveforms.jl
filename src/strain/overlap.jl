"""
    overlap(a, b, psd)

Compute the noise-weighted overlap of two detector strains.

The overlap is defined as the noise-weighted inner product of the two
strains, normalized by their noise-weighted norms,

```math
\\mathcal{O}(a, b) = \\frac{(a|b)}{\\sqrt{(a|a)(b|b)}}.
```

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `b::DetectorFrequencyStrain or DetectorStrain`: Second detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density ([`AbstractPSD`](@ref)).

# Returns

Returns the noise-weighted overlap of the two detector strains.
"""
overlap(a, b, psd) = inner(a, b, psd) / (norm(a, psd) * norm(b, psd))

"""
    overlap_whitened(a, b)

Compute the overlap of two whitened detector strains.

The overlap is defined as the inner product of the two whitened strains,
normalized by their norms,

```math
\\mathcal{O}(a_w, b_w) = \\frac{(a_w|b_w)}{\\sqrt{(a_w|a_w)(b_w|b_w)}}.
```

This is equivalent to the noise-weighted overlap of the corresponding
unwhitened detector strains.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First whitened detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `b::DetectorFrequencyStrain or DetectorStrain`: Second whitened detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).

# Returns

Returns the overlap of the two whitened detector strains.

## Warning

This function assumes that both input strains have already been
whitened. Passing unwhitened strains will produce incorrect
results. Use [`overlap`](@ref) to compute the noise-weighted overlap of
unwhitened detector strains.
"""
overlap_whitened(a, b) = inner_whitened(a, b) / (norm_whitened(a) * norm_whitened(b))


"""
    mismatch(a, b, psd)

Compute the noise-weighted mismatch of two detector strains.

The mismatch is defined as one minus the noise-weighted overlap of the
two strains,

```math
\\mathcal{M}(a, b) = 1 - \\mathcal{O}(a, b).
```

A mismatch of zero indicates identical strains, while larger values
indicate increasing dissimilarity.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `b::DetectorFrequencyStrain or DetectorStrain`: Second detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density ([`AbstractPSD`](@ref)).

# Returns

Returns the noise-weighted mismatch of the two detector strains.
"""
mismatch(a, b, psd) = 1 - overlap(a, b, psd)

"""
    mismatch_whitened(a, b)

Compute the mismatch of two whitened detector strains.

The mismatch is defined as one minus the overlap of the two whitened
strains,

```math
\\mathcal{M}(a_w, b_w) = 1 - \\mathcal{O}(a_w, b_w).
```

This is equivalent to the noise-weighted mismatch of the corresponding
unwhitened detector strains.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First whitened detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `b::DetectorFrequencyStrain or DetectorStrain`: Second whitened detector strain ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).

# Returns

Returns the mismatch of the two whitened detector strains.

## Warning

This function assumes that both input strains have already been
whitened. Passing unwhitened strains will produce incorrect
results. Use [`mismatch`](@ref) to compute the noise-weighted mismatch of
unwhitened detector strains.
"""
mismatch_whitened(a, b) = 1 - overlap_whitened(a, b)

"""
    match(a, b, psd)

Compute the maximised match between two detector strains.

The match is the noise-weighted overlap maximised over both a relative
phase shift and a relative time offset,

```math
\\mathcal{M}(a, b) = \\max_{\\Delta t, \\phi}
\\frac{(a \\,|\\, b(\\Delta t, \\phi))}{\\|a\\| \\, \\|b\\|}.
```

The phase maximisation is handled analytically by computing the complex
correlation time series

```math
z(\\Delta t) = 4 \\int_0^\\infty
\\frac{\\tilde{a}^*(f) \\, \\tilde{b}(f)}{S_n(f)}
\\, e^{2\\pi i f \\Delta t} \\, df
```

and taking ``|z(\\Delta t)|``. The time maximisation selects the peak
of ``|z(\\Delta t)|`` across all integer sample shifts.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First detector strain
  ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `b::DetectorFrequencyStrain or DetectorStrain`: Second detector strain
  ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `psd::AbstractPSD`: One-sided strain noise power spectral density
  ([`AbstractPSD`](@ref)).

# Returns

Returns the maximised match, a scalar in ``[0, 1]``.
"""
function match(a::DetectorFrequencyStrain, b::DetectorFrequencyStrain, psd::AbstractPSD)
    a.δf == b.δf || throw(ArgumentError("Frequency resolutions must match."))
    length(a.h̃) == length(b.h̃) || throw(ArgumentError("Frequency series must have the same length."))
    a.detector == b.detector || throw(ArgumentError("Detector strains must come from the same detector."))

    f = (0:(length(a.h̃) - 1)) .* a.δf
    Sₙ = psd.(max.(f, minimum_frequency(psd)))

    z = 4 * length(a.h̃) * a.δf .* ifft(conj.(a.h̃) .* b.h̃ ./ Sₙ)
    return maximum(abs.(z)) / (norm(a, psd) * norm(b, psd))
end
match(a::DetectorStrain, b::DetectorStrain, psd::AbstractPSD) = match(fft(a), fft(b), psd)
match(a::DetectorStrain, b::DetectorFrequencyStrain, psd::AbstractPSD) = match(fft(a), b, psd)
match(a::DetectorFrequencyStrain, b::DetectorStrain, psd::AbstractPSD) = match(a, fft(b), psd)
