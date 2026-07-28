"""
    cross_spectral_density(a, b, psd_a, psd_b)

Compute the noise-weighted cross-spectral density of two detector strains.

The cross-spectral density is defined as

```math
S_{xy}(f) = \\frac{\\tilde{a}^*(f)\\tilde{b}(f)}{\\sqrt{S_{n,a}(f)\\,S_{n,b}(f)}}
```

where ``\\tilde{a}(f)`` and ``\\tilde{b}(f)`` are the Fourier transforms
of the input strains and ``S_{n,a}(f)``, ``S_{n,b}(f)`` are the
one-sided strain noise power spectral densities for each detector.

When both strains come from the same detector, a single PSD can be
passed instead of two.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First detector strain.
- `b::DetectorFrequencyStrain or DetectorStrain`: Second detector strain.
- `psd_a::AbstractPSD`: One-sided noise PSD for the first detector.
- `psd_b::AbstractPSD`: One-sided noise PSD for the second detector.

# Returns

Returns a `NamedTuple` with fields `frequency` and `csd` containing
the sampled frequencies and the complex cross-spectral density.
"""
function cross_spectral_density(
        a::DetectorFrequencyStrain,
        b::DetectorFrequencyStrain,
        psd_a::AbstractPSD,
        psd_b::AbstractPSD,
    )
    a.δf == b.δf || throw(ArgumentError("Frequency resolutions must match."))
    length(a.h̃) == length(b.h̃) ||
        throw(ArgumentError("Frequency series must have the same length."))

    n = length(a.h̃)
    f = (0:(n - 1)) .* a.δf
    Sa = psd_a.(max.(f, minimum_frequency(psd_a)))
    Sb = psd_b.(max.(f, minimum_frequency(psd_b)))

    csd = conj.(a.h̃) .* b.h̃ ./ sqrt.(Sa .* Sb)
    return (; frequency = f, csd)
end

cross_spectral_density(a::DetectorFrequencyStrain, b::DetectorFrequencyStrain, psd::AbstractPSD) =
    cross_spectral_density(a, b, psd, psd)

cross_spectral_density(a::DetectorStrain, b::DetectorStrain, psd_a::AbstractPSD, psd_b::AbstractPSD) =
    cross_spectral_density(fft(a), fft(b), psd_a, psd_b)

cross_spectral_density(a::DetectorStrain, b::DetectorStrain, psd::AbstractPSD) =
    cross_spectral_density(fft(a), fft(b), psd)

cross_spectral_density(a::DetectorStrain, b::DetectorFrequencyStrain, psd_a::AbstractPSD, psd_b::AbstractPSD) =
    cross_spectral_density(fft(a), b, psd_a, psd_b)

cross_spectral_density(a::DetectorStrain, b::DetectorFrequencyStrain, psd::AbstractPSD) =
    cross_spectral_density(fft(a), b, psd)

cross_spectral_density(a::DetectorFrequencyStrain, b::DetectorStrain, psd_a::AbstractPSD, psd_b::AbstractPSD) =
    cross_spectral_density(a, fft(b), psd_a, psd_b)

cross_spectral_density(a::DetectorFrequencyStrain, b::DetectorStrain, psd::AbstractPSD) =
    cross_spectral_density(a, fft(b), psd)


"""
    cross_spectral_density_whitened(a, b)

Compute the cross-spectral density of two whitened detector strains.

The cross-spectral density is defined as

```math
S_{xy}(f) = \\tilde{a}^*(f)\\tilde{b}(f)
```

where ``\\tilde{a}(f)`` and ``\\tilde{b}(f)`` are the Fourier transforms
of the whitened input strains.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First whitened detector strain.
- `b::DetectorFrequencyStrain or DetectorStrain`: Second whitened detector strain.

# Returns

Returns a `NamedTuple` with fields `frequency` and `csd` containing
the sampled frequencies and the complex cross-spectral density.

## Warning

This function assumes that both input strains have already been
whitened. Passing unwhitened strains will produce incorrect results.
Use [`cross_spectral_density`](@ref) for unwhitened strains.
"""
function cross_spectral_density_whitened(a::DetectorFrequencyStrain, b::DetectorFrequencyStrain)
    a.δf == b.δf || throw(ArgumentError("Frequency resolutions must match."))
    length(a.h̃) == length(b.h̃) ||
        throw(ArgumentError("Frequency series must have the same length."))

    n = length(a.h̃)
    f = (0:(n - 1)) .* a.δf
    csd = conj.(a.h̃) .* b.h̃
    return (; frequency = f, csd)
end

cross_spectral_density_whitened(a::DetectorStrain, b::DetectorStrain) =
    cross_spectral_density_whitened(fft(a), fft(b))

cross_spectral_density_whitened(a::DetectorStrain, b::DetectorFrequencyStrain) =
    cross_spectral_density_whitened(fft(a), b)

cross_spectral_density_whitened(a::DetectorFrequencyStrain, b::DetectorStrain) =
    cross_spectral_density_whitened(a, fft(b))


"""
    coherence(a, b, psd_a, psd_b)

Compute the magnitude-squared coherence of two detector strains.

The coherence is defined as

```math
\\gamma^2(f) = \\frac{|S_{xy}(f)|^2}{S_{xx}(f)\\,S_{yy}(f)}
```

where ``S_{xy}`` is the cross-spectral density and ``S_{xx}``,
``S_{yy}`` are the auto-spectral densities (power spectral densities).

When both strains come from the same detector, a single PSD can be
passed instead of two.

The coherence is a real-valued quantity in the interval ``[0, 1]``.
A value of 1 indicates perfect linear correlation at frequency ``f``,
while a value of 0 indicates no correlation.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First detector strain.
- `b::DetectorFrequencyStrain or DetectorStrain`: Second detector strain.
- `psd_a::AbstractPSD`: One-sided noise PSD for the first detector.
- `psd_b::AbstractPSD`: One-sided noise PSD for the second detector.

# Returns

Returns a `NamedTuple` with fields `frequency` and `coherence` containing
the sampled frequencies and the real-valued coherence.
"""
function coherence(
        a::DetectorFrequencyStrain,
        b::DetectorFrequencyStrain,
        psd_a::AbstractPSD,
        psd_b::AbstractPSD,
    )
    a.δf == b.δf || throw(ArgumentError("Frequency resolutions must match."))
    length(a.h̃) == length(b.h̃) ||
        throw(ArgumentError("Frequency series must have the same length."))

    n = length(a.h̃)
    f = (0:(n - 1)) .* a.δf
    Sa = psd_a.(max.(f, minimum_frequency(psd_a)))
    Sb = psd_b.(max.(f, minimum_frequency(psd_b)))

    Sxx = abs2.(a.h̃) ./ Sa
    Syy = abs2.(b.h̃) ./ Sb
    Sxy = conj.(a.h̃) .* b.h̃ ./ sqrt.(Sa .* Sb)

    coh = abs2.(Sxy) ./ (Sxx .* Syy)
    return (; frequency = f, coherence = coh)
end

coherence(a::DetectorFrequencyStrain, b::DetectorFrequencyStrain, psd::AbstractPSD) =
    coherence(a, b, psd, psd)

coherence(a::DetectorStrain, b::DetectorStrain, psd_a::AbstractPSD, psd_b::AbstractPSD) =
    coherence(fft(a), fft(b), psd_a, psd_b)

coherence(a::DetectorStrain, b::DetectorStrain, psd::AbstractPSD) =
    coherence(fft(a), fft(b), psd)

coherence(a::DetectorStrain, b::DetectorFrequencyStrain, psd_a::AbstractPSD, psd_b::AbstractPSD) =
    coherence(fft(a), b, psd_a, psd_b)

coherence(a::DetectorStrain, b::DetectorFrequencyStrain, psd::AbstractPSD) =
    coherence(fft(a), b, psd)

coherence(a::DetectorFrequencyStrain, b::DetectorStrain, psd_a::AbstractPSD, psd_b::AbstractPSD) =
    coherence(a, fft(b), psd_a, psd_b)

coherence(a::DetectorFrequencyStrain, b::DetectorStrain, psd::AbstractPSD) =
    coherence(a, fft(b), psd)


"""
    coherence_whitened(a, b)

Compute the magnitude-squared coherence of two whitened detector strains.

The coherence is defined as

```math
\\gamma^2(f) = \\frac{|S_{xy}(f)|^2}{S_{xx}(f)\\,S_{yy}(f)}
```

where ``S_{xy} = \\tilde{a}^*\\tilde{b}`` and ``S_{xx} = |\\tilde{a}|^2``,
``S_{yy} = |\\tilde{b}|^2`` are the cross- and auto-spectral densities
of the whitened strains.

# Arguments

- `a::DetectorFrequencyStrain or DetectorStrain`: First whitened detector strain.
- `b::DetectorFrequencyStrain or DetectorStrain`: Second whitened detector strain.

# Returns

Returns a `NamedTuple` with fields `frequency` and `coherence` containing
the sampled frequencies and the real-valued coherence.

## Warning

This function assumes that both input strains have already been
whitened. Passing unwhitened strains will produce incorrect results.
Use [`coherence`](@ref) for unwhitened strains.
"""
function coherence_whitened(a::DetectorFrequencyStrain, b::DetectorFrequencyStrain)
    a.δf == b.δf || throw(ArgumentError("Frequency resolutions must match."))
    length(a.h̃) == length(b.h̃) ||
        throw(ArgumentError("Frequency series must have the same length."))

    n = length(a.h̃)
    f = (0:(n - 1)) .* a.δf

    Sxx = abs2.(a.h̃)
    Syy = abs2.(b.h̃)
    Sxy = conj.(a.h̃) .* b.h̃

    coh = abs2.(Sxy) ./ (Sxx .* Syy)
    return (; frequency = f, coherence = coh)
end

coherence_whitened(a::DetectorStrain, b::DetectorStrain) =
    coherence_whitened(fft(a), fft(b))

coherence_whitened(a::DetectorStrain, b::DetectorFrequencyStrain) =
    coherence_whitened(fft(a), b)

coherence_whitened(a::DetectorFrequencyStrain, b::DetectorStrain) =
    coherence_whitened(a, fft(b))
