import AbstractFFTs: fft, ifft

"""
    fft(strain)

Compute the discrete Fourier transform of a detector strain time series.

# Arguments
- `strain::DetectorStrain`: The input detector strain ([`DetectorStrain`](@ref)).

# Returns
Returns a [`DetectorFrequencyStrain`](@ref).
"""
function fft(strain::DetectorStrain)
    h̃ = fft(strain.h)
    δf = inv(length(strain.h) * strain.δt)
    return DetectorFrequencyStrain(h̃, δf, strain.epoch, strain.detector)
end


"""
    ifft(strain)

Compute the inverse discrete Fourier transform of a detector strain.

# Arguments
- `strain::DetectorFrequencyStrain`: The input detector strain in frequency domain ([`DetectorFrequencyStrain`](@ref)).

# Returns
Returns a [`DetectorStrain`](@ref).
"""
function ifft(strain::DetectorFrequencyStrain)
    h = real(ifft(strain.h̃))
    δt = inv(length(strain.h̃) * strain.δf)
    return DetectorStrain(h, δt, strain.epoch, strain.detector)
end

_fftfrequencies(N::Integer, δf) =
if iseven(N)
    vcat(0:(N ÷ 2), (-(N ÷ 2 - 1)):-1) .* δf
else
    vcat(0:((N - 1) ÷ 2), (-((N - 1) ÷ 2)):-1) .* δf
end

"""
    shift(strain, Δt)

Time-shift a detector strain by ``\\Delta t``.

The shift is applied in the frequency domain via a phase rotation,

```math
\\tilde{h}(f) \\rightarrow \\tilde{h}(f) \\, e^{-2\\pi i f \\Delta t}.
```

Negative ``\\Delta t`` shifts the signal backward in time.

# Arguments

- `strain::DetectorFrequencyStrain or DetectorStrain`: Detector strain
  ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `Δt::Real`: Time shift in seconds.

# Returns

Returns a new [`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)
with the strain shifted by ``\\Delta t``.
"""
function shift(strain::DetectorFrequencyStrain, Δt::Real)
    f = _fftfrequencies(length(strain.h̃), strain.δf)
    phase = exp.(-2π * im * f * Δt)
    return DetectorFrequencyStrain(strain.h̃ .* phase, strain.δf, strain.epoch, strain.detector)
end
shift(strain::DetectorStrain, Δt::Real) = ifft(shift(fft(strain), Δt))

"""
    shift!(strain, Δt)

In-place time-shift of a detector strain by ``\\Delta t``.

Modifies the input strain in place in the frequency domain.
For time-domain strains, the Fourier transform is computed
internally and a new [`DetectorStrain`](@ref) is returned (allocation
is unavoidable for the time-domain case).

# Arguments

- `strain::DetectorFrequencyStrain or DetectorStrain`: Detector strain
  ([`DetectorFrequencyStrain`](@ref) or [`DetectorStrain`](@ref)).
- `Δt::Real`: Time shift in seconds.

# Returns

The modified strain with the time shift applied.
"""
function shift!(strain::DetectorFrequencyStrain, Δt::Real)
    f = _fftfrequencies(length(strain.h̃), strain.δf)
    phase = exp.(-2π * im * f * Δt)
    strain.h̃ .*= phase
    return strain
end
shift!(strain::DetectorStrain, Δt::Real) = ifft(shift!(fft(strain), Δt))
