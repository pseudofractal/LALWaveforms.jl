"""
    strain_noise(model, f)

Evaluate the total interferometer strain noise power spectral density at
frequency `f`.

The total strain noise is the sum of the quantum and thermal noise
contributions,

```math
Sₕ(f) = Sₕᵠ(f) + Sₕᵗʰ(f).
```
"""
@inline function strain_noise(model::PreparedInterferometer, f::Real)
    return quantum_noise(model, f) + thermal_noise(model, f)
end

"""
    strain_asd(model, f)

Evaluate the amplitude spectral density of the interferometer strain
noise.
"""
@inline function strain_asd(model::PreparedInterferometer, f::Real)
    return √(strain_noise(model, f))
end

"""
    (model::PreparedInterferometer)(f)

Evaluate the total strain noise power spectral density.
"""
@inline function (model::PreparedInterferometer)(f::Real)
    return strain_noise(model, f)
end

"""
    AnalyticPSD(model::InterferometerModel; fmin=9, fmax=Inf)

Construct an analytic strain-noise PSD from an interferometer model.
"""
function AnalyticPSD(
        model::InterferometerModel{T};
        fmin::Real = T(9),
        fmax::Real = T(Inf),
    ) where {T}
    prepared = precompute(model)
    return AnalyticPSD(prepared, T(fmin), T(fmax))
end

"""
    SampledPSD(model, frequencies)

Sample the interferometer PSD on a frequency grid.
"""
function SampledPSD(model::InterferometerModel, frequencies::AbstractVector{<:Real})
    prepared = precompute(model)
    Sₙ = prepared.(frequencies)
    interp = LinearInterpolation(frequencies, Sₙ)
    return SampledPSD(collect(frequencies), collect(Sₙ), interp)
end
