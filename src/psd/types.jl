"""
    AbstractPSD

Abstract supertype for one-sided strain noise power spectral density models.

An `AbstractPSD` is a callable object `psd(f)` that evaluates the
one-sided strain noise power spectral density
at frequency `f` (Hz), returning a value with units of strain²/Hz.

Concrete subtypes should implement scalar evaluation
`(psd)(f::Real)`.

together with:
- `minimum_frequency(psd)`
- `maximum_frequency(psd)`

to specify their domain of validity.
"""
abstract type AbstractPSD end

(psd::AbstractPSD)(f::Real) = throw(MethodError(psd, (f,)))
minimum_frequency(::AbstractPSD) = throw(MethodError(minimum_frequency, ()))
maximum_frequency(::AbstractPSD) = throw(MethodError(maximum_frequency, ()))
amplitude_spectral_density(::AbstractPSD) = throw(MethodError(amplitude_spectral_density, ()))


"""
    AnalyticPSD(func, fmin, fmax)

Analytic power spectral density model.

`AnalyticPSD` wraps a callable object together with the frequency
interval over which the model is considered valid.

Evaluation outside the interval `[fmin, fmax]` throws a `DomainError`.

# Fields

- `func` : Callable object evaluating the PSD.
- `fmin` : Minimum valid frequency (Hz).
- `fmax` : Maximum valid frequency (Hz).
"""
struct AnalyticPSD{F, T <: Real} <: AbstractPSD
    func::F
    fmin::T
    fmax::T
end

function (psd::AnalyticPSD)(f::Real)
    psd.fmin <= f <= psd.fmax || throw(
        DomainError(f, "Frequency $f Hz lies outside the valid range [$(psd.fmin), $(psd.fmax)] Hz."),
    )
    return psd.func(f)
end

AnalyticPSD(func; fmin = 0.0, fmax = Inf) = AnalyticPSD(func, fmin, fmax)

minimum_frequency(psd::AnalyticPSD) = psd.fmin
maximum_frequency(psd::AnalyticPSD) = psd.fmax
amplitude_spectral_density(psd::AnalyticPSD) = f -> sqrt(psd(f))

"""
    SampledPSD

Interpolated power spectral density defined on a discrete frequency grid.

A `SampledPSD` stores the sampled frequencies, PSD values, and an
interpolation object providing continuous evaluation over the sampled
domain.

Extrapolation beyond the sampled frequency range is implementation
defined by the interpolation object.
"""
struct SampledPSD{T <: Real, I} <: AbstractPSD
    frequency::Vector{T}
    Sₙ::Vector{T}
    interp::I
    δf::T

    function SampledPSD(
            frequency::AbstractVector{T},
            Sₙ::AbstractVector{T},
            interp::I,
        ) where {T <: Real, I}
        length(frequency) ≥ 2 || throw(ArgumentError("At least two samples are required."))
        length(frequency) == length(Sₙ) ||
            throw(ArgumentError("`frequency` and `Sₙ` must have identical lengths."))
        issorted(frequency) || throw(ArgumentError("`frequency` must be sorted in ascending order."))
        f = collect(frequency)
        s = collect(Sₙ)
        δf = f[2] - f[1]
        return new{T, I}(f, s, interp, δf)
    end
end

function SampledPSD(frequency::AbstractVector{T}, values::AbstractVector{T}) where {T <: Real}
    f = collect(frequency)
    v = collect(values)
    interp = LinearInterpolation(f, v)
    return SampledPSD(f, v, interp)
end


(psd::SampledPSD)(f::Real) = psd.interp(f)

minimum_frequency(psd::SampledPSD) = first(psd.frequency)
maximum_frequency(psd::SampledPSD) = last(psd.frequency)
amplitude_spectral_density(psd::SampledPSD) = sqrt.(psd.Sₙ)
Base.length(psd::SampledPSD) = length(psd.frequency)
Base.getindex(psd::SampledPSD, i::Integer) = psd.frequency[i] => psd.Sₙ[i]
