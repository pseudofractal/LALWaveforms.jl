"""
    noise(model, n, δt; epoch=GPSTime(0))

Generate a realization of detector noise.

Currently, noise is generated as a stationary Gaussian random process
whose frequency-domain power is determined by the supplied noise model.

# Arguments

- `model::AbstractNoiseModel`: Noise model.
- `n::Integer`: Number of samples.
- `δt::Real`: Sampling interval.

# Keyword Arguments

- `epoch::GPSTime=GPSTime(0)`: [`GPSTime`](@ref) of the first sample.

# Returns

Returns a [`NoiseTimeSeries`](@ref) containing the generated detector
noise.
"""
noise(model::AbstractNoiseModel, n::Integer, δt::Real; epoch = GPSTime(0)) =
    throw(MethodError(noise, (model, n, δt, epoch)))

function noise(model::GaussianNoise, n::Integer, δt::Real; epoch = GPSTime(0))
    δf = inv(n * δt)
    f = (0:(n - 1)) .* δf
    Sₙ = model.psd.(max.(f, minimum_frequency(model.psd)))

    h̃ = zeros(ComplexF64, n)
    h̃[1] = sqrt(Sₙ[1]) * randn() # Make 0 component completely real

    n₊ = iseven(n) ? n ÷ 2 : (n - 1) ÷ 2

    for k in 2:n₊
        σ = sqrt(Sₙ[k] / 2)
        z = σ * (randn() + im * randn())
        h̃[k] = z
        h̃[n - k + 2] = conj(z) # Ensure Hermitian symmetry for real time series
    end

    # Nyquist frequency
    if iseven(n)
        h̃[n ÷ 2 + 1] = sqrt(Sₙ[n ÷ 2 + 1]) * randn()
    end
    return NoiseTimeSeries(real(ifft(h̃)), δt, epoch)
end
