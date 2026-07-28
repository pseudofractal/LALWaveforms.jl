import Statistics: mean
using LinearAlgebra

"""
    demean(strain)

Remove the mean (DC offset) from a detector strain time series.

Demeaning subtracts the arithmetic mean of the strain samples, centering the
time series around zero.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).

# Returns

Returns a new [`DetectorStrain`](@ref) with the mean removed.
"""
demean(strain::DetectorStrain) =
    DetectorStrain(strain.h .- mean(strain.h), strain.δt, strain.epoch, strain.detector)

"""
    detrend(strain; method=:linear|:constant)

Removes a trend from a detector strain time series, either constant (mean)
or linearly changing over time.

Detrending is often used to remove low-frequency noise or drift from the data.

# Arguments

- `strain::DetectorStrain`: Input detector strain ([`DetectorStrain`](@ref)).
- `method::Symbol`: Detrending method, either `:linear` (default) or `:constant`.

# Returns
Returns a new [`DetectorStrain`](@ref).
For constant detrending, removes the mean. Same as [`demean`](@ref).
For linear detrending, finds and subtracts the best fitting linear trend.
"""
function detrend(strain::DetectorStrain; method::Symbol = :linear)
    if method === :constant
        return demean(strain)
    elseif method !== :linear
        throw(ArgumentError("Invalid detrending method: $method. Use :linear or :constant."))
    end

    h = strain.h
    N = length(h)
    t = (0:(N - 1)) .* strain.δt
    A = [t ones(eltype(t), N)]
    β = A \ h
    trend = A * β

    return DetectorStrain(h .- trend, strain.δt, strain.epoch, strain.detector)
end
