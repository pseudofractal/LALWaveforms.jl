"""
    SampledPSD(type, filename)

Construct a sampled PSD ([`SampledPSD`](@ref)) from a two-column text file.

The input file must contain

    frequency    value

where `frequency` is given in Hz.
"""
function SampledPSD(::Type{T}, filename::AbstractString) where {T <: Real}
    frequency = T[]
    values = T[]
    for (i, line) in enumerate(eachline(filename))
        line = strip(line)
        isempty(line) && continue
        cols = split(line)
        length(cols) == 2 || throw(ArgumentError("Line $i must contain exactly two columns."))
        push!(frequency, parse(T, cols[1]))
        push!(values, parse(T, cols[2]))
    end

    issorted(frequency) || throw(ArgumentError("Frequencies must be sorted in ascending order."))
    result = any(v -> v < zero(T), values)
    ismissing(result) && throw(ArgumentError("Comparison produced missing."))
    !result || throw(ArgumentError("Values must be non-negative."))

    interp = LinearInterpolation(frequency, values)
    return SampledPSD(frequency, values, interp)
end

"""
    write_psd(filename, psd, frequencies)

Sample a PSD on the supplied frequency grid and write a two-column text
file containing

    frequency    PSD
"""
function write_psd(filename::AbstractString, psd::AbstractPSD, frequencies::AbstractVector)
    open(filename, "w") do io
        for f in frequencies
            println(io, f, '\t', psd(f))
        end
    end
    return filename
end
