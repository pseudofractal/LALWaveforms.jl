using Libdl

const _checked_lalsuite = Ref(false)

"""
    check_lalsuite()

Verify that the required LALSuite shared libraries can be loaded.

This function checks that both `liblal` and `liblalsimulation` are
available to Julia's dynamic linker. If either library cannot be
loaded, an error is thrown with diagnostic information describing the
missing dependency.

This check is performed automatically by waveform-generation routines,
but may also be called directly to diagnose installation issues.
"""
function check_lalsuite()
    _checked_lalsuite[] && return nothing
    try
        Libdl.dlopen(liblal)
    catch err
        error(
            """
            Failed to load the LALSuite core library `liblal`.

            Ensure that LALSuite is installed and that `liblal` is visible
            to Julia's dynamic linker.

            Original error:
            $err
            """
        )
    end
    try
        Libdl.dlopen(liblalsimulation)
    catch err
        error(
            """
            Failed to load the LALSimulation library `liblalsimulation`.

            Ensure that LALSimulation is installed and that
            `liblalsimulation` is visible to Julia's dynamic linker.

            Original error:
            $err
            """
        )
    end
    _checked_lalsuite[] = true
    return nothing
end

const SPEED_OF_LIGHT = 299_792_458.0 # m/s

"""
    LinearInterpolation(x, y)

Construct a one-dimensional piecewise linear interpolant from the sample points
`(x, y)`.

The vectors `x` and `y` must have the same length, and `x` must be sorted in
ascending order.

The returned object is callable:

```julia
interp = LinearInterpolation(x, y)
interp(125.0)
```

Queries outside the sampled interval throw a `DomainError`.

  This was added because I wanted to avoid adding another dependency
  to the package, and this is a simple implementation of linear interpolation.
"""
struct LinearInterpolation{VX <: AbstractVector{<:Real}, VY <: AbstractVector{<:Real}}
    x::VX
    y::VY
    function LinearInterpolation(
            x::VX,
            y::VY,
        ) where {VX <: AbstractVector{<:Real}, VY <: AbstractVector{<:Real}}
        length(x) == length(y) || throw(ArgumentError("x and y must have the same length"))
        issorted(x) || throw(ArgumentError("x must be sorted in ascending order"))
        return new{VX, VY}(x, y)
    end
end

function (itp::LinearInterpolation{TX, TY})(
        xq::Real,
    ) where {TX <: AbstractVector{<:Real}, TY <: AbstractVector{<:Real}}
    x = itp.x
    y = itp.y

    first(x) <= xq <= last(x) || throw(ArgumentError("xq must be within the range of x"))

    interval_idx = searchsortedlast(x, xq)

    if interval_idx == length(x)
        return y[end]
    end

    x₁, x₂ = x[interval_idx], x[interval_idx + 1]
    y₁, y₂ = y[interval_idx], y[interval_idx + 1]

    t = (xq - x₁) / (x₂ - x₁)
    return muladd(t, y₂ - y₁, y₁)
end
