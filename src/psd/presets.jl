"""
    ALIGO_DESIGN

Canonical Advanced LIGO design interferometer.

This corresponds to the broadband, zero-detuned,
high-power Advanced LIGO design configuration.

This is the default parameterization of
[`InterferometerModel`](@ref).
"""
const ALIGO_DESIGN = InterferometerModel{Float64}()


"""
    ALIGO_O4

Advanced LIGO O4 observing run configuration.

Currently identical to [`ALIGO_DESIGN`](@ref).
"""
const ALIGO_O4 = ALIGO_DESIGN
