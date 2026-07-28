"""
    InterferometerNoiseModel

Physical model of a dual-recycled Fabry-Pérot Michelson interferometer.

`InterferometerNoiseModel` collects the physical, optical, and thermal
parameters required to evaluate the quantum and thermal strain noise
of a gravitational-wave interferometer.

The model itself performs no calculations; it simply defines the
detector configuration. Evaluation is handled by
[`PreparedInterferometer`](@ref), created via [`precompute`](@ref).

# Fields

## Fundamental constants

- `c`   : Speed of light (m/s).
- `ħ`   : Reduced Planck constant (J⋅s).
- `kᵦ`  : Boltzmann constant (J/K).

## Interferometer geometry

- `L`   : Arm length (m).
- `M`   : Test mass mirror mass (kg).

## Optical configuration

- `P₀`  : Input laser power (W).
- `λ₀`  : Laser wavelength (m).
- `Tᵢ`  : Input test mass power transmittance.
- `Tₚ`  : Power recycling mirror transmittance.
- `Tₛ`  : Signal recycling mirror transmittance.
- `Aₘ`  : Average arm cavity loss.
- `Aₛ`  : Signal recycling cavity loss.
- `η`   : Photodiode quantum efficiency.
- `ϕ_d` : Signal recycling cavity detuning (rad).
- `ζ`   : Homodyne readout angle (rad).

## Thermal model

- `T_env` : Temperature (K).
- `fₛ`    : Suspension resonance frequency (Hz).
- `Qₛ`    : Suspension quality factor.
- `fₒ`    : Coating resonance frequency (Hz).
- `Qₒ`    : Coating quality factor.
"""
Base.@kwdef struct InterferometerModel{T <: Real}
    c::T = 299792458.0
    ħ::T = 1.054571817646156391262428003302280745e-34
    kᵦ::T = 1.380649e-23

    # Geometry
    L::T = 3995.0
    M::T = 40.0

    # Laser configuration
    P₀::T = 125.0
    λ₀::T = 1.064e-6

    # Transmittances
    Tᵢ::T = 0.014
    Tₚ::T = 0.027
    Tₛ::T = 0.2

    # Losses
    Aₘ::T = 37.5e-6
    Aₛ::T = 0.002

    # Quantum Efficiency of Photodiode
    η::T = 0.9
    # Detuning Phase (rad)
    ϕ_d::T = 0.0
    # Homodyne Detection Phase
    ζ::T = deg2rad(116)

    # Thermal model
    T_env::T = 290.0

    fₛ::T = 9.0
    Qₛ::T = 6.0e10

    fₒ::T = 1.0e4
    Qₒ::T = 6.0e6
end
