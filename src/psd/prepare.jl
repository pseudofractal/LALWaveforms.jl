"""
    PreparedInterferometer

Frequency-independent quantities derived from an
[`InterferometerModel`](@ref).

`PreparedInterferometer` stores all constants required for efficient
evaluation of the interferometer strain noise. Expensive optical
quantities are computed once by [`precompute`](@ref) and reused for
every frequency evaluation.

You should rarely construct this type directly.
"""
struct PreparedInterferometer{T <: Real}
    # Fundamental constants
    ħ::T

    # Geometry
    L::T
    M::T

    # Optical frequencies
    ω₀::T
    γ::T

    # Optical losses
    λₐ::T
    λₚ::T
    λₛᵣ::T

    ϵ::T

    # Signal recycling
    ρ::T
    τ::T

    # Optical power
    I₀::T
    I_SQL::T
    I_ratio::T

    # Fixed trigonometric factors
    sϕ::T
    cϕ::T

    s2ϕ::T
    c2ϕ::T

    sζ::T
    cζ::T

    # Thermal noise prefactors
    suspension_prefactor::T
    coating_prefactor::T

    # Useful pre-factors
    loss_signal::T # √(1-λₚ)
    loss_src::T    # √λₛᵣ

    P_prefactor::T # loss_signal * loss_src * τ
    Q_prefactor::T # √λₚ
    N_prefactor::T # loss_signal * √(2ϵ) * τ

end


"""
    precompute(model::InterferometerModel)

Precompute all frequency-independent quantities required for efficient
evaluation of the interferometer quantum and thermal noise models.

The returned [`PreparedInterferometer`](@ref) is a lightweight,
immutable object that can be evaluated repeatedly with negligible
overhead.
"""
function precompute(model::InterferometerModel{T}) where {T}
    (; c, ħ, kᵦ, L, M, P₀, λ₀, Tᵢ, Tₚ, Tₛ, Aₘ, Aₛ, T_env, fₛ, Qₛ, fₒ, Qₒ, η, ϕ_d, ζ) = model
    # Optical frequencies
    ω₀ = 2T(π) * c / λ₀

    # Loss parameters
    λₐ = 2Aₘ
    λₚ = 1 - η
    λₛᵣ = Aₛ

    # Signal recycling mirror
    τ = √Tₛ
    ρ = √(1 - Tₛ)

    # Detuning angles
    ϕ = (T(π) - ϕ_d) / 2
    sϕ, cϕ = sincos(ϕ)
    s2ϕ, c2ϕ = sincos(2ϕ)
    sζ, cζ = sincos(ζ)

    # Arm cavity parameters
    γ = Tᵢ * c / (4L)
    ϵ = λₐ * c / (2γ * L)

    # Circulating power
    r₁ = √(1 - Tᵢ)
    #rₐ = (r₁ - Tᵢ * √(1 - λₐ)) / (1 - r₁ * √(1 - λₐ))
    rₐ = r₁ - (Tᵢ * √(1 - λₐ)) / (1 - r₁ * √(1 - λₐ))
    Gₚ = Tₚ / (1 + √(1 - Tₚ) * rₐ * √(1 - Aₛ))^2
    I₀ = Gₚ * P₀

    # Standard Quantum Limit
    I_SQL = M * L^2 * γ^4 / (4ω₀)
    I_ratio = I₀ / I_SQL

    # Thermal prefactors
    thermal = 2kᵦ * T_env / (L^2 * M * T(π)^3)
    suspension_prefactor = thermal * fₛ^2 / Qₛ
    coating_prefactor = thermal / (Qₒ * fₒ^2)

    # Useful prefactors
    loss_signal = √(1 - λₚ)
    loss_src = √(λₛᵣ)

    P_prefactor = loss_signal * loss_src * τ
    Q_prefactor = √(λₚ)
    N_prefactor = loss_signal * √(2ϵ) * τ

    return PreparedInterferometer(
        ħ,
        L,
        M,
        ω₀,
        γ,
        λₐ,
        λₚ,
        λₛᵣ,
        ϵ,
        ρ,
        τ,
        I₀,
        I_SQL,
        I_ratio,
        sϕ,
        cϕ,
        s2ϕ,
        c2ϕ,
        sζ,
        cζ,
        suspension_prefactor,
        coating_prefactor,
        loss_signal,
        loss_src,
        P_prefactor,
        Q_prefactor,
        N_prefactor,
    )
end
