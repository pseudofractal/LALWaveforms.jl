"""
    _frequency_quantities(model, f)

Compute all frequency-dependent optical quantities used in the quantum
noise model.

!!! warning "Internal Function"
    This function is exported for testing purposes only. It is an internal
    implementation detail and should not be used in user code. The API
    may change without notice.
"""
function _frequency_quantities(model::PreparedInterferometer{T}, f::Real) where {T}
    T′ = promote_type(T, typeof(f))

    Ω = 2T′(π) * f
    Ω² = max(Ω^2, eps(T′))

    κ = 2 * model.I_ratio * model.γ^4 / (Ω² * (model.γ^2 + Ω²))

    hSQL = √(8model.ħ / (model.M * (Ω * model.L)^2))

    # Hacks to not use atan(Ω/γ)
    hyp = hypot(model.γ, Ω)
    cβ = model.γ / hyp
    sβ = Ω / hyp

    # Euler Formula
    eⁱᵝ = complex(cβ, sβ)
    e⁻ⁱᵝ = conj(eⁱᵝ)

    e²ⁱᵝ = eⁱᵝ^2
    e⁴ⁱᵝ = e²ⁱᵝ^2

    # cos 2β
    c2β = real(e²ⁱᵝ)

    return (
        Ω = Ω,
        Ω² = Ω²,
        κ = κ,
        hSQL = hSQL,
        cβ = cβ,
        sβ = sβ,
        eⁱᵝ = eⁱᵝ,
        e⁻ⁱᵝ = e⁻ⁱᵝ,
        e²ⁱᵝ = e²ⁱᵝ,
        e⁴ⁱᵝ = e⁴ⁱᵝ,
        c2β = c2β,
    )
end

"""
    _transfer_matrix_C(p, fq)

Compute the C transfer matrix for quantum noise calculations.

!!! warning "Internal Function"
    This function is exported for testing purposes only. It is an internal
    implementation detail and should not be used in user code. The API
    may change without notice.
"""
@inline function _transfer_matrix_C(p::PreparedInterferometer, fq)
    (; κ, cβ, c2β, e²ⁱᵝ) = fq

    C₁₁ =
        p.loss_signal * (
        (1 + p.ρ^2) * (p.c2ϕ + 0.5 * κ * p.s2ϕ) - 2p.ρ * c2β -
            0.25 *
            p.ϵ *
            (-2(1 + e²ⁱᵝ)^2 * p.ρ + 4(1 + p.ρ^2) * cβ^2 * p.c2ϕ + (3 + e²ⁱᵝ) * κ * (1 + p.ρ^2) * p.s2ϕ) +
            p.λₛᵣ * (e²ⁱᵝ * p.ρ - 0.5 * (1 + p.ρ^2) * (p.c2ϕ + 0.5 * κ * p.s2ϕ))
    )

    C₂₂ = C₁₁

    C₁₂ =
        p.loss_signal *
        p.τ^2 *
        (
        -(p.s2ϕ + κ * p.sϕ^2) +
            0.5 * p.ϵ * p.sϕ * ((3 + e²ⁱᵝ) * κ * p.sϕ + 4cβ^2 * p.cϕ) +
            0.5 * p.λₛᵣ * (p.s2ϕ + κ * p.sϕ^2)
    )

    C₂₁ =
        p.loss_signal *
        p.τ^2 *
        (
        (p.s2ϕ - κ * p.cϕ^2) +
            0.5 * p.ϵ * p.cϕ * ((3 + e²ⁱᵝ) * κ * p.sϕ - 4cβ^2 * p.sϕ) +
            0.5 * p.λₛᵣ * (-p.s2ϕ + κ * p.cϕ^2)
    )

    return (C₁₁, C₁₂, C₂₁, C₂₂)
end

"""
    _transfer_vector_D(p, fq)

Compute the D transfer vector for quantum noise calculations.

!!! warning "Internal Function"
    This function is exported for testing purposes only. It is an internal
    implementation detail and should not be used in user code. The API
    may change without notice.
"""
@inline function _transfer_vector_D(p::PreparedInterferometer, fq)
    (; e²ⁱᵝ, e⁴ⁱᵝ) = fq

    D₁ =
        p.loss_signal * (
        -(1 + p.ρ * e²ⁱᵝ) * p.sϕ +
            0.25 * p.ϵ * (3 + p.ρ + 2p.ρ * e⁴ⁱᵝ + e²ⁱᵝ * (1 + 5p.ρ)) * p.sϕ +
            0.5 * p.λₛᵣ * e²ⁱᵝ * p.ρ * p.sϕ
    )

    D₂ =
        p.loss_signal * (
        -(-1 + p.ρ * e²ⁱᵝ) * p.cϕ +
            0.25 * p.ϵ * (-3 + p.ρ + 2p.ρ * e⁴ⁱᵝ + e²ⁱᵝ * (-1 + 5p.ρ)) * p.cϕ +
            0.5 * p.λₛᵣ * e²ⁱᵝ * p.ρ * p.cϕ
    )

    return (D₁, D₂)
end

"""
    _transfer_matrix_P(p, fq)

Compute the P transfer matrix for quantum noise calculations.

!!! warning "Internal Function"
    This function is exported for testing purposes only. It is an internal
    implementation detail and should not be used in user code. The API
    may change without notice.
"""
@inline function _transfer_matrix_P(p::PreparedInterferometer, fq)
    (; κ, e²ⁱᵝ) = fq
    P₁₁ = 0.5 * p.P_prefactor * (-2p.ρ * e²ⁱᵝ + 2p.c2ϕ + κ * p.s2ϕ)
    P₂₂ = P₁₁
    P₁₂ = -p.P_prefactor * p.sϕ * (2p.cϕ + κ * p.sϕ)
    P₂₁ = p.P_prefactor * p.cϕ * (2p.sϕ - κ * p.cϕ)
    return (P₁₁, P₁₂, P₂₁, P₂₂)
end

"""
    _transfer_matrix_Q(p, fq)

Compute the Q transfer matrix for quantum noise calculations.

!!! warning "Internal Function"
    This function is exported for testing purposes only. It is an internal
    implementation detail and should not be used in user code. The API
    may change without notice.
"""
@inline function _transfer_matrix_Q(p::PreparedInterferometer, fq)
    (; κ, c2β, e²ⁱᵝ) = fq
    e⁻²ⁱᵝ = conj(e²ⁱᵝ)
    Q₁₁ =
        p.Q_prefactor * (
        e⁻²ⁱᵝ + p.ρ^2 * e²ⁱᵝ - p.ρ * (2p.c2ϕ + κ * p.s2ϕ) +
            0.5 *
            p.ϵ *
            p.ρ *
            (e⁻²ⁱᵝ * p.c2ϕ + e²ⁱᵝ * (-2p.ρ - 2p.ρ * c2β + p.c2ϕ + κ * p.s2ϕ) + 2p.c2ϕ + 3κ * p.s2ϕ) -
            0.5 * p.λₛᵣ * p.ρ * (2p.ρ * e²ⁱᵝ - 2p.c2ϕ - κ * p.s2ϕ)
    )
    Q₂₂ = Q₁₁
    Q₁₂ = zero(Q₁₁)
    Q₂₁ = zero(Q₁₁)
    return (Q₁₁, Q₁₂, Q₂₁, Q₂₂)
end

"""
    _transfer_matrix_N(p, fq)

Compute the N transfer matrix for quantum noise calculations.

!!! warning "Internal Function"
    This function is exported for testing purposes only. It is an internal
    implementation detail and should not be used in user code. The API
    may change without notice.
"""
@inline function _transfer_matrix_N(p::PreparedInterferometer, fq)
    (; κ, cβ, eⁱᵝ, e⁻ⁱᵝ, e²ⁱᵝ) = fq
    N₁₁ =
        0.5 * # 1/2 because the prefactor has √ϵ/2 in the first term and √2ϵ in all other terms
        p.N_prefactor *
        (κ * (1 + p.ρ * e²ⁱᵝ) * p.sϕ + 2cβ * (e⁻ⁱᵝ * p.cϕ - p.ρ * eⁱᵝ * (p.cϕ + κ * p.sϕ)))
    N₂₂ = -p.N_prefactor * (-e⁻ⁱᵝ + p.ρ * eⁱᵝ) * cβ * p.cϕ
    N₁₂ = -p.N_prefactor * (e⁻ⁱᵝ + p.ρ * eⁱᵝ) * cβ * p.sϕ
    N₂₁ = p.N_prefactor * (-κ * (1 + p.ρ) * p.cϕ + 2cβ * (e⁻ⁱᵝ + p.ρ * eⁱᵝ) * cβ * p.sϕ)
    return (N₁₁, N₁₂, N₂₁, N₂₂)
end

"""
    _project_noise(M, sζ, cζ)

Project a 2×2 quantum noise transfer matrix onto the homodyne readout
quadrature.

!!! warning "Internal Function"
    This function is exported for testing purposes only. It is an internal
    implementation detail and should not be used in user code. The API
    may change without notice.
"""
@inline function _project_noise(M, sζ, cζ)
    M₁₁, M₁₂, M₂₁, M₂₂ = M
    return abs2(M₁₁ * sζ + M₂₁ * cζ) + abs2(M₁₂ * sζ + M₂₂ * cζ)
end

"""
    _signal_response(D, κ, τ, sζ, cζ)

Compute the projected signal response appearing in the denominator of
the quantum noise spectrum.

!!! warning "Internal Function"
    This function is exported for testing purposes only. It is an internal
    implementation detail and should not be used in user code. The API
    may change without notice.
"""
@inline function _signal_response(D, κ, τ, sζ, cζ)
    D₁, D₂ = D
    return 2 * κ * τ^2 * abs2(D₁ * sζ + D₂ * cζ)
end

"""
    quantum_noise(model, f)

Evaluate the quantum strain noise power spectral density at frequency
`f`.
"""
function quantum_noise(model::PreparedInterferometer, f::Real)

    fq = _frequency_quantities(model, f)

    C = _transfer_matrix_C(model, fq)
    D = _transfer_vector_D(model, fq)
    P = _transfer_matrix_P(model, fq)
    Q = _transfer_matrix_Q(model, fq)
    N = _transfer_matrix_N(model, fq)

    noise =
        _project_noise(C, model.sζ, model.cζ) +
        _project_noise(P, model.sζ, model.cζ) +
        _project_noise(Q, model.sζ, model.cζ) +
        _project_noise(N, model.sζ, model.cζ)

    signal = _signal_response(D, fq.κ, model.τ, model.sζ, model.cζ)

    return fq.hSQL^2 * noise / signal
end
