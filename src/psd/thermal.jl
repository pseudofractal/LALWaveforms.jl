"""
    _suspension_noise(model, f)

Evaluate the suspension thermal strain noise power spectral density.

This phenomenological model follows the broadband approximation used in
LALSuite, where the suspension contribution scales as

    Sₕ(f) ∝ f⁻⁵

and is valid above the suspension resonance.
"""
@inline function _suspension_noise(model::PreparedInterferometer, f::Real)
    return model.suspension_prefactor / f^5
end


"""
    _coating_noise(model, f)

Evaluate the mirror coating thermal strain noise power spectral density.

This phenomenological model follows the broadband approximation used in
LALSuite, where the coating contribution scales as

    Sₕ(f) ∝ f⁻¹.
"""
@inline function _coating_noise(model::PreparedInterferometer, f::Real)
    return model.coating_prefactor / f
end


"""
    thermal_noise(model, f)

Evaluate the total thermal strain noise power spectral density.

The total thermal noise is the sum of the suspension and mirror coating
thermal contributions,

    Sₕ(f) = Sₕˢᵘˢᵖ(f) + Sₕᶜᵒᵃᵗ(f).
"""
@inline function thermal_noise(model::PreparedInterferometer, f::Real)
    return _suspension_noise(model, f) + _coating_noise(model, f)
end
