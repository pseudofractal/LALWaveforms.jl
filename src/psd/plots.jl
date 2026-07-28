import RecipesBase: @recipe, @series

function _default_frequency_grid(psd::AbstractPSD; length::Integer = 1000)
    fmin = max(9.0, isfinite(minimum_frequency(psd)) ? minimum_frequency(psd) : 9.0)
    fmax = min(5000.0, isfinite(maximum_frequency(psd)) ? maximum_frequency(psd) : 5000.0)
    fmin >= fmax && ((fmin, fmax) = (9.0, 5000.0))
    return exp10.(range(log10(fmin), log10(fmax), length = length))
end

_plot_values(Sₙ, asd::Bool) = asd ? sqrt.(Sₙ) : Sₙ

function _plot_attributes(asd::Bool)
    xscale --> :log10
    yscale --> :log10
    xlabel --> "Frequency [Hz]"
    ylabel --> asd ? "ASD [1/√Hz]" : "PSD [1/Hz]"
    linewidth --> 2
    grid --> true
    minorticks --> true
end


"""
Plot a PSD or ASD.
"""
@recipe function f(
        psd::AbstractPSD,
        frequency::AbstractVector = _default_frequency_grid(psd);
        asd = true,
    )
    _plot_attributes(asd)
    label --> asd ? "Amplitude spectral density" : "Power spectral density"
    frequency, _plot_values(psd.(frequency), asd)
end


"""
Plot a sampled power spectral density.

The sampled PSD is shown as discrete markers together with the piecewise
linear interpolation used to evaluate the spectrum between sampled
frequencies.
"""
@recipe function f(psd::SampledPSD; asd = true)
    _plot_attributes(asd)
    @series begin
        seriestype := :path
        linestyle := :dash
        linewidth := 2
        label := "Interpolation"
        frequency = _default_frequency_grid(psd)
        frequency, _plot_values(psd.(frequency), asd)
    end
    seriestype --> :scatter
    markersize --> 4
    markerstrokewidth --> 0
    label --> "Samples"
    psd.frequency, _plot_values(psd.Sₙ, asd)
end

"""
Plot the strain noise of an interferometer model.
"""
@recipe function f(
        model::InterferometerModel,
        frequency::AbstractVector = _default_frequency_grid(AnalyticPSD(model));
        asd = true,
    )
    AnalyticPSD(model), frequency
end

"""
Plot a prepared interferometer model.
"""
@recipe function f(
        model::PreparedInterferometer,
        frequency::AbstractVector = _default_frequency_grid(AnalyticPSD(model));
        asd = true,
    )
    AnalyticPSD(model), frequency
end
