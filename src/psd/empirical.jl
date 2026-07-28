"""
    VirgoPSD(; fmin=10.0, fmax=Inf)

Phenomenological fit to the Virgo design strain noise power spectral
density.

This model is adapted from the deprecated `LALVIRGOPsd`
implementation in LALSuite and is not derived from interferometer
optical parameters.
"""
function VirgoPSD(; fmin::Real = 10.0, fmax::Real = Inf)
    return AnalyticPSD(; fmin, fmax) do f
        x = f / 500.0
        return 10.2e-46 * ((7.87 * x)^(-4.8) + 6 / (17 * x) + 1 + x^2)
    end
end


"""
    AdvVirgoPSD(; fmin=10.0, fmax=Inf)

Phenomenological fit to the Advanced Virgo design strain noise power
spectral density.

This fit follows Eq. (6) of `md2012` and reproduces the published
Advanced Virgo sensitivity curve.
"""
function AdvVirgoPSD(; fmin::Real = 10.0, fmax::Real = Inf)
    return AnalyticPSD(; fmin, fmax) do f
        x = log(f / 300.0)
        x² = x^2
        asd =
            1.259e-24 * (
            0.07 * exp(-0.142 - 1.437 * x + 0.407 * x²) +
                3.1 * exp(-0.466 - 1.043 * x - 0.548 * x²) +
                0.4 * exp(-0.304 + 2.896 * x - 0.293 * x²) +
                0.09 * exp(1.466 + 3.722 * x - 0.984 * x²)
        )
        return asd^2
    end
end


"""
    KAGRAPSD(; fmin=10.0, fmax=Inf)

Phenomenological fit to the KAGRA design strain noise power spectral
density.

This fit follows Eq. (5) of `md2012` and reproduces the published
KAGRA sensitivity curve.
"""
function KAGRAPSD(; fmin::Real = 10.0, fmax::Real = Inf)
    return AnalyticPSD(; fmin, fmax) do f
        x = log(f / 100.0)
        x² = x^2
        asd =
            6.499e-25 * (
            9.72e-9 * exp(-1.43 - 9.88 * x - 0.23 * x²) +
                1.17 * exp(0.14 - 3.1 * x - 0.26 * x²) +
                1.7 * exp(0.14 + 1.09 * x - 0.013 * x²) +
                1.25 * exp(0.071 + 2.83 * x - 4.91 * x²)
        )
        return asd^2
    end
end


"""
    GEOPSD(; fmin=10.0, fmax=Inf)

Phenomenological fit to the GEO600 design strain noise power spectral
density.

This model is adapted from the deprecated `LALGEOPsd`
implementation in LALSuite.
"""
function GEOPSD(; fmin::Real = 10.0, fmax::Real = Inf)
    return AnalyticPSD(; fmin, fmax) do f
        x = f / 150.0
        seismic = 1.0e-16 * x^(-30.0)
        thermal = 34.0 / x
        shot = 20.0 * (1 - x^2 + 0.5 * x^4) / (1 + 0.5 * x^2)
        return 1.0e-46 * (seismic + thermal + shot)
    end
end


"""
    GEOHFPSD(; fmin=50.0, fmax=8000.0)

Phenomenological fit to the GEO600 High Frequency strain noise power
spectral density.

The fit reproduces the published GEO-HF sensitivity between
approximately 50 Hz and 8 kHz.
"""
function GEOHFPSD(; fmin::Real = 50.0, fmax::Real = 8000.0)
    return AnalyticPSD(; fmin, fmax) do f
        f² = f^2
        return (7.18e-46 * (1 + f² / (1059.0^2)) + 4.9e-41 / f² + 8.91e-43 / f + 1.6e-17 / f^16)
    end
end


"""
    TAMAPSD(; fmin=10.0, fmax=Inf)

Phenomenological fit to the TAMA300 design strain noise power spectral
density.

This model is adapted from the deprecated `LALTAMAPsd`
implementation in LALSuite.
"""
function TAMAPSD(; fmin::Real = 10.0, fmax::Real = Inf)
    return AnalyticPSD(; fmin, fmax) do f
        x = f / 400.0
        seismic = x^(-5.0)
        thermal = 13.0 / x
        shot = 9.0 * (1 + x^2)
        return 75.0e-46 * (seismic + thermal + shot)
    end
end
