const PSD_MODELS = [
    ("Advanced LIGO", AnalyticPSD(ALIGO_DESIGN), lalsim.SimNoisePSDaLIGOZeroDetHighPower, 10.0, 4096.0),
    ("Advanced Virgo", AdvVirgoPSD(), lalsim.SimNoisePSDAdvVirgo, 10.0, 4096.0),
    ("KAGRA", KAGRAPSD(), lalsim.SimNoisePSDKAGRA, 10.0, 4096.0),
    ("Virgo", VirgoPSD(), lalsim.SimNoisePSDVirgo, 10.0, 4096.0),
    ("GEO", GEOPSD(), lalsim.SimNoisePSDGEO, 10.0, 4096.0),
    ("GEOHF", GEOHFPSD(), lalsim.SimNoisePSDGEOHF, 50.0, 4096.0),
    ("TAMA", TAMAPSD(), lalsim.SimNoisePSDTAMA, 10.0, 4096.0),
]

function compare_psd(jl_psd, py_model, fmin, fmax)
    frequencies = collect(fmin:1.0:fmax)
    jl = jl_psd.(frequencies)
    py = [f64(py_model(f)) for f in frequencies]
    return @test jl ≈ py rtol = 1.0e-12
end

@testset "PSD" begin
    @testset "Reference values" begin
        for (name, jl_psd, py_model, fmin, fmax) in PSD_MODELS
            @testset "$name" begin
                compare_psd(jl_psd, py_model, fmin, fmax)
            end
        end
    end

    @testset "Domain checks" begin
        psd = AnalyticPSD(ALIGO_DESIGN)
        fmin = minimum_frequency(psd)
        @test psd(fmin) > 0
    end

    @testset "PSD I/O" begin
        psd = AnalyticPSD(ALIGO_DESIGN)
        frequencies = collect(100.0:10.0:1000.0)

        mktempdir() do dir
            filename = joinpath(dir, "test_psd.txt")
            write_psd(filename, psd, frequencies)
            loaded = SampledPSD(Float64, filename)
            @test loaded.frequency ≈ frequencies
            for (f, v) in zip(frequencies, loaded.Sₙ)
                @test v ≈ psd(f) atol = 1.0e-10
            end
        end
    end
end
