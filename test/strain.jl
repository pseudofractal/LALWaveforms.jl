using Statistics: mean

const DETECTOR = Detector(LHO_4K)

function make_test_strain(; N = 1024, δt = 1 / 4096, detector = DETECTOR)
    h = randn(N)
    return DetectorStrain(h, δt, GPSTime(0), detector)
end

function make_test_freq_strain(; N = 1024, δf = 1.0, detector = DETECTOR)
    h̃ = randn(ComplexF64, N)
    return DetectorFrequencyStrain(h̃, δf, GPSTime(0), detector)
end

function make_test_psd(; fmin = 10.0, fmax = 2048.0)
    return AnalyticPSD(ALIGO_DESIGN; fmin, fmax)
end

@testset "Strain" begin
    @testset "FFT" begin
        strain = make_test_strain()
        recovered = ifft(fft(strain))
        @test recovered.h ≈ strain.h atol = 1.0e-10
    end

    @testset "Inner product" begin
        psd = make_test_psd()
        a = make_test_freq_strain()

        @test inner(a, a, psd) >= 0
        @test inner_whitened(a, a) >= 0
        @test norm(a, psd) ≈ sqrt(inner(a, a, psd)) atol = 1.0e-10
        @test norm_whitened(a) ≈ sqrt(inner_whitened(a, a)) atol = 1.0e-10
    end

    @testset "Overlap" begin
        psd = make_test_psd()
        a = make_test_freq_strain()
        b = make_test_freq_strain()

        @test overlap(a, a, psd) ≈ 1.0 atol = 1.0e-10
        @test overlap_whitened(a, a) ≈ 1.0 atol = 1.0e-10
        @test -1.0 <= overlap(a, b, psd) <= 1.0
        @test mismatch(a, a, psd) ≈ 0.0 atol = 1.0e-10
        @test mismatch_whitened(a, a) ≈ 0.0 atol = 1.0e-10
    end

    @testset "SNR" begin
        psd = make_test_psd()
        data = make_test_freq_strain()

        @test optimal_snr(data, psd) ≈ norm(data, psd) atol = 1.0e-10
        @test optimal_snr_whitened(data) ≈ norm_whitened(data) atol = 1.0e-10
    end

    @testset "Matched filter" begin
        psd = make_test_psd()
        data = make_test_freq_strain()
        template = make_test_freq_strain()

        snr_series = matched_filter(data, template, psd)
        @test peak_snr(snr_series) >= 0
    end

    @testset "Filters" begin
        strain = make_test_strain(; N = 4096, δt = 1 / 4096)
        bp = bandpass(strain, 50.0, 200.0)
        @test length(bp.h) == length(strain.h)
    end

    @testset "Detrend" begin
        strain = make_test_strain()
        d = demean(strain)
        @test abs(mean(d.h)) < 1.0e-10
    end

    @testset "Windows" begin
        strain = make_test_strain()
        h = hann(strain)
        @test h.h[1] ≈ 0.0 atol = 1.0e-10
        @test h.h[end] ≈ 0.0 atol = 1.0e-10
    end

    @testset "Q-transform" begin
        N = 4096
        δt = 1 / 4096
        epoch = GPSTime(0)
        strain = make_test_strain(; N, δt)

        qp = qtransform(strain)
        @test all(qp.energy .>= 0)
        @test qp.Q == 8
        @test qp.δt == δt

        @testset "Linear frequency grid" begin
            qp = qtransform(strain; frange = :linear)
            diffs = diff(qp.frequency)
            @test all(diffs .> 0)
            @test maximum(diffs) - minimum(diffs) < 0.1 * mean(diffs)
        end

        @testset "Log frequency grid" begin
            qp = qtransform(strain; frange = :log)
            ratios = qp.frequency[2:end] ./ qp.frequency[1:(end - 1)]
            @test all(ratios .> 1)
            @test maximum(ratios) - minimum(ratios) < 0.1 * mean(ratios)
        end

        @testset "Sinusoid produces peak" begin
            t = (0:(N - 1)) .* δt
            h = 1.0e-21 .* sin.(2π .* 100.0 .* t)
            sine_strain = DetectorStrain(h, δt, epoch, Detector(LHO_4K))

            qp = qtransform(sine_strain; frequency_range = (20, 500))
            peak_idx = argmax(qp.energy)
            peak_freq_idx = CartesianIndices(qp.energy)[peak_idx][2]
            peak_freq = qp.frequency[peak_freq_idx]
            @test abs(peak_freq - 100.0) < 50.0
        end
    end

    @testset "Whitening round-trip" begin
        psd = make_test_psd()
        original = make_test_freq_strain()
        whitened = whiten(original, psd)
        recovered = unwhiten(whitened, psd)
        @test recovered.h̃ ≈ original.h̃ atol = 1.0e-10
    end

    @testset "Whiten time-domain" begin
        psd = make_test_psd()
        original = make_test_strain()
        whitened = whiten(original, psd)
        recovered = unwhiten(whitened, psd)
        @test recovered.h ≈ original.h atol = 1.0e-10
    end

    @testset "Time shift" begin
        strain = make_test_freq_strain()
        shifted = shift(strain, 0.0)
        @test shifted.h̃ ≈ strain.h̃ atol = 1.0e-10

        shifted_fwd = shift(strain, 1.0)
        shifted_bwd = shift(shifted_fwd, -1.0)
        @test shifted_bwd.h̃ ≈ strain.h̃ atol = 1.0e-10
    end

    @testset "Time shift in-place" begin
        strain = make_test_freq_strain()
        original = copy(strain.h̃)
        shift!(strain, 0.0)
        @test strain.h̃ ≈ original atol = 1.0e-10
    end

    @testset "Match" begin
        psd = make_test_psd()
        a = make_test_freq_strain()
        @test LALWaveforms.match(a, a, psd) ≈ 1.0 atol = 1.0e-10

        b = make_test_freq_strain()
        m = LALWaveforms.match(a, b, psd)
        @test 0.0 <= m <= 1.0
    end

    @testset "Inject" begin
        a = make_test_strain()
        b = make_test_strain()
        result = inject(a, b)
        @test result.h ≈ a.h .+ b.h
        @test result.δt == a.δt
        @test result.epoch == a.epoch
        @test result.detector == a.detector
    end

    @testset "Inject with NoiseTimeSeries" begin
        psd = AnalyticPSD(ALIGO_DESIGN; fmin = 10.0, fmax = 4096.0)
        n = 1024
        δt = 1 / 4096
        noise_ts = noise(GaussianNoise(psd), n, δt)
        strain = make_test_strain(; N = n, δt)
        result = inject(strain, noise_ts)
        @test length(result.h) == n
    end

    @testset "Network SNR" begin
        @test network_snr([3.0, 4.0]) ≈ 5.0
        @test network_snr([5.0]) ≈ 5.0
        @test network_snr((3.0, 4.0)) ≈ 5.0
    end

    @testset "Shift sinusoidal" begin
        n = 4096
        δt = 1 / 4096
        t = (0:(n - 1)) * δt
        f0 = 50.0
        T = 1 / f0
        h = sin.(2π * f0 * t)
        strain = DetectorStrain(h, δt, GPSTime(0), DETECTOR)

        shifted_by_period = shift(strain, T)
        @test shifted_by_period.h ≈ h atol = 1.0e-12

        shifted_by_half = shift(strain, T / 2)
        @test shifted_by_half.h ≈ -h atol = 1.0e-12

        shifted_by_quarter = shift(strain, T / 4)
        @test shifted_by_quarter.h ≈ -cos.(2π * f0 * t) atol = 1.0e-12
    end

    @testset "Match properties" begin
        psd = make_test_psd()
        a = make_test_freq_strain()
        b = make_test_freq_strain()

        @test LALWaveforms.match(a, a, psd) ≈ 1.0 atol = 1.0e-10
        @test LALWaveforms.match(b, b, psd) ≈ 1.0 atol = 1.0e-10
        m_ab = LALWaveforms.match(a, b, psd)
        m_ba = LALWaveforms.match(b, a, psd)
        @test m_ab ≈ m_ba atol = 1.0e-15
        @test m_ab >= overlap(a, b, psd) - 1.0e-10
        @test 0.0 <= m_ab <= 1.0

        psd2 = make_test_psd(; fmin = 20.0, fmax = 1024.0)
        a2 = make_test_freq_strain(; N = 512)
        b2 = make_test_freq_strain(; N = 512)
        @test LALWaveforms.match(a2, a2, psd2) ≈ 1.0 atol = 1.0e-10
        m2 = LALWaveforms.match(a2, b2, psd2)
        @test 0.0 <= m2 <= 1.0
    end

    @testset "Cross-spectral density" begin
        psd = make_test_psd()
        a = make_test_freq_strain()
        b = make_test_freq_strain()

        @testset "Self-CSD is real and non-negative" begin
            result = cross_spectral_density(a, a, psd)
            @test all(imag.(result.csd) .≈ 0.0)
            @test all(real.(result.csd) .>= 0)
        end

        @testset "Two PSDs" begin
            psd_b = AnalyticPSD(ALIGO_DESIGN; fmin = 20.0, fmax = 2048.0)
            result_self = cross_spectral_density(a, a, psd, psd)
            @test all(imag.(result_self.csd) .≈ 0.0)
            @test all(real.(result_self.csd) .>= 0)
        end
    end

    @testset "Coherence" begin
        psd = make_test_psd()
        a = make_test_freq_strain()
        b = make_test_freq_strain()

        @testset "Coherence with self is 1" begin
            result = coherence(a, a, psd)
            @test all(result.coherence .≈ 1.0)
        end

        @testset "Coherence in [0, 1]" begin
            result = coherence(a, b, psd)
            @test all(result.coherence .>= 0.0)
            @test all(result.coherence .<= 1.0 + 1.0e-10)
        end

        @testset "Two PSDs" begin
            psd_b = AnalyticPSD(ALIGO_DESIGN; fmin = 20.0, fmax = 2048.0)
            result = coherence(a, b, psd, psd_b)
            @test all(result.coherence .>= 0.0)
            @test all(result.coherence .<= 1.0 + 1.0e-10)

            result_self = coherence(a, a, psd, psd)
            @test all(result_self.coherence .≈ 1.0)
        end
    end
end
