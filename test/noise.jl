using Statistics: mean, std

@testset "Noise" begin
    @testset "Gaussian noise generation" begin
        psd = AnalyticPSD(ALIGO_DESIGN)
        model = GaussianNoise(psd)

        n = 4096
        δt = 1 / 4096
        noise_realization = noise(model, n, δt)

        @test abs(mean(noise_realization.n)) < 0.1
        @test std(noise_realization.n) > 0
    end
end
