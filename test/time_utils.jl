@testset "Time utilities" begin
    @testset "Source direction" begin
        time = GPSTime(1_400_000_000)
        dir = source_direction(1.2, -0.4, time)
        norm = sqrt(dir[1]^2 + dir[2]^2 + dir[3]^2)
        @test norm ≈ 1.0 atol = 1.0e-14
    end

    @testset "Arrival time difference" begin
        det1 = Detector(LHO_4K)
        det2 = Detector(LLO_4K)
        time = GPSTime(1_400_000_000)

        dt = arrival_time_difference(det1, det2, 1.2, -0.4, time)
        @test arrival_time_difference(det1, det1, 1.2, -0.4, time) ≈ 0.0 atol = 1.0e-15
        @test arrival_time_difference(det2, det1, 1.2, -0.4, time) ≈ -dt atol = 1.0e-15
    end
end
