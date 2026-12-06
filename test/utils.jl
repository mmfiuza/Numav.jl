# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# internal helper functions

@testset "utils" begin

@testset "frequency-dependent quantities" begin
    f = Numav._fdpq_to_function(343)
    @test f(10) == 343
    @test f(1000) == 343
    f = Numav._fdpq_to_function(1 + 2im)
    @test f(10) == 1 + 2im
    g(x) = 2x
    @test Numav._fdpq_to_function(g) === g

    # fdpqv.txt: 0,12,13 / 25,1,2 / 50,5,1 / 75,3,2 / 100,1,0 / 1000,4,3
    (freq, values) = Numav._read_fdpq_table(FDPQV_PATH)
    @test freq == [0.0, 25.0, 50.0, 75.0, 100.0, 1000.0]
    @test values[1:2] == [12 + 13im, 1 + 2im]
    f = Numav._fdpq_to_function(FDPQV_PATH)
    @test f(25) ≈ 1 + 2im
    @test f(0) ≈ 12 + 13im
    @test f(1000) ≈ 4 + 3im
    # linear interpolation between rows
    @test f(12.5) ≈ (12 + 13im + 1 + 2im) / 2
    @test f(550) ≈ (1 + 0im + 4 + 3im) / 2
    @test_throws BoundsError f(1001)
    @test_throws BoundsError f(-1)
end

@testset "ranges" begin
    r = Numav._cubic_range(10, 300, 50)
    @test length(r) == 50
    @test r[begin] ≈ 10 && r[end] ≈ 300
    @test issorted(r)
    r = Numav._log_range(20, 20000, 31)
    @test r[begin] == 20 && r[end] == 20000
    @test all(r[2:end] ./ r[1:end-1] .≈ 10^(1/10))
    @test_throws AssertionError Numav._log_range(0, 100, 10)
end

@testset "theme" begin
    @test Numav._is_dark_theme(Dark) == true
    @test Numav._is_dark_theme(Light) == false
    @test Numav._is_dark_theme(Automatic) isa Bool
    @test_throws ArgumentError Numav._is_dark_theme(Tetrahedron)
    @test_throws MethodError Numav._is_dark_theme(:dark)
end

@testset "command output" begin
    @test Numav._read_cmd_output(`numav-nonexistent-command`) == ""
    if Sys.isunix()
        @test Numav._read_cmd_output(`echo numav`) == "numav\n"
        # a failing command does not throw
        @test Numav._read_cmd_output(`false`) == ""
        # a command that hangs is killed after the timeout
        t = @elapsed out = Numav._read_cmd_output(`sleep 30`, timeout = 0.5)
        @test out == ""
        @test t < 10
    end
end

@testset "pressure quantities for plots" begin
    p = 3.0 + 4.0im
    for (quantity, value) in [
        (Magnitude, 5.0),
        (RMS, 5.0 / sqrt(2)),
        (SPL, 20 * log10(5.0 / (sqrt(2) * 20e-6))),
        (RealPart, 3.0),
        (ImaginaryPart, 4.0),
        (Phase, atan(4.0, 3.0)),
    ]
        (f, label) = Numav._pressure_quantity(quantity)
        @test f(p) ≈ value
        @test !isempty(label)
    end
    # 94 dB SPL is 1 Pa RMS
    (spl, _) = Numav._pressure_quantity(SPL)
    @test spl(sqrt(2)) ≈ 93.979 atol = 1e-3
    @test_throws ArgumentError Numav._pressure_quantity(Tetrahedron)
end

@testset "progress bar time format" begin
    @test Numav._hms(0) == "00h:00m:00s"
    @test Numav._hms(3661) == "01h:01m:01s"
    @test Numav._hms(59.6) == "00h:01m:00s"
    @test Numav._hms(-5) == "00h:00m:00s"
end

end # @testset
