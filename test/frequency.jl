# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# set_frequency! and get_frequency_vector

@testset "frequency" begin

function frequencies(; kwargs...)
    s = new_simulation()
    set_frequency!(s; kwargs...)
    return get_frequency_vector(s)
end

@testset "vector" begin
    f = frequencies(vector = [20, 30, 50])
    @test f == [20.0, 30.0, 50.0]
    @test eltype(f) == Float64
    @test frequencies(vector = 10:10:40) == [10.0, 20.0, 30.0, 40.0]
    # the order given by the user is kept
    @test frequencies(vector = [80, 50]) == [80.0, 50.0]
end

@testset "step" begin
    @test frequencies(min = 30, max = 100, step = 2) == 30.0:2.0:100.0
    # `max` is not reached if it is not a multiple of `step`
    @test frequencies(max = 10, step = 3) == [0.0, 3.0, 6.0, 9.0]
    @test_throws ArgumentError frequencies(max = 100, step = 0)
end

@testset "sampling_density = Constant" begin
    f = frequencies(min = 10, max = 100, length = 10,
        sampling_density = Constant)
    @test f ≈ 10:10:100
end

@testset "sampling_density = Quadratic" begin
    f = frequencies(min = 10, max = 300, length = 100,
        sampling_density = Quadratic)
    @test length(f) == 100
    @test f[begin] ≈ 10 && f[end] ≈ 300
    @test issorted(f)
    # the density of points grows with the frequency: steps get smaller
    @test issorted(diff(f), rev = true)
    # f^3 is evenly spaced
    @test all(diff(f .^ 3) .≈ (300^3 - 10^3) / 99)
end

@testset "sampling_density = Logarithmic" begin
    f = frequencies(min = 20, max = 200, length = 11,
        sampling_density = Logarithmic)
    @test length(f) == 11
    # the endpoints are exact, not only approximate
    @test f[begin] == 20
    @test f[end] == 200
    @test all(f[2:end] ./ f[1:end-1] .≈ 10^(1/10))
    @test_throws ArgumentError frequencies(max = 300,
        sampling_density = Logarithmic)
    @test_throws ArgumentError frequencies(min = 0, max = 300,
        sampling_density = Logarithmic)
end

@testset "defaults" begin
    f = frequencies(max = 200)
    # min = 0, length = 4096, sampling_density = Quadratic
    @test length(f) == 4096
    @test f[begin] == 0
    @test f[end] ≈ 200
    @test f ≈ frequencies(min = 0, max = 200, length = 4096,
        sampling_density = Quadratic)
end

@testset "invalid combinations of arguments" begin
    @test_throws ArgumentError frequencies(min = 20)
    @test_throws ArgumentError frequencies()
    for other in (
        (max = 100,),
        (min = 10,),
        (length = 1000,),
        (sampling_density = Constant,),
        (step = 1,),
    )
        @test_throws ArgumentError frequencies(; vector = [1, 2], other...)
    end
    @test_throws ArgumentError frequencies(max = 300, step = 1, length = 200)
    @test_throws ArgumentError frequencies(max = 300, step = 1,
        sampling_density = Constant)
    # an Option that is not a sampling density
    @test_throws ArgumentError frequencies(max = 300,
        sampling_density = Tetrahedron)
end

@testset "frequency can be set only once" begin
    s = new_simulation()
    set_frequency!(s, max = 200)
    @test_throws ErrorException set_frequency!(s, vector = [20, 30])
    @test_throws ErrorException set_frequency!(s, max = 300)
    @test get_frequency_vector(s)[end] ≈ 200
end

@testset "a failed call does not define the frequency" begin
    s = new_simulation()
    @test_throws ArgumentError set_frequency!(s, min = 0, max = 300,
        sampling_density = Logarithmic)
    @test !s._is_freq_defined
    set_frequency!(s, vector = [1, 2])
    @test get_frequency_vector(s) == [1.0, 2.0]
end

@testset "get_frequency_vector returns a copy" begin
    s = new_simulation()
    @test isempty(get_frequency_vector(s))
    set_frequency!(s, vector = [20, 30])
    f = get_frequency_vector(s)
    f[1] = 1000
    @test get_frequency_vector(s) == [20.0, 30.0]
end

@testset "inputs that make no physical sense" begin
    @test_throws ArgumentError frequencies(max = 100, length = 1)
    @test_throws ArgumentError frequencies(max = 100, length = 0)
    @test_throws ArgumentError frequencies(max = 100, step = -1)
    @test_throws ArgumentError frequencies(min = 200, max = 100, length = 3)
    @test_throws ArgumentError frequencies(min = 200, max = 100, step = 10)
    @test_throws ArgumentError frequencies(max = -100)
    @test_throws ArgumentError frequencies(min = -10, max = 100)
    @test_throws ArgumentError frequencies(vector = [-5, 10])
    @test_throws ArgumentError frequencies(vector = Float64[])
    @test_throws ArgumentError frequencies(vector = [NaN])
    @test_throws ArgumentError frequencies(vector = [10, Inf])
    @test_throws ArgumentError frequencies(max = Inf, length = 3)
    @test_throws ArgumentError frequencies(max = NaN)
    # limit cases that are valid
    @test frequencies(vector = [0]) == [0.0]
    @test frequencies(max = 100, length = 2) == [0.0, 100.0]
    @test frequencies(min = 50, max = 50, step = 1) == [50.0]
end

end # @testset
