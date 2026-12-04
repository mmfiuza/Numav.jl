# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# create_simulation and set_result_export_path!

@testset "simulation" begin

@testset "create_simulation: valid options" begin
    for order in (Linear, Quadratic)
        s = new_simulation(order)
        @test s isa Simulation
        @test Numav._is_quadratic(s) == (order === Quadratic)
    end
    @test Numav._enis_count(new_simulation(Linear)) == 3
    @test Numav._eniv_count(new_simulation(Linear)) == 4
    @test Numav._enis_count(new_simulation(Quadratic)) == 6
    @test Numav._eniv_count(new_simulation(Quadratic)) == 10
end

@testset "create_simulation: invalid options" begin
    valid = (
        numerical_method = Fem,
        equation = Helmholtz,
        element_shape = Tetrahedron,
        element_order = Linear,
    )
    # replace one option at a time by an option that does not fit there
    for key in keys(valid), wrong in (Constant, Logarithmic, Dark)
        options = merge(valid, NamedTuple{(key,)}((wrong,)))
        @test_throws ArgumentError create_simulation(; options...)
    end
    # options must be Option singletons, not symbols
    @test_throws TypeError create_simulation(;
        merge(valid, (element_order = :linear,))...
    )
    # all options are required
    @test_throws UndefKeywordError create_simulation(
        numerical_method = Fem, equation = Helmholtz,
        element_shape = Tetrahedron
    )
end

@testset "create_simulation: independent instances" begin
    a = new_simulation()
    b = new_simulation()
    set_frequency!(a, max = 100)
    @test !b._is_freq_defined
    @test isempty(get_frequency_vector(b))
end

@testset "set_result_export_path!" begin
    s = new_simulation()
    set_result_export_path!(s, "first.h5")
    @test s._hdf5_file_path == "first.h5"
    @test_throws ErrorException set_result_export_path!(s, "second.h5")
    @test s._hdf5_file_path == "first.h5"
end

end # @testset
