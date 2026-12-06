# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# the HDF5 file written by run!

@testset "output" begin

for order in (Linear, Quadratic)
    @testset "$(order === Linear ? "linear" : "quadratic") elements" begin
        frequencies = [0.0, 25.0, 50.0]
        s = air_simulation(order, frequencies = frequencies)
        add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = 1)
        path = output_path("output-$(Numav._is_quadratic(s))")
        set_result_export_path!(s, path)
        run!(s)

        HDF5.h5open(path, "r") do file
            @test HDF5.read_attribute(file, "Conventions") ==
                Numav.HDF5_SIGNATURE

            type = HDF5.attributes(file["simulation_type"])
            @test read(type["numerical_method"]) == "finite_element_method"
            @test read(type["equation"]) == "helmholtz"
            @test read(type["element_shape"]) == "tetrahedron"
            @test read(type["element_order"]) ==
                (order === Linear ? "linear" : "quadratic")

            f = file["inputs/simulated_frequencies"]
            @test read(f) == frequencies
            @test read(f) == get_frequency_vector(s)
            @test HDF5.read_attribute(f, "units") == "Hz"

            nodes = file["inputs/mesh/nodes"]
            @test read(nodes) == s._di_ni_to_xyz
            @test HDF5.read_attribute(nodes, "units") == "m"

            elements = file["inputs/mesh/volume_elements"]
            @test read(elements) == s._eniv_vei_to_ni
            @test eltype(elements) == UInt64
            @test HDF5.read_attribute(elements, "node_index_base") == 1

            p = file["results/pressure"]
            @test eltype(p) == ComplexF64
            @test size(p) == (s._ni_count, length(frequencies))
            @test HDF5.read_attribute(p, "units") == "Pa"
            p = read(p)
            @test all(isfinite, p)
            # the solver writes zeros at 0 Hz
            @test all(iszero, p[:, 1])
            @test all(!iszero, p[:, 2:end])
        end
    end
end

# The output file is overwritten, not appended to.
@testset "overwriting a file" begin
    path = output_path("overwrite")
    write(path, "not an HDF5 file")
    s = air_simulation(frequencies = [50.0])
    add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = 1)
    set_result_export_path!(s, path)
    run!(s)
    @test HDF5.ishdf5(path)
    @test size(HDF5.h5read(path, "results/pressure")) == (s._ni_count, 1)
end

end # @testset
