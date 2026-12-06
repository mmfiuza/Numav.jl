# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# add_sound_source!

@testset "sources" begin

@testset "point sources" begin
    s = meshed_simulation()
    @test !s._is_any_source_defined
    add_sound_source!(s, coordinates = [0.0, 0.0, 0.0], volume_velocity = 1)
    @test s._is_any_source_defined
    add_sound_source!(s, coordinates = [5, 4, 3], volume_velocity = f -> f)
    add_sound_source!(s, coordinates = 1:3, volume_velocity = FDPQV_PATH)
    @test s._vpi_count == 3
    # the source is applied to the closest node
    @test s._vpi_to_ni == [18, 23, node_at(s, [1, 2, 3])]
    @test s._vpi_to_volvel_func[2](7) == 7

    add_sound_source!(s, coordinates = [0.0, 0.0, 0.0], pressure = 1)
    add_sound_source!(s, coordinates = [5, 4, 3], pressure = f -> f)
    @test s._ppi_count == 2
    @test s._ppi_to_ni == [18, 23]
    # point sources do not take surface regions
    @test isempty(s._esr_isrp_bimap)
    @test isempty(s._esr_isrv_bimap)
end

@testset "several points at once" begin
    s = meshed_simulation()
    add_sound_source!(s, coordinates = [[0.0, 0.0, 0.0], [5, 4, 3]],
        pressure = 2)
    @test s._ppi_count == 2
    @test s._ppi_to_ni == [18, 23]
    add_sound_source!(s, coordinates = [[0.0, 0.0, 0.0], [5, 4, 3]],
        volume_velocity = 2)
    @test s._vpi_count == 2
end

@testset "surface sources" begin
    s = meshed_simulation()
    add_sound_source!(s, region = 1, particle_velocity = f -> f)
    add_sound_source!(s, region = 2, particle_velocity = FDPQV_PATH)
    add_sound_source!(s, region = 3, pressure = 1)
    add_sound_source!(s, region = [5, 6], pressure = f -> f)
    @test s._isrv_count == 2
    @test s._isrp_count == 3
    @test s._esr_isrv_bimap[2] == 2
    @test s._esr_isrp_bimap[6] == 3
    @test s._is_any_source_defined
end

@testset "invalid combinations of arguments" begin
    s = meshed_simulation()
    p = [1.0, 1.0, 1.0]
    # neither or both of `coordinates` and `region`
    @test_throws ArgumentError add_sound_source!(s, pressure = 1)
    @test_throws ArgumentError add_sound_source!(s, region = 1,
        coordinates = p, pressure = 1)
    # no quantity, or more than one
    @test_throws ArgumentError add_sound_source!(s, coordinates = p)
    @test_throws ArgumentError add_sound_source!(s, region = 1, pressure = 1,
        particle_velocity = 1)
    @test_throws ArgumentError add_sound_source!(s, coordinates = p,
        pressure = 1, volume_velocity = 1)
    # volume velocity only at points, particle velocity only on surfaces
    @test_throws ArgumentError add_sound_source!(s, region = 1,
        volume_velocity = 1)
    @test_throws ArgumentError add_sound_source!(s, coordinates = p,
        particle_velocity = 1)
    # coordinates must have three components
    @test_throws ArgumentError add_sound_source!(s, coordinates = [1.0, 1.0],
        pressure = 1)
    @test_throws ArgumentError add_sound_source!(s,
        coordinates = [1.0, 1.0, 1.0, 1.0], pressure = 1)
    @test_throws ArgumentError add_sound_source!(s,
        coordinates = [[1, 2], [1, 1, 1]], pressure = 1)
    # coordinates must be finite
    @test_throws ArgumentError add_sound_source!(s,
        coordinates = [NaN, 0.0, 0.0], volume_velocity = 1)
    @test_throws ArgumentError add_sound_source!(s,
        coordinates = [0.0, Inf, 0.0], pressure = 1)
    @test_throws ArgumentError add_sound_source!(meshed_simulation(),
        coordinates = [[0, 0, 0], [0, 0, -Inf]], pressure = 1)
    @test !s._is_any_source_defined
end

@testset "errors" begin
    @test_throws ErrorException add_sound_source!(new_simulation(),
        coordinates = [0, 0, 0], pressure = 1)
    @test_throws ErrorException add_sound_source!(new_simulation(),
        region = 1, pressure = 1)
    s = meshed_simulation()
    @test_throws ErrorException add_sound_source!(s, region = 999,
        pressure = 1)
    add_sound_source!(s, region = 1, pressure = 1)
    # a surface region holds a single source or material
    @test_throws ErrorException add_sound_source!(s, region = 1,
        pressure = 2)
    @test_throws ErrorException add_sound_source!(s, region = 1,
        particle_velocity = 1)
    @test_throws ErrorException add_surface_material!(s, region = 1,
        specific_acoustic_impedance = 1)
    # point sources at the same place are allowed
    add_sound_source!(s, coordinates = [0, 0, 0], pressure = 1)
    add_sound_source!(s, coordinates = [0, 0, 0], pressure = 2)
    @test s._ppi_count == 2
end

# Pressure sources that share nodes are averaged on the shared nodes. This
# is tested end to end in physics.jl; here the grouping itself is checked.
@testset "grouping of pressure sources" begin
    s = meshed_simulation()
    add_sound_source!(s, coordinates = [0, 0, 0], pressure = 2)
    add_sound_source!(s, coordinates = [0, 0, 0.01], pressure = 4)
    Numav._organize_pressure_region_data!(s)
    @test s._pvi_count == 1
    @test s._pni_to_ni == [18]
    @test s._pvi_to_pressure_func[1](10.0) == 3

    s = meshed_simulation()
    add_sound_source!(s, region = 1, pressure = 2)  # z = 0
    add_sound_source!(s, region = 2, pressure = 4)  # y = 0
    Numav._organize_pressure_region_data!(s)
    nodes_1 = nodes_of_surface_region(s, 1)
    nodes_2 = nodes_of_surface_region(s, 2)
    shared = intersect(nodes_1, nodes_2)
    @test !isempty(shared)
    @test s._pvi_count == 3
    @test sort(s._pni_to_ni) == sort(union(nodes_1, nodes_2))
    # every node gets exactly one pressure value
    @test allunique(s._pni_to_ni)
    @test sum(s._pvi_to_pni_count) == s._pni_count
    values = Dict{Int,ComplexF64}()
    pni = 0
    for pvi in 1:s._pvi_count, _ in 1:s._pvi_to_pni_count[pvi]
        pni += 1
        values[s._pni_to_ni[pni]] = s._pvi_to_pressure_func[pvi](10.0)
    end
    @test all(values[ni] == 3 for ni in shared)
    @test all(values[ni] == 2 for ni in setdiff(nodes_1, shared))
    @test all(values[ni] == 4 for ni in setdiff(nodes_2, shared))
end

# Empty lists of regions or points are accepted and add nothing.
@testset "empty lists" begin
    s = meshed_simulation()
    add_sound_source!(s, region = Int[], pressure = 1)
    add_sound_source!(s, coordinates = Vector{Float64}[], pressure = 1)
    @test !s._is_any_source_defined
end

# With a list of regions or points, an invalid one prevents the others from
# being added.
@testset "lists of regions or points are all or nothing" begin
    s = meshed_simulation()
    add_surface_material!(s, region = 3, specific_acoustic_impedance = 1)
    @test_throws ErrorException add_sound_source!(s, region = [1, 999],
        pressure = 1)
    @test_throws ArgumentError add_sound_source!(s, region = [1, 2, 1],
        particle_velocity = 1)
    @test_throws ErrorException add_sound_source!(s, region = [1, 3],
        pressure = 1)
    @test_throws ArgumentError add_sound_source!(s,
        coordinates = [[0, 0, 0], [0, 0, -Inf]], volume_velocity = 1)
    @test_throws ArgumentError add_sound_source!(s,
        coordinates = [[0, 0, 0], [1, 1]], pressure = 1)
    @test_throws ArgumentError add_sound_source!(s, region = [1, 2],
        pressure = "nonexistent.txt")
    @test !s._is_any_source_defined
    @test s._isrp_count == 0 && s._isrv_count == 0
    @test s._vpi_count == 0 && s._ppi_count == 0
    @test isempty(s._esr_isrp_bimap) && isempty(s._esr_isrv_bimap)
    @test isempty(s._vpi_to_ni) && isempty(s._ppi_to_ni)
    # the simulation is still usable
    add_sound_source!(s, region = Int32[1, 2], pressure = 1)
    add_sound_source!(s, coordinates = [[0, 0, 0], [5, 4, 3]],
        volume_velocity = 1)
    @test s._isrp_count == 2
    @test s._vpi_to_ni == [18, 23]
end

end # @testset
