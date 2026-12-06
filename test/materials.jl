# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# add_volume_material! and add_surface_material!

@testset "materials" begin

@testset "add_volume_material!: frequency-dependent quantity kinds" begin
    s = meshed_simulation()
    func(f) = f
    add_volume_material!(s, region = 1, density = func,
        speed_of_sound = f -> 2f)
    add_volume_material!(s, region = 2, density = 1.21,
        speed_of_sound = 343 + 10im)
    add_volume_material!(s, region = 3, density = FDPQV_PATH,
        speed_of_sound = FDPQV_PATH)
    @test s._ivr_count == 3
    @test s._evr_ivr_bimap[1] == 1
    @test s._evr_ivr_bimap[3] == 3
    @test s._ivr_to_density_func[1](100) == 100
    @test s._ivr_to_soundspeed_func[1](100) == 200
    @test s._ivr_to_density_func[2](100) == 1.21
    @test s._ivr_to_soundspeed_func[2](100) == 343 + 10im
    # the table in fdpqv.txt has the row "25,1,2"
    @test s._ivr_to_density_func[3](25) ≈ 1 + 2im
end

@testset "add_volume_material!: several regions at once" begin
    s = meshed_simulation()
    add_volume_material!(s, region = [3, 1, 2], density = 1,
        speed_of_sound = 1)
    @test s._ivr_count == 3
    # internal regions are numbered in the order they were added
    @test s._evr_ivr_bimap[3] == 1
    @test s._evr_ivr_bimap[1] == 2
    @test s._evr_ivr_bimap[2] == 3
    s = meshed_simulation()
    add_volume_material!(s, region = 1:3, density = 1, speed_of_sound = 1)
    @test s._ivr_count == 3
end

@testset "add_volume_material!: errors" begin
    @test_throws ErrorException add_volume_material!(new_simulation(),
        region = 1, density = 1, speed_of_sound = 1)
    s = meshed_simulation()
    @test_throws ErrorException add_volume_material!(s, region = 999,
        density = 1, speed_of_sound = 1)
    # surface regions are not volume regions
    @test_throws ErrorException add_volume_material!(s, region = 7,
        density = 1, speed_of_sound = 1)
    @test_throws UndefKeywordError add_volume_material!(s, region = 1,
        speed_of_sound = 1)
    @test_throws UndefKeywordError add_volume_material!(s, region = 1,
        density = 1)
    @test_throws UndefKeywordError add_volume_material!(s, region = 1)
    @test_throws UndefKeywordError add_volume_material!(s, density = 1,
        speed_of_sound = 1)
    # a missing table file is reported when the material is added
    @test_throws ArgumentError add_volume_material!(s, region = 1,
        density = "nonexistent.txt", speed_of_sound = 1)
    @test s._ivr_count == 0
    add_volume_material!(s, region = 1, density = 1, speed_of_sound = 1)
    @test_throws ErrorException add_volume_material!(s, region = 1,
        density = 2, speed_of_sound = 2)
    @test s._ivr_count == 1
end

@testset "add_surface_material!" begin
    s = meshed_simulation()
    add_surface_material!(s, region = 7, specific_acoustic_impedance = f -> f)
    add_surface_material!(s, region = 8, specific_acoustic_impedance = 1)
    add_surface_material!(s, region = 9,
        specific_acoustic_impedance = FDPQV_PATH)
    add_surface_material!(s, region = [1, 2],
        specific_acoustic_impedance = 400)
    @test s._isri_count == 5
    @test s._esr_isri_bimap[7] == 1
    @test s._esr_isri_bimap[2] == 5
    @test s._isri_to_impedance_func[1](3) == 3
    @test s._isri_to_impedance_func[3](25) ≈ 1 + 2im
end

@testset "add_surface_material!: errors" begin
    @test_throws ErrorException add_surface_material!(new_simulation(),
        region = 7, specific_acoustic_impedance = 1)
    s = meshed_simulation()
    @test_throws UndefKeywordError add_surface_material!(s, region = 7)
    @test_throws ErrorException add_surface_material!(s, region = 999,
        specific_acoustic_impedance = 1)
    add_surface_material!(s, region = 7, specific_acoustic_impedance = 1)
    @test_throws ErrorException add_surface_material!(s, region = 7,
        specific_acoustic_impedance = 2)
    # a region with a surface material cannot also be a sound source
    @test_throws ErrorException add_sound_source!(s, region = 7, pressure = 1)
    @test_throws ErrorException add_sound_source!(s, region = 7,
        particle_velocity = 1)
    @test s._isri_count == 1
end

# With a list of regions, an invalid one prevents the others from being
# assigned.
@testset "lists of regions are all or nothing" begin
    s = meshed_simulation()
    @test_throws ErrorException add_volume_material!(s, region = [1, 999],
        density = 1, speed_of_sound = 1)
    @test_throws ArgumentError add_volume_material!(s, region = [1, 2, 1],
        density = 1, speed_of_sound = 1)
    add_volume_material!(s, region = 3, density = 1, speed_of_sound = 1)
    @test_throws ErrorException add_volume_material!(s, region = [1, 3],
        density = 1, speed_of_sound = 1)
    @test_throws ArgumentError add_volume_material!(s, region = [1, 2],
        density = "nonexistent.txt", speed_of_sound = 1)
    @test s._ivr_count == 1
    @test collect(keys(s._evr_ivr_bimap)) == [3]
    @test length(s._ivr_to_density_func) == 1
    # the simulation is still usable
    add_volume_material!(s, region = Int32[1, 2], density = 1,
        speed_of_sound = 1)
    @test s._ivr_count == 3

    s = meshed_simulation()
    add_sound_source!(s, region = 8, pressure = 1)
    @test_throws ErrorException add_surface_material!(s, region = [7, 999],
        specific_acoustic_impedance = 1)
    @test_throws ArgumentError add_surface_material!(s, region = [7, 7],
        specific_acoustic_impedance = 1)
    @test_throws ErrorException add_surface_material!(s, region = [7, 8],
        specific_acoustic_impedance = 1)
    @test s._isri_count == 0
    @test isempty(s._esr_isri_bimap)
    @test isempty(s._isri_to_impedance_func)
    add_surface_material!(s, region = [7, 9], specific_acoustic_impedance = 1)
    @test s._isri_count == 2
end

end # @testset
