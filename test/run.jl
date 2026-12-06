# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# run!: what it requires before running, what it forbids after, and complete
# workflows with every kind of input

@testset "run" begin

# A simulation that can be run, without the parts listed in `skip`.
partial_name(skip) = "partial-" * join(string.(skip), "-")
function partial_simulation(skip::Symbol...)
    s = new_simulation()
    :frequency in skip || set_frequency!(s, vector = [50.0])
    :mesh in skip || load_mesh!(s, MESH_PATH)
    if !(:mesh in skip)
        regions = sort(collect(MESH_VOLUME_REGIONS))
        :material in skip && pop!(regions)  # leave one region without it
        add_volume_material!(s, region = regions, density = 1.21,
            speed_of_sound = 343)
        :source in skip ||
            add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = 1)
    end
    :path in skip || set_result_export_path!(s, output_path(partial_name(skip)))
    return s
end

# the message of the error thrown by `f()`
function error_message(f)
    try
        f()
    catch e
        return sprint(showerror, e)
    end
    return ""
end

@testset "requirements" begin
    @test_throws ErrorException run!(new_simulation())
    for part in (:frequency, :mesh, :material, :source, :path)
        @test_throws ErrorException run!(partial_simulation(part))
    end
    # each message tells which function to call
    @test occursin("load_mesh!",
        error_message(() -> run!(partial_simulation(:mesh))))
    @test occursin("add_volume_material!",
        error_message(() -> run!(partial_simulation(:material))))
    @test occursin("add_sound_source!",
        error_message(() -> run!(partial_simulation(:source))))
    @test occursin("set_result_export_path!",
        error_message(() -> run!(partial_simulation(:path))))
    @test occursin("set_frequency!",
        error_message(() -> run!(partial_simulation(:frequency))))
    # nothing is written when a requirement is missing
    @test !isfile(output_path(partial_name((:source,))))
end

@testset "a simulation runs only once" begin
    s = partial_simulation()
    run!(s)
    @test s._did_run
    @test isfile(s._hdf5_file_path)
    @test_throws ErrorException run!(s)
    # inputs cannot change after running
    @test_throws ErrorException set_result_export_path!(s, "other.h5")
    @test_throws ErrorException add_sound_source!(s,
        coordinates = [1, 1, 1], volume_velocity = 1)
    @test_throws ErrorException add_surface_material!(s, region = 1,
        specific_acoustic_impedance = 1)
end

@testset "invalid export path" begin
    s = partial_simulation(:path)
    set_result_export_path!(s, joinpath(OUTPUT_DIR, "nonexistent", "r.h5"))
    @test_throws Exception run!(s)
    @test !s._did_run
end

# Problems found only when running, since the quantities are evaluated at
# the simulated frequencies.
@testset "invalid frequency-dependent quantities" begin
    # fdpqv.txt goes from 0 Hz to 1000 Hz; there is no extrapolation
    s = air_simulation(frequencies = [2000.0])
    add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = FDPQV_PATH)
    set_result_export_path!(s, output_path("table-out-of-range"))
    @test_throws BoundsError run!(s)
    # a function that does not return a number
    s = air_simulation()
    add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = f -> "1")
    set_result_export_path!(s, output_path("function-returns-string"))
    @test_throws MethodError run!(s)
end

# Zero or non-finite material properties used to crash Julia inside the
# C++ part. They are now rejected before it is called.
@testset "invalid material properties" begin
    function material_simulation(name; density = 1.21,
            speed_of_sound = 343, impedance = 400, frequencies = [50.0])
        s = meshed_simulation()
        set_frequency!(s, vector = frequencies)
        add_volume_material!(s, region = 1:2, density = 1.21,
            speed_of_sound = 343)
        add_volume_material!(s, region = 3, density = density,
            speed_of_sound = speed_of_sound)
        add_surface_material!(s, region = 6,
            specific_acoustic_impedance = impedance)
        add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = 1)
        set_result_export_path!(s, output_path("material-" * name))
        return s
    end
    for (name, kwargs) in (
        ("zero-density", (density = 0,)),
        ("zero-speed", (speed_of_sound = 0.0 + 0.0im,)),
        ("zero-impedance", (impedance = 0,)),
        ("nan-density", (density = NaN,)),
        ("inf-speed", (speed_of_sound = Inf,)),
        ("nan-impedance", (impedance = complex(1.0, NaN),)),
        # zero only at one of the frequencies
        ("zero-at-80", (density = f -> 80 - f, frequencies = [50.0, 80.0])),
    )
        s = material_simulation(name; kwargs...)
        @test_throws ArgumentError run!(s)
        @test !s._did_run
        @test !isfile(s._hdf5_file_path)
    end
    # the message names the quantity, the region and the frequency
    s = material_simulation("message", impedance = f -> f - 80,
        frequencies = [50.0, 80.0])
    message = error_message(() -> run!(s))
    @test occursin("specific acoustic impedance", message)
    @test occursin("region 6", message)
    @test occursin("80.0 Hz", message)
    # 0 Hz is not solved, so a zero there is accepted
    s = material_simulation("zero-at-0-hz", density = f -> f,
        impedance = f -> f, frequencies = [0.0, 50.0])
    run!(s)
    @test s._did_run
    # negative and complex values are accepted
    s = material_simulation("negative", density = -1.21,
        speed_of_sound = 343 - 20im, impedance = -400 + 100im)
    run!(s)
    @test s._did_run
end

@testset "complete workflows" begin
    func(x) = x

    # every kind of quantity, material and source
    s = new_simulation(Linear)
    set_frequency!(s, max = 200, length = 20)
    load_mesh!(s, MESH_PATH)
    add_volume_material!(s, region = 1, density = func, speed_of_sound = f->f)
    add_volume_material!(s, region = 2, density = func, speed_of_sound = 1)
    add_volume_material!(s, region = 3, density = func,
        speed_of_sound = FDPQV_PATH)
    add_sound_source!(s, coordinates = [1.0, 1.0, 1.0], volume_velocity=f->f)
    add_sound_source!(s, coordinates = [1, 1, 1], volume_velocity = 1)
    add_sound_source!(s, coordinates = 1:3, volume_velocity = FDPQV_PATH)
    add_sound_source!(s, region = 1, particle_velocity = f -> f)
    add_sound_source!(s, region = 2, particle_velocity = 1)
    add_sound_source!(s, region = 3, particle_velocity = FDPQV_PATH)
    add_sound_source!(s, coordinates = [1.0, 1.0, 1.0], pressure = f -> f)
    add_sound_source!(s, coordinates = [1.0, 1.0, 1.0], pressure = 1)
    add_sound_source!(s, coordinates = [1.0, 1.0, 1.0], pressure = FDPQV_PATH)
    add_sound_source!(s, coordinates = [[1.0, 1.0, 1.0], [1, 1, 1]],
        pressure = f -> f)
    add_sound_source!(s, region = 4, pressure = f -> f)
    add_sound_source!(s, region = [5, 6], pressure = 1)
    add_surface_material!(s, region = 7, specific_acoustic_impedance = f->f)
    add_surface_material!(s, region = 8, specific_acoustic_impedance = 1)
    add_surface_material!(s, region = 9,
        specific_acoustic_impedance = FDPQV_PATH)
    p = run_and_read(s, "workflow-all-inputs")
    @test size(p) == (s._ni_count, 20)
    @test all(isfinite, p)

    # quadratic elements, regions given as vectors
    s = new_simulation(Quadratic)
    set_frequency!(s, min = 10, max = 300, length = 10,
        sampling_density = Quadratic)
    load_mesh!(s, MESH_PATH)
    add_volume_material!(s, region = [1, 2, 3], density = 1,
        speed_of_sound = 1)
    add_surface_material!(s, region = [7, 8, 9],
        specific_acoustic_impedance = 1)
    add_sound_source!(s, coordinates = [1.0, 1.0, 1.0],
        volume_velocity = func)
    p = run_and_read(s, "workflow-quadratic")
    @test size(p) == (s._ni_count, 10)
    @test all(isfinite, p)

    # frequency by step and tables as material properties
    s = new_simulation(Linear)
    set_frequency!(s, min = 30, max = 100, step = 10)
    load_mesh!(s, MESH_PATH)
    add_volume_material!(s, region = 1, density = FDPQV_PATH,
        speed_of_sound = f -> f)
    add_volume_material!(s, region = 2, density = FDPQV_PATH,
        speed_of_sound = 1)
    add_volume_material!(s, region = 3, density = FDPQV_PATH,
        speed_of_sound = FDPQV_PATH)
    add_sound_source!(s, coordinates = [1.0, 1.0, 1.0],
        volume_velocity = func)
    p = run_and_read(s, "workflow-step")
    @test size(p) == (s._ni_count, 8)
    @test all(isfinite, p)
end

@testset "logarithmic frequencies" begin
    s = meshed_simulation()
    set_frequency!(s, min = 20, max = 200, length = 5,
        sampling_density = Logarithmic)
    add_volume_material!(s, region = 1:3, density = 1.21,
        speed_of_sound = 343)
    add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = 1)
    p = run_and_read(s, "logarithmic")
    @test size(p, 2) == 5
    @test all(isfinite, p)
end

end # @testset
