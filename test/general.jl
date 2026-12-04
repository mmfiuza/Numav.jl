# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

@testset "general" begin

result_path = "test1.h5"
mesh_path = "test1.bdf"
pqv = "pqv.txt"
func(x) = x

@test_throws ArgumentError create_simulation(
    numerical_method = Constant,
    equation = Helmholtz,
    element_shape = Tetrahedron,
    element_order = Linear
)
@test_throws ArgumentError create_simulation(
    numerical_method = Fem,
    equation = Constant,
    element_shape = Tetrahedron,
    element_order = Linear
)
@test_throws ArgumentError create_simulation(
    numerical_method = Fem,
    equation = Helmholtz,
    element_shape = Constant,
    element_order = Linear
)
@test_throws ArgumentError create_simulation(
    numerical_method = Fem,
    equation = Helmholtz,
    element_shape = Tetrahedron,
    element_order = Constant
)
create_simulation(
    numerical_method = Fem,
    equation = Helmholtz,
    element_shape = Tetrahedron,
    element_order = Linear
)
create_simulation(
    numerical_method = Fem,
    equation = Helmholtz,
    element_shape = Tetrahedron,
    element_order = Quadratic
)
s = create_simulation(
    numerical_method = Fem,
    equation = Helmholtz,
    element_shape = Tetrahedron,
    element_order = Linear
)
s_log = create_simulation(
    numerical_method = Fem,
    equation = Helmholtz,
    element_shape = Tetrahedron,
    element_order = Linear
)
set_frequency!(s_log, min=20, max=200, length=11, sampling_density=Logarithmic)
f_log = get_frequency_vector(s_log)
@test length(f_log) == 11
@test f_log[begin] == 20
@test f_log[end] == 200
@test all(f_log[2:end] ./ f_log[1:end-1] .≈ 10^(1/10))
@test_throws ErrorException run!(s)
@test_throws ArgumentError set_frequency!(s, vector=[1,2], max=100)
@test_throws ArgumentError set_frequency!(s, vector=[1,2], min=10)
@test_throws ArgumentError set_frequency!(s, vector=[1,2], length=1000)
@test_throws ArgumentError set_frequency!(s, vector=[1,2],
    sampling_density=Constant)
@test_throws ArgumentError set_frequency!(s, vector=[1,2], step=1)
@test_throws ArgumentError set_frequency!(s, min=20)
@test_throws ArgumentError set_frequency!(s, max=300, step=1, length=200)
@test_throws ArgumentError set_frequency!(s, max=300, step=1,
    sampling_density=Constant)
@test_throws ArgumentError set_frequency!(s, max=300,
    sampling_density=Tetrahedron)
@test_throws ArgumentError set_frequency!(s, max=300,
    sampling_density=Logarithmic)
@test_throws ArgumentError set_frequency!(s, min=0, max=300,
    sampling_density=Logarithmic)
set_frequency!(s, max=200)
@test_throws ErrorException set_frequency!(s, vector=[20,30])
load_mesh!(s, mesh_path)
@test_throws ErrorException load_mesh!(s, mesh_path)
@test_throws ErrorException run!(s)
@test_throws ErrorException add_volume_material!(s, region=999, density=1,
    speed_of_sound=1)
@test_throws UndefKeywordError add_volume_material!(s, region=1,
    speed_of_sound=1)
@test_throws UndefKeywordError add_volume_material!(s, region=1, density=1)
@test_throws UndefKeywordError add_volume_material!(s, region=1)
add_volume_material!(s, region=1, density=func, speed_of_sound=f->f)
add_volume_material!(s, region=2, density=func, speed_of_sound=1)
add_volume_material!(s, region=3, density=func, speed_of_sound=pqv)
@test_throws ArgumentError add_sound_source!(s, region=1,
    coordinates=[1.0, 1.0, 1.0], pressure=1)
@test_throws ArgumentError add_sound_source!(s, pressure=pqv)
@test_throws ArgumentError add_sound_source!(s, region=1, pressure=1,
    volume_velocity=1)
@test_throws ErrorException add_sound_source!(s, region=999, pressure=1)
@test_throws ArgumentError add_sound_source!(s, coordinates=[1.0, 1.0],
    pressure=1)
@test_throws ArgumentError add_sound_source!(s, coordinates=[[1,2],[1,1,1]],
    pressure=1)
add_sound_source!(s, coordinates=[1.0, 1.0, 1.0], volume_velocity=f->f)
add_sound_source!(s, coordinates=[1, 1, 1], volume_velocity=1)
add_sound_source!(s, coordinates=1:3, volume_velocity=pqv)
add_sound_source!(s, region=1, particle_velocity=f->f)
add_sound_source!(s, region=2, particle_velocity=1)
add_sound_source!(s, region=3, particle_velocity=pqv)
add_sound_source!(s, coordinates=[1.0, 1.0, 1.0], pressure=f->f)
add_sound_source!(s, coordinates=[1.0, 1.0, 1.0], pressure=1)
add_sound_source!(s, coordinates=[1.0, 1.0, 1.0], pressure=pqv)
add_sound_source!(s, coordinates=[[1.0, 1.0, 1.0], [1,1,1]], pressure=f->f)
add_sound_source!(s, coordinates=[[1.0, 1.0, 1.0], [1,1,1]], pressure=1)
add_sound_source!(s, coordinates=[[1.0, 1.0, 1.0], [1,1,1]], pressure=pqv)
add_sound_source!(s, region=4, pressure=f->f)
add_sound_source!(s, region=[5,6], pressure=1)
@test_throws UndefKeywordError add_surface_material!(s, region=7)
@test_throws ErrorException add_surface_material!(s, region=999,
    specific_acoustic_impedance=1)
add_surface_material!(s, region=7, specific_acoustic_impedance=f->f)
add_surface_material!(s, region=8, specific_acoustic_impedance=1)
add_surface_material!(s, region=9, specific_acoustic_impedance=pqv)
@test_throws ErrorException run!(s)
set_result_export_path!(s, result_path)
run!(s)
@test_throws ErrorException run!(s)

s = create_simulation(
    numerical_method = Fem,
    equation = Helmholtz,
    element_shape = Tetrahedron,
    element_order = Quadratic
)
set_frequency!(s, min=10, max=300, length=100, sampling_density=Quadratic)
load_mesh!(s, mesh_path)
add_volume_material!(s, region=[1,2,3], density=1, speed_of_sound=1)
add_surface_material!(s, region=[7,8,9], specific_acoustic_impedance=1)
add_sound_source!(s, coordinates=[1.0, 1.0, 1.0], volume_velocity=func)
set_result_export_path!(s, result_path)
run!(s)

s = create_simulation(
    numerical_method = Fem,
    equation = Helmholtz,
    element_shape = Tetrahedron,
    element_order = Linear
)
set_frequency!(s, min=30, max=100, step=2)
load_mesh!(s, mesh_path)
add_volume_material!(s, region=1, density=pqv, speed_of_sound=f->f)
add_volume_material!(s, region=2, density=pqv, speed_of_sound=1)
add_volume_material!(s, region=3, density=pqv, speed_of_sound=pqv)
add_sound_source!(s, coordinates=[1.0, 1.0, 1.0], volume_velocity=func)
set_result_export_path!(s, result_path)
run!(s)

s = create_simulation(
    numerical_method = Fem,
    equation = Helmholtz,
    element_shape = Tetrahedron,
    element_order = Linear
)
set_frequency!(s, vector=[20, 30, 50, 70, 110])
load_mesh!(s, mesh_path)
add_volume_material!(s, region=1, density=pqv, speed_of_sound=f->f)
add_volume_material!(s, region=2, density=pqv, speed_of_sound=1)
add_volume_material!(s, region=3, density=pqv, speed_of_sound=pqv)
add_sound_source!(s, coordinates=[1.0, 1.0, 1.0], volume_velocity=func)
set_result_export_path!(s, result_path)
run!(s)

# plot_pressure_field(result_path) # todo: bring this test back

@test Numav._is_dark_theme(Dark) == true
@test Numav._is_dark_theme(Light) == false
@test Numav._is_dark_theme(Automatic) isa Bool
@test_throws ArgumentError Numav._is_dark_theme(Tetrahedron)
@test_throws MethodError Numav._is_dark_theme(:dark)
@test Numav._read_cmd_output(`numav-nonexistent-command`) == ""

p = 3.0 + 4.0im
for (quantity, value) in [
    (Magnitude, 5.0),
    (RMS, 5.0/sqrt(2)),
    (SPL, 20*log10(5.0/(sqrt(2)*20e-6))),
    (RealPart, 3.0),
    (ImaginaryPart, 4.0),
    (Phase, atan(4.0, 3.0)),
]
    (f, label) = Numav._pressure_quantity(quantity)
    @test f(p) ≈ value
    @test !isempty(label)
end
@test_throws ArgumentError Numav._pressure_quantity(Tetrahedron)

end # @testset
