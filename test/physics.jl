# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# Properties that any correct solution of the Helmholtz equation has. They do
# not depend on reference data, so they catch errors in any part of the chain
# (Julia inputs, bindings, assembly, solver and output).

@testset "physics" begin

FREQUENCIES = [50.0, 80.0]

# air everywhere, and an absorbing surface so that the problem is not
# undamped
function damped_simulation(order = Linear; frequencies = FREQUENCIES)
    s = air_simulation(order, frequencies = frequencies)
    add_surface_material!(s, region = 6, specific_acoustic_impedance = 800)
    return s
end

@testset "pressure sources impose the pressure" begin
    for order in (Linear, Quadratic)
        s = damped_simulation(order)
        add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = 1)
        add_sound_source!(s, coordinates = [5, 0, 0], pressure = 2 + 1im)
        add_sound_source!(s, region = 4, pressure = f -> f * (1 + 1im))
        p = run_and_read(s, "pressure-imposed-$(Numav._is_quadratic(s))")
        @test p[node_at(s, [5, 0, 0]), :] ≈ [2 + 1im, 2 + 1im]
        for ni in nodes_of_surface_region(s, 4)
            @test p[ni, :] ≈ FREQUENCIES .* (1 + 1im)
        end
    end
end

@testset "overlapping pressure sources are averaged" begin
    s = damped_simulation()
    add_sound_source!(s, region = 1, pressure = 2)  # z = 0
    add_sound_source!(s, region = 2, pressure = 4)  # y = 0
    p = run_and_read(s, "pressure-averaged")
    nodes_1 = nodes_of_surface_region(s, 1)
    nodes_2 = nodes_of_surface_region(s, 2)
    shared = intersect(nodes_1, nodes_2)
    @test all(p[shared, :] .≈ 3)
    @test all(p[setdiff(nodes_1, shared), :] .≈ 2)
    @test all(p[setdiff(nodes_2, shared), :] .≈ 4)
end

@testset "linearity" begin
    function solve(q)
        s = damped_simulation()
        add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = q)
        add_sound_source!(s, region = 3, particle_velocity = 2q)
        return run_and_read(s, "linearity-$q")
    end
    p1 = solve(1)
    @test solve(3 - 2im) ≈ (3 - 2im) * p1
end

@testset "superposition" begin
    function solve(name; a = false, b = false, c = false)
        s = damped_simulation()
        a && add_sound_source!(s, coordinates = [0, 0, 0],
            volume_velocity = 1)
        b && add_sound_source!(s, coordinates = [5, 4, 3],
            volume_velocity = f -> 1im * f / 100)
        c && add_sound_source!(s, region = 3, particle_velocity = 0.01)
        return run_and_read(s, "superposition-" * name)
    end
    p_a = solve("a", a = true)
    p_b = solve("b", b = true)
    p_c = solve("c", c = true)
    p_abc = solve("abc", a = true, b = true, c = true)
    @test p_abc ≈ p_a + p_b + p_c
end

# The pressure at B due to a source at A equals the pressure at A due to the
# same source at B, even in a nonuniform medium with absorption.
@testset "reciprocity" begin
    a = [0.0, 0.0, 0.0]
    b = [5.0, 4.0, 3.0]
    function solve(source, name)
        s = meshed_simulation()
        set_frequency!(s, vector = FREQUENCIES)
        add_volume_material!(s, region = 1, density = 1.21,
            speed_of_sound = 343)
        add_volume_material!(s, region = 2, density = 3 + 0.5im,
            speed_of_sound = 120 + 10im)
        add_volume_material!(s, region = 3, density = f -> 2 + f / 100,
            speed_of_sound = 500)
        add_surface_material!(s, region = 1, specific_acoustic_impedance = 400)
        add_surface_material!(s, region = 8,
            specific_acoustic_impedance = f -> 1000 - 2im * f)
        add_sound_source!(s, coordinates = source, volume_velocity = 1)
        return s, run_and_read(s, "reciprocity-" * name)
    end
    (s, p_from_a) = solve(a, "a")
    (_, p_from_b) = solve(b, "b")
    @test p_from_a[node_at(s, b), :] ≈ p_from_b[node_at(s, a), :]
    # the test is meaningful only if the field is not symmetric itself
    @test !(p_from_a[node_at(s, a), :] ≈ p_from_b[node_at(s, b), :])
end

# Each column of the result belongs to its frequency, whatever their order.
@testset "order of frequencies" begin
    function solve(frequencies, name)
        s = damped_simulation(frequencies = frequencies)
        add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = 1)
        return run_and_read(s, "frequency-order-" * name)
    end
    p_up = solve([20.0, 50.0, 80.0], "up")
    p_down = solve([80.0, 50.0, 20.0], "down")
    p_single = solve([50.0], "single")
    @test p_down ≈ reverse(p_up, dims = 2)
    @test p_single[:, 1] ≈ p_up[:, 2]
end

# A number, a function and a table with the same values give the same result.
@testset "kinds of frequency-dependent quantity" begin
    table = joinpath(OUTPUT_DIR, "constant-table.txt")
    write(table, "0,343,0\n500,343,0\n")
    results = map((343, f -> 343, table)) do speed_of_sound
        s = meshed_simulation()
        set_frequency!(s, vector = FREQUENCIES)
        add_volume_material!(s, region = 1:3, density = 1.21,
            speed_of_sound = speed_of_sound)
        add_surface_material!(s, region = 6, specific_acoustic_impedance = 800)
        add_sound_source!(s, coordinates = [0, 0, 0], volume_velocity = 1)
        return run_and_read(s, "fdpq-kind-$(objectid(speed_of_sound))")
    end
    @test results[1] == results[2]
    @test results[1] ≈ results[3]
end

# At very low frequencies, a closed rigid cavity behaves as a lumped
# compliance: the pressure is uniform and |p| = ρ c² |Q| / (ω V). The
# relative error of this approximation is of the order of (k L)², about 1e-4
# here.
@testset "low-frequency limit: rigid cavity" begin
    (ρ, c, q, f) = (1.21, 343.0, 1e-3, 0.1)
    s = meshed_simulation()
    set_frequency!(s, vector = [f])
    add_volume_material!(s, region = 1:3, density = ρ, speed_of_sound = c)
    add_sound_source!(s, coordinates = [1, 2, 3], volume_velocity = q)
    p = run_and_read(s, "rigid-cavity")[:, 1]
    volume = sum(MESH_EVR_TO_VOLUME[evr] for evr in MESH_VOLUME_REGIONS)
    expected = ρ * c^2 * q / (2π * f * volume)
    @test all(isapprox.(abs.(p), expected, rtol = 1e-3))
    @test maximum(abs.(p)) / minimum(abs.(p)) < 1 + 1e-3
    # the pressure is in quadrature with the volume velocity
    @test all(abs.(real.(p)) .< 1e-3 * expected)
end

# At very low frequencies, if the whole boundary has the same pressure, the
# interior has it too (with a relative error of the order of (k L)²).
@testset "low-frequency limit: uniform boundary pressure" begin
    for order in (Linear, Quadratic)
        s = air_simulation(order, frequencies = [0.01])
        add_sound_source!(s, region = 1:6, pressure = 5 - 2im)
        p = run_and_read(s, "uniform-boundary-$(Numav._is_quadratic(s))")
        @test all(isapprox.(p, 5 - 2im, rtol = 1e-5))
    end
end

end # @testset
