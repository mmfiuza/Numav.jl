# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# load_mesh! and the mesh data structures it creates

@testset "mesh" begin

@testset "counts and regions" begin
    s = meshed_simulation(Linear)
    @test s._is_mesh_defined
    @test s._ni_count == MESH_VERTEX_COUNT
    @test s._sei_count == MESH_SURFACE_ELEMENT_COUNT
    @test s._vei_count == MESH_VOLUME_ELEMENT_COUNT
    @test size(s._di_ni_to_xyz) == (3, MESH_VERTEX_COUNT)
    @test size(s._enis_sei_to_ni) == (3, MESH_SURFACE_ELEMENT_COUNT)
    @test size(s._eniv_vei_to_ni) == (4, MESH_VOLUME_ELEMENT_COUNT)
    @test s._existing_evr == MESH_VOLUME_REGIONS
    @test s._existing_esr == MESH_SURFACE_REGIONS
    @test Set(s._vei_to_evr) == MESH_VOLUME_REGIONS
    @test Set(s._sei_to_esr) == MESH_SURFACE_REGIONS
    @test all(1 .<= s._enis_sei_to_ni .<= s._ni_count)
    @test all(1 .<= s._eniv_vei_to_ni .<= s._ni_count)
end

@testset "coordinates" begin
    s = meshed_simulation(Linear)
    # GRID lines in both fixed-point ("1.000000") and exponent ("0.00E+00")
    # notation
    @test s._di_ni_to_xyz[:, 1] == [1.0, 1.0, 2.0]
    @test s._di_ni_to_xyz[:, 18] == [0.0, 0.0, 0.0]
    @test s._di_ni_to_xyz[:, 23] == [5.0, 4.0, 3.0]
    @test all(0 .<= s._di_ni_to_xyz[1, :] .<= 5)
    @test all(0 .<= s._di_ni_to_xyz[2, :] .<= 4)
    @test all(0 .<= s._di_ni_to_xyz[3, :] .<= 3)
end

# If the reader misplaced a node or an element, these sums would be wrong.
@testset "geometry: volumes and areas of the regions" begin
    s = meshed_simulation(Linear)
    @test all(vei -> tetrahedron_volume(s, vei) > 0, 1:s._vei_count)
    for (evr, volume) in MESH_EVR_TO_VOLUME
        veis = findall(==(evr), s._vei_to_evr)
        @test sum(vei -> tetrahedron_volume(s, vei), veis) ≈ volume
    end
    @test all(sei -> triangle_area(s, sei) > 0, 1:s._sei_count)
    for (esr, area) in MESH_ESR_TO_AREA
        seis = findall(==(esr), s._sei_to_esr)
        @test sum(sei -> triangle_area(s, sei), seis) ≈ area
    end
end

@testset "quadratic elements: mid-edge nodes" begin
    lin = meshed_simulation(Linear)
    s = meshed_simulation(Quadratic)
    @test size(s._eniv_vei_to_ni) == (10, MESH_VOLUME_ELEMENT_COUNT)
    @test size(s._enis_sei_to_ni) == (6, MESH_SURFACE_ELEMENT_COUNT)
    # the vertices are the same as in the linear mesh
    @test s._eniv_vei_to_ni[1:4, :] == lin._eniv_vei_to_ni
    @test s._enis_sei_to_ni[1:3, :] == lin._enis_sei_to_ni
    @test s._di_ni_to_xyz[:, 1:MESH_VERTEX_COUNT] == lin._di_ni_to_xyz

    # one new node per edge of the mesh
    edges = Set{Tuple{Int,Int}}()
    for vei in 1:s._vei_count, a in 1:4, b in a+1:4
        (n1, n2) = minmax(s._eniv_vei_to_ni[a, vei], s._eniv_vei_to_ni[b, vei])
        push!(edges, (n1, n2))
    end
    @test s._ni_count == MESH_VERTEX_COUNT + length(edges)
    @test size(s._di_ni_to_xyz, 2) == s._ni_count

    # each mid-edge node is in the middle of its edge
    pairs_vol = ((1,2), (1,3), (1,4), (2,3), (2,4), (3,4))
    pairs_sfc = ((1,2), (1,3), (2,3))
    midpoint(n1, n2) = (s._di_ni_to_xyz[:, n1] + s._di_ni_to_xyz[:, n2]) / 2
    @test all(
        s._di_ni_to_xyz[:, s._eniv_vei_to_ni[4 + i, vei]] ≈
            midpoint(s._eniv_vei_to_ni[a, vei], s._eniv_vei_to_ni[b, vei])
        for vei in 1:s._vei_count for (i, (a, b)) in enumerate(pairs_vol)
    )
    @test all(
        s._di_ni_to_xyz[:, s._enis_sei_to_ni[3 + i, sei]] ≈
            midpoint(s._enis_sei_to_ni[a, sei], s._enis_sei_to_ni[b, sei])
        for sei in 1:s._sei_count for (i, (a, b)) in enumerate(pairs_sfc)
    )
    # all mid-edge nodes are new nodes, and no node is left unused
    @test all(s._eniv_vei_to_ni[5:10, :] .> MESH_VERTEX_COUNT)
    @test Set(vec(s._eniv_vei_to_ni)) == Set(1:s._ni_count)
end

@testset ".nas extension" begin
    path = joinpath(mktempdir(), "mesh.nas")
    cp(MESH_PATH, path)
    s = new_simulation()
    load_mesh!(s, path)
    @test s._ni_count == MESH_VERTEX_COUNT
end

@testset "errors" begin
    s = new_simulation()
    @test_throws ErrorException load_mesh!(s, "nonexistent.bdf")
    @test_throws ArgumentError load_mesh!(s, "mesh.msh")
    @test_throws ArgumentError load_mesh!(s, "mesh")
    @test !s._is_mesh_defined
    # a failed load does not prevent a later one
    load_mesh!(s, MESH_PATH)
    @test s._ni_count == MESH_VERTEX_COUNT
    # the mesh can be loaded only once
    @test_throws ErrorException load_mesh!(s, MESH_PATH)
    @test s._ni_count == MESH_VERTEX_COUNT
end

@testset "closest node" begin
    s = meshed_simulation(Linear)
    @test all(node_at(s, s._di_ni_to_xyz[:, ni]) == ni for ni in 1:s._ni_count)
    # a point near a node, and integer coordinates
    @test node_at(s, [0.1, -0.1, 0.05]) == 18
    @test node_at(s, [5, 4, 3]) == 23
    # Points outside the domain are snapped to the closest node (see the
    # to-do list in contributing.md). Non-finite coordinates are rejected by
    # add_sound_source! (see sources.jl).
    @test node_at(s, [100.0, 100.0, 100.0]) == 23
end

end # @testset
