# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# Shared constants and helper functions for the test files.

import HDF5
import LinearAlgebra

# input files
const MESH_PATH = joinpath(@__DIR__, "test1.bdf")
const FDPQV_PATH = joinpath(@__DIR__, "fdpqv.txt")

# Facts about test1.bdf (see test1.geo): a 5 m x 4 m x 3 m box (volume
# region 1) with two 1 m cubes inside it (volume regions 2 and 3). Surface
# regions 1 to 6 are the outer faces and 7 to 18 the faces of the cubes.
const MESH_VERTEX_COUNT = 42
const MESH_SURFACE_ELEMENT_COUNT = 72
const MESH_VOLUME_ELEMENT_COUNT = 172
const MESH_VOLUME_REGIONS = Set(1:3)
const MESH_SURFACE_REGIONS = Set(1:18)
const MESH_EVR_TO_VOLUME = Dict(1 => 58.0, 2 => 1.0, 3 => 1.0)
const MESH_ESR_TO_AREA = merge(
    Dict(1 => 20.0, 2 => 15.0, 3 => 12.0, 4 => 15.0, 5 => 12.0, 6 => 20.0),
    Dict(esr => 1.0 for esr in 7:18),
)

# results are written to a temporary directory, deleted when Julia exits
const OUTPUT_DIR = mktempdir()
output_path(name::AbstractString) = joinpath(OUTPUT_DIR, name * ".h5")

function new_simulation(order = Linear)
    return create_simulation(
        numerical_method = Fem,
        equation = Helmholtz,
        element_shape = Tetrahedron,
        element_order = order,
    )
end

function meshed_simulation(order = Linear)
    s = new_simulation(order)
    load_mesh!(s, MESH_PATH)
    return s
end

# A simulation with mesh, frequencies and air in all volume regions. It only
# lacks sound sources (and, optionally, surface materials) to be run.
function air_simulation(order = Linear; frequencies = [50.0, 80.0])
    s = meshed_simulation(order)
    set_frequency!(s, vector = frequencies)
    add_volume_material!(
        s, region = collect(MESH_VOLUME_REGIONS),
        density = 1.21, speed_of_sound = 343
    )
    return s
end

# Runs `s`, writing to a new file in OUTPUT_DIR, and returns the pressure
# matrix (one row per node, one column per frequency).
function run_and_read(s, name::AbstractString)
    path = output_path(name)
    set_result_export_path!(s, path)
    run!(s)
    return HDF5.h5read(path, "results/pressure")
end

# node index of the mesh vertex closest to `xyz`
node_at(s, xyz) = Numav._get_closest_node(s, xyz)

# node indices of all surface elements of a surface region
function nodes_of_surface_region(s, esr::Integer)
    seis = findall(==(esr), s._sei_to_esr)
    return sort(unique(vec(s._enis_sei_to_ni[:, seis])))
end

function tetrahedron_volume(s, vei::Integer)
    xyz = s._di_ni_to_xyz[:, s._eniv_vei_to_ni[1:4, vei]]
    edges = xyz[:, 2:4] .- xyz[:, 1]
    return abs(LinearAlgebra.det(edges)) / 6
end

function triangle_area(s, sei::Integer)
    xyz = s._di_ni_to_xyz[:, s._enis_sei_to_ni[1:3, sei]]
    return LinearAlgebra.norm(
        LinearAlgebra.cross(xyz[:, 2] - xyz[:, 1], xyz[:, 3] - xyz[:, 1])
    ) / 2
end

# true if `f()` throws an exception of type `T`. Used with @test_broken, for
# which @test_throws has no equivalent.
function throws(T::Type, f::Function)
    try
        f()
    catch e
        return e isa T
    end
    return false
end
