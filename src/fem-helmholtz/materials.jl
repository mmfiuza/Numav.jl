# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

export
    add_volume_material!,
    add_surface_material!,
    add_sound_source!

function _check_if_esr_is_valid(s::SimulationFemHelmholtz, esr::Integer)
    if !(esr in s._existing_esr)
        error("Region $esr not found in mesh file.")
    end
    if (haskey(s._esr_isri_bimap, esr) ||
        haskey(s._esr_isrv_bimap, esr) ||
        haskey(s._esr_isrp_bimap, esr)
    )
        error("Region $esr already assigned.")
    end
    return nothing
end

# Functions that take a list of regions or points check all of them before
# changing the simulation, so that an invalid item leaves it untouched.

_as_list(x) = x isa AbstractVector ? x : [x]

function _check_if_regions_are_unique(regions)
    seen = Set{Int}()
    for r in regions
        if r in seen
            throw(ArgumentError("Region $r repeated in `region`."))
        end
        push!(seen, r)
    end
    return nothing
end

function _check_if_evr_is_valid(s::SimulationFemHelmholtz, evr::Integer)
    if !(evr in s._existing_evr)
        error("Region $evr not found in mesh file.")
    end
    if haskey(s._evr_ivr_bimap, evr)
        error("Region $evr already assigned.")
    end
    return nothing
end

function add_volume_material!(
    s::SimulationFemHelmholtz;
    region::Union{Integer, AbstractVector{<:Integer}},
    density::Fdpq,
    speed_of_sound::Fdpq
)
    regions = _as_list(region)
    isempty(regions) && return nothing
    _check_if_mesh_is_defined(s)
    _check_if_did_run(s)
    _check_if_regions_are_unique(regions)
    for evr in regions
        _check_if_evr_is_valid(s, evr)
    end
    density_func::Function = _fdpq_to_function(density)
    soundspeed_func::Function = _fdpq_to_function(speed_of_sound)

    for evr in regions
        s._ivr_count += 1
        s._evr_ivr_bimap[evr] = s._ivr_count
        push!(s._ivr_to_density_func, density_func)
        push!(s._ivr_to_soundspeed_func, soundspeed_func)
    end
    return nothing
end

function add_surface_material!(
    s::SimulationFemHelmholtz;
    region::Union{Integer, AbstractVector{<:Integer}},
    specific_acoustic_impedance::Fdpq
)
    regions = _as_list(region)
    isempty(regions) && return nothing
    _check_if_mesh_is_defined(s)
    _check_if_did_run(s)
    _check_if_regions_are_unique(regions)
    for esr in regions
        _check_if_esr_is_valid(s, esr)
    end
    impedance_func::Function = _fdpq_to_function(specific_acoustic_impedance)

    for esr in regions
        s._isri_count += 1
        s._esr_isri_bimap[esr] = s._isri_count
        push!(s._isri_to_impedance_func, impedance_func)
    end
    return nothing
end

# Checks the arguments of add_sound_source! for a single point or region.
function _check_sound_source_arguments(
    coordinates, region, volume_velocity, particle_velocity, pressure
)
    if isnothing(coordinates) && isnothing(region)
        throw(ArgumentError(
            "`coordinates` and `region` not defined"
        ))
    end
    if !isnothing(coordinates) && !isnothing(region)
        throw(ArgumentError(
            "`coordinates` and `region` defined simultaneously"
        ))
    end
    fdpq_count = count(
        !isnothing, (volume_velocity, particle_velocity, pressure)
    )
    if fdpq_count == 0
        throw(ArgumentError(
            "`volume_velocity`, `particle_velocity` and `pressure` not defined"
        ))
    end
    if fdpq_count > 1
        throw(ArgumentError(
            "`volume_velocity`, `particle_velocity` or `pressure` defined " *
            "simultaneously"
        ))
    end
    if !isnothing(coordinates) && length(coordinates) != 3
        throw(ArgumentError(
            "x,y,z coordinates do not have 3 components"
        ))
    end
    if !isnothing(coordinates) && !all(isfinite, coordinates)
        throw(ArgumentError(
            "x,y,z coordinates must be finite numbers"
        ))
    end
    if !isnothing(volume_velocity) && !isnothing(region)
        throw(ArgumentError(
            "`volume_velocity` and `region` defined simultaneously"
        ))
    end
    if !isnothing(particle_velocity) && !isnothing(coordinates)
        throw(ArgumentError(
            "`particle_velocity` and `coordinates` defined simultaneously"
        ))
    end
    return nothing
end

function add_sound_source!(
    s::SimulationFemHelmholtz;
    coordinates::Union{
        AbstractVector{<:Real},
        AbstractVector{<:AbstractVector{<:Real}},
        Nothing
    } = nothing,
    region::Union{
        Integer,
        AbstractVector{<:Integer},
        Nothing
    } = nothing,
    volume_velocity::Union{Fdpq, Nothing} = nothing,
    particle_velocity::Union{Fdpq, Nothing} = nothing,
    pressure::Union{Fdpq, Nothing} = nothing
)
    # one (point, region) pair per source, with `nothing` in the unused one
    points = coordinates isa AbstractVector{<:AbstractVector} ?
        coordinates : [coordinates]
    regions = _as_list(region)
    sources = [(c, r) for c in points for r in regions]
    isempty(sources) && return nothing

    # check everything before changing the simulation
    for (c, r) in sources
        _check_sound_source_arguments(
            c, r, volume_velocity, particle_velocity, pressure
        )
    end
    _check_if_mesh_is_defined(s)
    _check_if_did_run(s)
    if !isnothing(region)
        _check_if_regions_are_unique(regions)
        for esr in regions
            _check_if_esr_is_valid(s, esr)
        end
    end
    fdpq = something(volume_velocity, particle_velocity, pressure)
    func::Function = _fdpq_to_function(fdpq)

    for (c, r) in sources
        if !isnothing(volume_velocity)
            push!(s._vpi_to_volvel_func, func)
            push!(s._vpi_to_ni, _get_closest_node(s, c))
            s._vpi_count += 1
        elseif !isnothing(particle_velocity)
            push!(s._isrv_to_velocity_func, func)
            s._isrv_count += 1
            s._esr_isrv_bimap[r] = s._isrv_count
        elseif !isnothing(c)
            push!(s._ppi_to_pressure_func, func)
            push!(s._ppi_to_ni, _get_closest_node(s, c))
            s._ppi_count += 1
        else
            push!(s._isrp_to_pressure_func, func)
            s._isrp_count += 1
            s._esr_isrp_bimap[r] = s._isrp_count
        end
    end
    s._is_any_source_defined = true
    return nothing
end
