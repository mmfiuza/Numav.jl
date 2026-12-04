# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

function _check_if_it_can_run(s::SimulationFemHelmholtz)
    _check_if_mesh_is_defined(s)
    _check_if_did_run(s)
    if isempty(s._hdf5_file_path)
        error("Result export path not defined." *
              " Call set_result_export_path! to do so.")
    end
    if !s._is_any_source_defined
        error("No sound source was defined." *
              " Call add_sound_source! to do so.")
    end
    if !s._is_freq_defined
        error("Simulation frequency was not defined." *
              " Call set_frequency! to do so.")
    end
    for evr in s._existing_evr
        if !haskey(s._evr_ivr_bimap, evr)
            error("Volume region $evr was not assigned." *
                  " Call add_volume_material! to do so.")
        end
    end
    return nothing
end

# Throws if a material property is zero or not finite at a simulated
# frequency. The C++ part divides by density, speed of sound and impedance,
# so these values would crash Julia instead of throwing an error. 0 Hz is
# skipped, because the C++ part does not solve it (the result is zero).
function _check_material_values(s::SimulationFemHelmholtz)
    function check(values, region_count, region_of, quantity, kind)
        for fi in 1:s._fi_count, ir in 1:region_count
            iszero(s._fi_to_freq[fi]) && continue
            value = values[ir, fi]
            if iszero(value) || !isfinite(value)
                throw(ArgumentError(
                    "The $quantity of $kind region $(region_of(ir)) is " *
                    "$value at $(s._fi_to_freq[fi]) Hz. It must be a " *
                    "finite nonzero number."
                ))
            end
        end
    end
    evr_of(ivr) = s._evr_ivr_bimap(ivr)
    esr_of(isri) = s._esr_isri_bimap(isri)
    check(s._ivr_to_density_values, s._ivr_count, evr_of,
        "density", "volume")
    check(s._ivr_to_soundspeed_values, s._ivr_count, evr_of,
        "speed of sound", "volume")
    check(s._isri_to_impedance_values, s._isri_count, esr_of,
        "specific acoustic impedance", "surface")
    return nothing
end

const _current_simulation = Ref{Union{SimulationFemHelmholtz,Nothing}}(nothing)
const _current_pressure_dataset = Ref{Union{Any, Nothing}}(nothing)
const _fi = Ref{Int}(0)

function _fi_increment()
    _fi[] += 1
    return _fi[]
end
function _fi_reset()
    _fi[] = 0
    return _fi[]
end

function _call_after_every_iteration()
    if !_disable_progress_bar
        _update_progress_bar()
    end
    s = _current_simulation[]
    pressure_dataset = _current_pressure_dataset[]
    _fi_increment()
    pressure_dataset[:, _fi[]] = s._x
    return nothing
end

function run!(s::SimulationFemHelmholtz)
    _check_if_it_can_run(s)

    _organize_volume_region_data!(s)
    _organize_impedance_region_data!(s)
    _organize_velocity_region_data!(s)
    _organize_pressure_region_data!(s)
    _write_pq_matrices(s)
    _check_material_values(s)

    file, pressure_dataset = _begin_hdf5_file(s)
    _write_simulation_inputs_to_hdf5_file(s, file)

    s._x = Vector{ComplexF64}(undef, s._ni_count)
    _current_simulation[] = s
    _current_pressure_dataset[] = pressure_dataset
    _fi_reset()

    _print_simulation_started()
    _print_start_time()
    if !_disable_progress_bar
        bar_tick_count = s._fi_to_freq[1] == 0.0 ? s._fi_count-1 : s._fi_count
        _create_progress_bar(bar_tick_count)
    end

    cpp_function::Ref{Function} =
    if _is_quadratic(s)
        _cpp_simulate_fem_helmholtz_tetrahedron_quadratic
    else
        _cpp_simulate_fem_helmholtz_tetrahedron_linear
    end
    cpp_function[](
        # freq vector
        s._fi_to_freq,
        s._fi_count,
        # mesh nodes
        s._ni_to_xyz,
        s._ni_count,
        # volume materials
        UInt64.(vec(s._vei_to_ni) .- 1),
        UInt64.(s._vei_to_ivr .- 1),
        s._vei_count,
        vec(s._ivr_to_density_values),
        vec(s._ivr_to_soundspeed_values),
        s._ivr_count,
        # surface materials
        UInt64.(vec(s._isei_to_ni) .- 1),
        UInt64.(s._isei_to_isri .- 1),
        s._isei_count,
        vec(s._isri_to_impedance_values),
        s._isri_count,
        # volume velocity
        UInt64.(s._vpi_to_ni .- 1),
        vec(s._vpi_to_volvel_values),
        s._vpi_count,
        # surface velocity
        UInt64.(vec(s._vsei_to_ni) .- 1),
        UInt64.(s._vsei_to_isrv .- 1),
        s._vsei_count,
        vec(s._isrv_to_velocity_values),
        s._isrv_count,
        # pressure
        UInt64.(s._pni_to_ni .- 1),
        s._pni_count,
        UInt64.(s._pvi_to_pni_count),
        vec(s._pvi_to_pressure_values),
        s._pvi_count,
        # export
        s._x,
        # other
        CxxWrap.@safe_cfunction(_call_after_every_iteration, Cvoid, ())
    )
    if isopen(file)
        close(file)
    end
    if !_disable_progress_bar
        _finish_progress_bar()
    end
    _print_finish_time()
    s._did_run = true
    return nothing
end
