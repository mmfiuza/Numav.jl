# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

function _organize_velocity_region_data!(s::SimulationFemHelmholtz)
    s._seiv_count = 0
    for sei in 1:s._sei_count
        if haskey(s._esr_isrv_bimap, s._sei_to_esr[sei])
            s._seiv_count += 1
        end
    end

    s._enis_seiv_to_ni = Matrix{Int}(undef, _enis_count(s), s._seiv_count)
    s._seiv_to_isrv = Vector{Int}(undef, s._seiv_count)
    seiv = 0
    for sei in 1:s._sei_count
        if haskey(s._esr_isrv_bimap, s._sei_to_esr[sei])
            seiv += 1
            s._enis_seiv_to_ni[:, seiv] = s._enis_sei_to_ni[:, sei]
            s._seiv_to_isrv[seiv] = s._esr_isrv_bimap[s._sei_to_esr[sei]]
        end
    end
    return nothing
end

function _organize_pressure_region_data!(s::SimulationFemHelmholtz)
    s._seip_count = 0
    for sei in 1:s._sei_count
        if haskey(s._esr_isrp_bimap, s._sei_to_esr[sei])
            s._seip_count += 1
        end
    end

    s._enis_seip_to_ni = Matrix{Int}(undef, _enis_count(s), s._seip_count)
    s._seip_to_isrp = Vector{Int}(undef, s._seip_count)
    seip = 0
    for sei in 1:s._sei_count
        if haskey(s._esr_isrp_bimap, s._sei_to_esr[sei])
            seip += 1
            s._enis_seip_to_ni[:, seip] = s._enis_sei_to_ni[:, sei]
            s._seip_to_isrp[seip] = s._esr_isrp_bimap[s._sei_to_esr[sei]]
        end
    end

    # create vector of ni sets
    ni_sets::Vector{Set{Int}} = [Set{Int}() for _ in 1:s._isrp_count]
    for seip in 1:s._seip_count
        ni = s._enis_seip_to_ni[:, seip]
        isrp::Int = s._seip_to_isrp[seip]
        push!(ni_sets[isrp], ni...)
    end
    for ppi in 1:s._ppi_count
        ni::Int = s._ppi_to_ni[ppi]
        push!(ni_sets, Set{Int}(ni))
    end

    ni_to_set_idxs = Dict{Int,Vector{Int}}()
    for (idx, set) in enumerate(ni_sets)
        for ni in set
            push!(get!(ni_to_set_idxs, ni, Int[]), idx)
        end
    end

    # group nis by their exact "membership signature" (which sets contain them)
    signature_to_ni = Dict{Vector{Int},Vector{Int}}()
    for (ni, idxs) in ni_to_set_idxs
        sig = sort(idxs)
        push!(get!(signature_to_ni, sig, Int[]), ni)
    end
    sorted_sigs = sort(collect(keys(signature_to_ni)))

    s._pvi_count = length(sorted_sigs)
    s._pvi_to_pressure_func = Vector{Function}(undef, s._pvi_count)
    s._pvi_to_pni_count = Vector{Int}(undef, s._pvi_count)
    s._pni_to_ni = Int[]

    pvi = 0
    for sig in sorted_sigs
        pvi += 1
        nis = signature_to_ni[sig]

        funcs::Vector{Function} = Function[]
        for idx in sig
            if idx <= s._isrp_count
                push!(funcs, s._isrp_to_pressure_func[idx])
            else
                ppi = idx - s._isrp_count
                push!(funcs, s._ppi_to_pressure_func[ppi])
            end
        end

        func_count = length(funcs)
        s._pvi_to_pressure_func[pvi] = (freq) ->
            sum(f(freq) for f in funcs) / func_count

        s._pvi_to_pni_count[pvi] = length(nis)

        append!(s._pni_to_ni, sort(nis))
    end
    s._pni_count = length(s._pni_to_ni)

    return nothing
end

function _organize_volume_region_data!(s::SimulationFemHelmholtz)
    s._vei_to_ivr = Vector{Int}(undef, s._vei_count)
    for vei in 1:s._vei_count
        s._vei_to_ivr[vei] = s._evr_ivr_bimap[s._vei_to_evr[vei]]
    end
    return nothing
end

function _organize_impedance_region_data!(s::SimulationFemHelmholtz)
    s._seii_count = 0
    for sei in 1:s._sei_count
        if haskey(s._esr_isri_bimap, s._sei_to_esr[sei])
            s._seii_count += 1
        end
    end

    s._enis_seii_to_ni = Matrix{Int}(undef, _enis_count(s), s._seii_count)
    s._seii_to_isri = Vector{Int}(undef, s._seii_count)
    seii = 0
    for sei in 1:s._sei_count
        if haskey(s._esr_isri_bimap, s._sei_to_esr[sei])
            seii += 1
            s._enis_seii_to_ni[:, seii] = s._enis_sei_to_ni[:, sei]
            s._seii_to_isri[seii] = s._esr_isri_bimap[s._sei_to_esr[sei]]
        end
    end
    return nothing
end

function _write_fdpq_matrices(s::SimulationFemHelmholtz)
    # _ivr_fi_to_density
    s._ivr_fi_to_density::Matrix{ComplexF64} =
        Matrix{ComplexF64}(undef, s._ivr_count, s._fi_count)
    for fi in 1:s._fi_count
        for ivr in 1:s._ivr_count
            s._ivr_fi_to_density[ivr, fi] = 
                s._ivr_to_density_func[ivr](s._fi_to_freq[fi])
        end
    end
    
    # _ivr_fi_to_soundspeed
    s._ivr_fi_to_soundspeed::Matrix{ComplexF64} =
        Matrix{ComplexF64}(undef, s._ivr_count, s._fi_count)
    for ivr in 1:s._ivr_count
        for fi in 1:s._fi_count
            s._ivr_fi_to_soundspeed[ivr, fi] =
                s._ivr_to_soundspeed_func[ivr](s._fi_to_freq[fi])
        end
    end

    # _isri_fi_to_impedance
    s._isri_fi_to_impedance::Matrix{ComplexF64} =
        Matrix{ComplexF64}(undef, s._isri_count, s._fi_count)
    for isri in 1:s._isri_count
        for fi in 1:s._fi_count
            s._isri_fi_to_impedance[isri, fi] =
                s._isri_to_impedance_func[isri](s._fi_to_freq[fi])
        end
    end

    # _isrv_fi_to_velocity
    s._isrv_fi_to_velocity::Matrix{ComplexF64} =
        Matrix{ComplexF64}(undef, s._isrv_count, s._fi_count)
    for isrv in 1:s._isrv_count
        for fi in 1:s._fi_count
            s._isrv_fi_to_velocity[isrv, fi] =
                s._isrv_to_velocity_func[isrv](s._fi_to_freq[fi])
        end
    end

    # _vpi_fi_to_volvel
    s._vpi_fi_to_volvel::Matrix{ComplexF64} =
        Matrix{ComplexF64}(undef, s._vpi_count, s._fi_count)
    for vpi in 1:s._vpi_count
        for fi in 1:s._fi_count
            s._vpi_fi_to_volvel[vpi, fi] =
                s._vpi_to_volvel_func[vpi](s._fi_to_freq[fi])
        end
    end

    # _pvi_fi_to_pressure
    s._pvi_fi_to_pressure::Matrix{ComplexF64} =
        Matrix{ComplexF64}(undef, s._pvi_count, s._fi_count)
    for pvi in 1:s._pvi_count
        for fi in 1:s._fi_count
            s._pvi_fi_to_pressure[pvi, fi] =
                s._pvi_to_pressure_func[pvi](s._fi_to_freq[fi])
        end
    end

    return nothing
end
