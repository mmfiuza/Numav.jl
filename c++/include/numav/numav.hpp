// Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

#pragma once

#include <cstdint>
#include <complex>

namespace numav {

    // type aliases
    using Float = double;
    using Cmplx = typename std::complex<Float>;

    enum class ElementShape : uint64_t {
        TETRAHEDRON
    };

    enum class ElementOrder : uint64_t {
        LINEAR,
        QUADRATIC
    };

    template<ElementShape S, ElementOrder O>
    void simulate_fem_helmholtz(
        // freq vector
        const Float* const fi_to_freq,
        const uint64_t fi_count,
        // mesh nodes
        const Float* const di_ni_to_xyz,
        const uint64_t ni_count,
        // volume materials
        const uint64_t* const eniv_vei_to_ni,
        const uint64_t* const vei_to_ivr,
        const uint64_t vei_count,
        const Cmplx* const ivr_fi_to_density,
        const Cmplx* const ivr_fi_to_soundspeed,
        const uint64_t ivr_count,
        // surface materials
        const uint64_t* const enis_seii_to_ni,
        const uint64_t* const seii_to_isri,
        const uint64_t seii_count,
        const Cmplx* const isri_fi_to_impedance,
        const uint64_t isri_count,
        // volume velocity
        const uint64_t* const vpi_to_ni,
        const Cmplx* const vpi_fi_to_volvel,
        const uint64_t vpi_count,
        // surface velocity
        const uint64_t* const enis_seiv_to_ni,
        const uint64_t* const seiv_to_isrv,
        const uint64_t seiv_count,
        const Cmplx* const isrv_fi_to_velocity,
        const uint64_t isrv_count,
        // pressure
        const uint64_t* const pni_to_ni,
        const uint64_t pni_count,
        const uint64_t* const pvi_to_pni_count,
        const Cmplx* const pvi_fi_to_pressure,
        const uint64_t pvi_count,
        // export
        Cmplx* const x,
        // other
        void (*call_after_every_iteration)()
    );

} // namespace numav
