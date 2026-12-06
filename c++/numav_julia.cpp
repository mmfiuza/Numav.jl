// Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

#include "jlcxx/jlcxx.hpp"
#include "jlcxx/functions.hpp"
#include "numav/numav.hpp"

namespace {

template<numav::ElementShape S, numav::ElementOrder O>
void wrapped_simulate_fem_helmholtz(
    // freq vector
    const numav::Float* const fi_to_freq,
    const uint64_t fi_count,
    // mesh nodes
    const numav::Float* const di_ni_to_xyz,
    const uint64_t ni_count,
    // volume materials
    const uint64_t* const eniv_vei_to_ni,
    const uint64_t* const vei_to_ivr,
    const uint64_t vei_count,
    const numav::Cmplx* const ivr_fi_to_density,
    const numav::Cmplx* const ivr_fi_to_soundspeed,
    const uint64_t ivr_count,
    // surface materials
    const uint64_t* const enis_seii_to_ni,
    const uint64_t* const seii_to_isri,
    const uint64_t seii_count,
    const numav::Cmplx* const isri_fi_to_impedance,
    const uint64_t isri_count,
    // volume velocity
    const uint64_t* const vpi_to_ni,
    const numav::Cmplx* const vpi_fi_to_volvel,
    const uint64_t vpi_count,
    // surface velocity
    const uint64_t* const enis_seiv_to_ni,
    const uint64_t* const seiv_to_isrv,
    const uint64_t seiv_count,
    const numav::Cmplx* const isrv_fi_to_velocity,
    const uint64_t isrv_count,
    // pressure
    const uint64_t* const pni_to_ni,
    const uint64_t pni_count,
    const uint64_t* const pvi_to_pni_count,
    const numav::Cmplx* const pvi_fi_to_pressure,
    const uint64_t pvi_count,
    // export
    numav::Cmplx* const x,
    // other
    jlcxx::SafeCFunction call_after_every_iteration_safe
) {
    void (*call_after_every_iteration)() =
        jlcxx::make_function_pointer<void()>(call_after_every_iteration_safe);

    numav::simulate_fem_helmholtz<S, O>(
        fi_to_freq, fi_count,
        di_ni_to_xyz, ni_count,
        eniv_vei_to_ni, vei_to_ivr, vei_count,
        ivr_fi_to_density, ivr_fi_to_soundspeed, ivr_count,
        enis_seii_to_ni, seii_to_isri, seii_count,
        isri_fi_to_impedance, isri_count,
        vpi_to_ni, vpi_fi_to_volvel, vpi_count,
        enis_seiv_to_ni, seiv_to_isrv, seiv_count,
        isrv_fi_to_velocity, isrv_count,
        pni_to_ni, pni_count,
        pvi_to_pni_count, pvi_fi_to_pressure, pvi_count,
        x,
        call_after_every_iteration
    );
}

} // anonymous namespace

JLCXX_MODULE define_julia_module(jlcxx::Module& mod)
{
    mod.method("_cpp_simulate_fem_helmholtz_tetrahedron_linear",
        &wrapped_simulate_fem_helmholtz<
            numav::ElementShape::TETRAHEDRON,
            numav::ElementOrder::LINEAR
        >
    );
    mod.method("_cpp_simulate_fem_helmholtz_tetrahedron_quadratic",
        &wrapped_simulate_fem_helmholtz<
            numav::ElementShape::TETRAHEDRON,
            numav::ElementOrder::QUADRATIC
        >
    );
}
