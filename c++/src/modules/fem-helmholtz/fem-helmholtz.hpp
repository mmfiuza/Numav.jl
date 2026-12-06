// Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

#pragma once

#include <memory>
#include <array>
#include <fstream>
#include <optional>

#include "modules/fem-helmholtz/compile-options.hpp"

#include "Eigen/Eigen"
#include "Eigen/OrderingMethods"
#include "SafePtr.hpp"

namespace numav {

// type aliases
inline constexpr Float operator"" _F(unsigned long long v) noexcept {
    return static_cast<Float>(v);
}
inline constexpr Float operator"" _F(long double v) noexcept {
    return static_cast<Float>(v);
}

// constants
constexpr Float PI = 3.14159265358979323846_F;
constexpr uint64_t DIM = 3UL; // dimension count in space
constexpr Cmplx PENALTY_METHOD_CONSTANT = Cmplx(1e12_F, 0_F);

template<ElementShape S, ElementOrder O>
constexpr uint64_t ENIS_COUNT = [] {
    if constexpr (O == ElementOrder::LINEAR) { return 3UL; }
    if constexpr (O == ElementOrder::QUADRATIC) { return 6UL; }
    return 0UL;
}();

template<ElementShape S, ElementOrder O>
constexpr uint64_t EXTRA_ENIS_COUNT = [] {
    return ENIS_COUNT<S,O> - ENIS_COUNT<S,ElementOrder::LINEAR>;
}();

template<ElementShape S, ElementOrder O>
constexpr uint64_t ENIV_COUNT = [] {
    if constexpr (O == ElementOrder::LINEAR) { return 4UL;  }
    if constexpr (O == ElementOrder::QUADRATIC) { return 10UL; }
    return 0UL;
}();

template<ElementShape S, ElementOrder O>
constexpr uint64_t EXTRA_ENIV_COUNT = [] {
    return ENIV_COUNT<S,O> - ENIV_COUNT<S,ElementOrder::LINEAR>;
}();

template<ElementShape S, ElementOrder O>
class SimulationFemHelmholtz {
public:
    SimulationFemHelmholtz();
    ~SimulationFemHelmholtz();
    SimulationFemHelmholtz(const SimulationFemHelmholtz&) = delete;
    SimulationFemHelmholtz& operator=(const SimulationFemHelmholtz&) = delete;
    SimulationFemHelmholtz(SimulationFemHelmholtz&&) noexcept;
    SimulationFemHelmholtz& operator=(SimulationFemHelmholtz&&) noexcept;

    void _allocate_a();
    void _allocate_b();
    void _assemble_fip_for_point_velocity();
    void _assemble_fip_for_sfc_velocity();
    void _assemble_fip_for_sfc_impedance();
    void _assemble_fip_for_vol_elements();
    void _assemble_fip_for_pressure();
    void _assemble_fips();
    void _solve_systems();
    void _clear_data_not_used_in_freq_iterations();
    #if NUMAV_SYSTEM_SOLVER == NUMAV_INTERNAL
        void _define_sparsity_pattern_using_internal_solver();
        void _solve_using_internal_solver();
    #elif NUMAV_SYSTEM_SOLVER == NUMAV_EIGEN
        void _define_sparsity_pattern_using_eigen_solver();
        void _solve_using_eigen_solver();
    #elif NUMAV_SYSTEM_SOLVER == NUMAV_ONEMKL
        void _define_sparsity_pattern_using_onemkl_solver();
        void _solve_using_onemkl_solver();
        void _terminate_onemkl_solver();
    #elif NUMAV_SYSTEM_SOLVER == NUMAV_MUMPS
        void _define_sparsity_pattern_using_mumps_solver();
        void _solve_using_mumps_solver();
        void _terminate_mumps_solver();
    #endif
    
    fz::SafePtr<const Float> _fi_to_freq;

    fz::SafePtr<const std::array<Float, DIM>> _ni_to_di_to_xyz;

    fz::SafePtr<const std::array<uint64_t, ENIV_COUNT<S,O>>> _vei_to_eniv_to_ni;
    fz::SafePtr<const uint64_t> _vei_to_ivr;
    fz::SafePtr<const Cmplx> _ivr_fi_to_density;
    fz::SafePtr<const Cmplx> _ivr_fi_to_soundspeed;

    fz::SafePtr<const std::array<uint64_t, ENIS_COUNT<S,O>>>
        _seii_to_enis_to_ni;
    fz::SafePtr<const uint64_t> _seii_to_isri;
    fz::SafePtr<const Cmplx> _isri_fi_to_impedance;

    fz::SafePtr<const uint64_t> _vpi_to_ni;
    fz::SafePtr<const Cmplx> _vpi_fi_to_volvel;

    fz::SafePtr<const std::array<uint64_t, ENIS_COUNT<S,O>>>
        _seiv_to_enis_to_ni;
    fz::SafePtr<const uint64_t> _seiv_to_isrv;
    fz::SafePtr<const Cmplx> _isrv_fi_to_velocity;
    
    fz::SafePtr<const uint64_t> _pni_to_ni;
    fz::SafePtr<const uint64_t> _pvi_to_pni_count;
    fz::SafePtr<const Cmplx> _pvi_fi_to_pressure;

    fz::SafePtr<std::pair<uint64_t, uint64_t>> _nzi_to_ni_pair;
    fz::SafePtr<fz::SafePtr<Float>> _ivr_to_mnzi_to_stif_fip;
    fz::SafePtr<fz::SafePtr<Float>> _ivr_to_mnzi_to_mass_fip;
    fz::SafePtr<fz::SafePtr<Cmplx*>> _ivr_to_mnzi_to_ptr_in_a;
    fz::SafePtr<fz::SafePtr<Float>> _isri_to_mnzi_to_damp_fip;
    fz::SafePtr<fz::SafePtr<Cmplx*>> _isri_to_mnzi_to_ptr_in_a;
    fz::SafePtr<Cmplx*> _vpi_to_ptr_in_b;
    fz::SafePtr<fz::SafePtr<Float>> _isrv_to_mnzi_to_forc_fip;
    fz::SafePtr<fz::SafePtr<Cmplx*>> _isrv_to_mnzi_to_ptr_in_b;
    fz::SafePtr<fz::SafePtr<Cmplx*>> _pvi_to_mnzi_to_ptr_in_a;
    fz::SafePtr<fz::SafePtr<Cmplx*>> _pvi_to_mnzi_to_ptr_in_b;
    fz::SafePtr<Cmplx> _a_vals;
    fz::SafePtr<uint64_t> _b_row_idx;
    fz::SafePtr<Cmplx> _b_vals;
    fz::SafePtr<Cmplx> _x;

    uint64_t _fi_count;
    uint64_t _ni_count;
    uint64_t _vei_count;
    uint64_t _seii_count;
    uint64_t _seiv_count;
    uint64_t _ivr_count;
    uint64_t _isri_count;
    uint64_t _isrv_count;
    uint64_t _vpi_count;
    uint64_t _pni_count;
    uint64_t _pvi_count;

    std::function<void()> _call_after_every_iteration;

    #if NUMAV_SYSTEM_SOLVER == NUMAV_INTERNAL
        LdltSolver<Cmplx> _solver;
        fz::SafePtr<Cmplx> _b_dense;
        fz::SafePtr<Cmplx> _a_diag;
    #elif NUMAV_SYSTEM_SOLVER == NUMAV_EIGEN
        std::optional<Eigen::Map<
            Eigen::SparseMatrix<Cmplx, Eigen::ColMajor, Eigen::Index>
        >> _a_eigen;
        std::array<Eigen::Index, 2UL> _b_col_idx_signed;
        std::optional<Eigen::Map<
            Eigen::SparseMatrix<Cmplx, Eigen::ColMajor, Eigen::Index>
        >> _b_eigen;
        std::optional<Eigen::Map<
            Eigen::Matrix<Cmplx, Eigen::Dynamic, 1UL>
        >> _x_eigen;
        fz::SafePtr<Eigen::Index> _a_row_idx;
        fz::SafePtr<Eigen::Index> _a_col_idx;
        fz::SafePtr<Eigen::Index> _b_row_idx_signed;
        std::unique_ptr<
            Eigen::SparseLU<
                Eigen::SparseMatrix<Cmplx, Eigen::ColMajor, Eigen::Index>,
                Eigen::COLAMDOrdering<Eigen::Index>
            >
        > _solver;
    #elif NUMAV_SYSTEM_SOLVER == NUMAV_ONEMKL
        fz::SafePtr<Cmplx> _b_dense;
        _MKL_DSS_HANDLE_t _dss_handle;
    #elif NUMAV_SYSTEM_SOLVER == NUMAV_MUMPS
        ZMUMPS_STRUC_C _solver;
        fz::SafePtr<MUMPS_INT> _a_row_idx;
        fz::SafePtr<MUMPS_INT> _a_col_idx;
        fz::SafePtr<Cmplx> _b_dense;
    #endif
};

// macro for explicit instantiation declarations
#define NUMAV_INSTANTIATE_SIM_AC_FEM_FREQ_D3 \
    namespace numav { \
        template class SimulationFemHelmholtz< \
            ElementShape::TETRAHEDRON, \
            ElementOrder::LINEAR \
        >; \
        template class SimulationFemHelmholtz< \
            ElementShape::TETRAHEDRON, \
            ElementOrder::QUADRATIC \
        >; \
    }

} // namespace numav
