// Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

#include "numav/numav.hpp"
#include "modules/fem-helmholtz/fem-helmholtz.hpp"
#include "common/exception.hpp"

#if NUMAV_SYSTEM_SOLVER == NUMAV_EIGEN

namespace numav {

template <ElementShape S, ElementOrder O>
void SimulationFemHelmholtz<S,O>::_define_sparsity_pattern_using_eigen_solver()
{
    // rewrite A matrix in CSC form
    const uint64_t nzi_count = _nzi_to_ni_pair.size();
    _a_row_idx = fz::SafePtr<Eigen::Index>(nzi_count);
    _a_col_idx = fz::SafePtr<Eigen::Index>(_ni_count + 1UL);
    Eigen::Index* it_a_row_idx = _a_row_idx.begin();
    Eigen::Index* it_a_col_idx = _a_col_idx.begin();
    auto it_nzi_to_ni_pair = _nzi_to_ni_pair.begin();
    uint64_t current_col = std::numeric_limits<uint64_t>::max();
    for (uint64_t nzi = 0UL; nzi != nzi_count; ++nzi) {
        *it_a_row_idx = it_nzi_to_ni_pair->first;
        ++it_a_row_idx;
        if (it_nzi_to_ni_pair->second != current_col) {
            current_col = it_nzi_to_ni_pair->second;
            *it_a_col_idx = nzi; 
            ++it_a_col_idx;
        }
        ++it_nzi_to_ni_pair;
    }
    *it_a_col_idx = nzi_count;

    // create the A matrix
    _a_eigen.emplace(
        _ni_count,
        _ni_count,
        nzi_count,
        _a_col_idx.data(),
        _a_row_idx.data(),
        _a_vals.data()
    );

    // create b vector
    _b_col_idx_signed[0UL] = static_cast<Eigen::Index>(0);
    _b_col_idx_signed[1UL] = static_cast<Eigen::Index>(_b_vals.size());
    _b_row_idx_signed = fz::SafePtr<Eigen::Index>(_b_row_idx.size());
    for (uint64_t i = 0UL; i != _b_row_idx.size(); ++i) {
        _b_row_idx_signed[i] = static_cast<Eigen::Index>(_b_row_idx[i]);
    }
    _b_eigen.emplace(
        _ni_count,
        1UL,
        _b_vals.size(),
        _b_col_idx_signed.data(),
        _b_row_idx_signed.data(),
        _b_vals.data()
    );

    // create x vector
    _x_eigen.emplace(
        _x.data(), _ni_count
    );

    // analyze A sparsity pattern
    // _solver->isSymmetric(true);
    // _solver->setPivotThreshold(0_F);
    _solver->analyzePattern(*_a_eigen);
    if (_solver->info() != Eigen::Success) {
        error("Eigen::analyzePattern failed.");
    }
}

template <ElementShape S, ElementOrder O>
void SimulationFemHelmholtz<S,O>::_solve_using_eigen_solver()
{
    _solver->factorize(*_a_eigen);
    if (_solver->info() != Eigen::Success) {
        error("Eigen::factorize failed.");
    }
    *_x_eigen = _solver->solve(*_b_eigen);
    if (_solver->info() != Eigen::Success) {
        error("Eigen::solve failed.");
    }
}

} // namespace numav

NUMAV_INSTANTIATE_SIM_AC_FEM_FREQ_D3

#endif
