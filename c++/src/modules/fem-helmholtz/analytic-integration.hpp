// Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

#pragma once

#include "numav/numav.hpp"
#include "common/maths.hpp"
#include "modules/fem-helmholtz/shape-functions.hpp"

#include <array>

#include "Eigen/Eigen"

namespace numav {

// general get_stif_matrix_fip declaration for all orders
template<ElementShape S, ElementOrder O>
Eigen::Matrix<Float,ENIV_COUNT<S,O>,ENIV_COUNT<S,O>> get_stif_matrix_fip(
    const Eigen::Matrix<Float,DIM,ENIV_COUNT<S,O>>
);

template<>
Eigen::Matrix<
    Float,
    ENIV_COUNT<ElementShape::TETRAHEDRON, ElementOrder::LINEAR>,
    ENIV_COUNT<ElementShape::TETRAHEDRON, ElementOrder::LINEAR>
> get_stif_matrix_fip<ElementShape::TETRAHEDRON, ElementOrder::LINEAR>(
    const Eigen::Matrix<
        Float,
        DIM,ENIV_COUNT<ElementShape::TETRAHEDRON, 
        ElementOrder::LINEAR>
    > coords
) {
    const Float x03 = coords(0UL, 0UL) - coords(0UL, 3UL);
    const Float x13 = coords(0UL, 1UL) - coords(0UL, 3UL);
    const Float x23 = coords(0UL, 2UL) - coords(0UL, 3UL);
    const Float y03 = coords(1UL, 0UL) - coords(1UL, 3UL);
    const Float y13 = coords(1UL, 1UL) - coords(1UL, 3UL);
    const Float y23 = coords(1UL, 2UL) - coords(1UL, 3UL);
    const Float z03 = coords(2UL, 0UL) - coords(2UL, 3UL);
    const Float z13 = coords(2UL, 1UL) - coords(2UL, 3UL);
    const Float z23 = coords(2UL, 2UL) - coords(2UL, 3UL);

    const Float a = y13*z23 - y23*z13;
    const Float b = x23*z13 - x13*z23;
    const Float c = x13*y23 - x23*y13;
    const Float d = y23*z03 - y03*z23;
    const Float e = x03*z23 - x23*z03;
    const Float f = x23*y03 - x03*y23;
    const Float g = y03*z13 - y13*z03;
    const Float h = x13*z03 - x03*z13;
    const Float i = x03*y13 - x13*y03;
    const Float j = -(a + d + g);
    const Float k = -(b + e + h);
    const Float l = -(c + f + i);

    return Eigen::Matrix<
        Float,
        ENIV_COUNT<ElementShape::TETRAHEDRON, ElementOrder::LINEAR>,
        ENIV_COUNT<ElementShape::TETRAHEDRON, ElementOrder::LINEAR>
    > {
        {a*a + b*b + c*c, a*d + b*e + c*f, a*g + b*h + c*i, a*j + b*k + c*l},
        {            0_F, d*d + e*e + f*f, d*g + e*h + f*i, d*j + e*k + f*l},
        {            0_F,             0_F, g*g + h*h + i*i, g*j + h*k + i*l},
        {            0_F,             0_F,             0_F, j*j + k*k + l*l}
    } * (1_F / 36_F);
}

template<>
Eigen::Matrix<
    Float,
    ENIV_COUNT<ElementShape::TETRAHEDRON, ElementOrder::QUADRATIC>,
    ENIV_COUNT<ElementShape::TETRAHEDRON, ElementOrder::QUADRATIC>
> get_stif_matrix_fip<
    ElementShape::TETRAHEDRON,
    ElementOrder::QUADRATIC
>(
    const Eigen::Matrix<
        Float,
        DIM,
        ENIV_COUNT<ElementShape::TETRAHEDRON, ElementOrder::QUADRATIC>
    > coords
) {
    const Float x03 = coords(0UL, 0UL) - coords(0UL, 3UL);
    const Float x13 = coords(0UL, 1UL) - coords(0UL, 3UL);
    const Float x23 = coords(0UL, 2UL) - coords(0UL, 3UL);
    const Float y03 = coords(1UL, 0UL) - coords(1UL, 3UL);
    const Float y13 = coords(1UL, 1UL) - coords(1UL, 3UL);
    const Float y23 = coords(1UL, 2UL) - coords(1UL, 3UL);
    const Float z03 = coords(2UL, 0UL) - coords(2UL, 3UL);
    const Float z13 = coords(2UL, 1UL) - coords(2UL, 3UL);
    const Float z23 = coords(2UL, 2UL) - coords(2UL, 3UL);

    const Float a = y13*z23 - y23*z13;
    const Float b = x23*z13 - x13*z23;
    const Float c = x13*y23 - x23*y13;
    const Float d = y23*z03 - y03*z23;
    const Float e = x03*z23 - x23*z03;
    const Float f = x23*y03 - x03*y23;
    const Float g = y03*z13 - y13*z03;
    const Float h = x13*z03 - x03*z13;
    const Float i = x03*y13 - x13*y03;
    
    const Float j = a*a + b*b + c*c;
    const Float k = d*d + e*e + f*f;
    const Float l = g*g + h*h + i*i;
    const Float m = a*d + b*e + c*f;
    const Float n = a*g + b*h + c*i;
    const Float o = d*g + e*h + f*i;
    const Float p = j + k + l + 2_F*(m + n + o);
    const Float q = -(j + m + n);
    const Float r = -(k + m + o);
    const Float s = -(l + n + o);

    return Eigen::Matrix<
        Float,
        ENIV_COUNT<ElementShape::TETRAHEDRON, ElementOrder::QUADRATIC>,
        ENIV_COUNT<ElementShape::TETRAHEDRON, ElementOrder::QUADRATIC>
    > {
        {3_F*j,    -m,    -n,    -q,     3_F*m-j,     3_F*n-j,
             3_F*q-j,              j+q,              j+n,              j+m},
        {  0_F, 3_F*k,    -o,    -r,     3_F*m-k,         k+r,
                 k+o,          3_F*o-k,          3_F*r-k,              k+m},
        {  0_F,   0_F, 3_F*l,    -s,         l+s,     3_F*n-l,
                 l+o,          3_F*o-l,              l+n,          3_F*s-l},
        {  0_F,   0_F,   0_F, 3_F*p,         p+s,         p+r,
             3_F*q-p,              p+q,          3_F*r-p,          3_F*s-p},
        {  0_F,   0_F,   0_F,   0_F, 8_F*(j+k+m), 8_F*o-4_F*q,
         8_F*r-4_F*n,      8_F*n-4_F*r,      8_F*q-4_F*o, -4_F*(j+k+2_F*m)},
        {  0_F,   0_F,   0_F,   0_F,         0_F, 8_F*(j+l+n),
         8_F*s-4_F*m,      8_F*m-4_F*s, -4_F*(j+l+2_F*n),      8_F*q-4_F*o},
        {  0_F,   0_F,   0_F,   0_F,         0_F,         0_F,
         8_F*(j+p+q), -4_F*(j+p+2_F*q),      8_F*m-4_F*s,      8_F*n-4_F*r},
        {  0_F,   0_F,   0_F,   0_F,         0_F,         0_F,
                 0_F,      8_F*(k+l+o),      8_F*s-4_F*m,      8_F*r-4_F*n},
        {  0_F,   0_F,   0_F,   0_F,         0_F,         0_F,
                 0_F,              0_F,      8_F*(k+p+r),      8_F*o-4_F*q},
        {  0_F,   0_F,   0_F,   0_F,         0_F,         0_F,
                 0_F,              0_F,              0_F,      8_F*(l+p+s)}
    } * (1_F / 180_F);
}

template<ElementShape S, ElementOrder O>
Eigen::Matrix<Float, ENIV_COUNT<S,O>, ENIV_COUNT<S,O>>
MASS_MATRIX_CONST_PART = [] {
    if constexpr (O == ElementOrder::LINEAR) {
        return 
        Eigen::Matrix<Float,ENIV_COUNT<S,O>,ENIV_COUNT<S,O>> {
            {+1_F/10_F, +1_F/20_F, +1_F/20_F, +1_F/20_F},
            {+1_F/20_F, +1_F/10_F, +1_F/20_F, +1_F/20_F},
            {+1_F/20_F, +1_F/20_F, +1_F/10_F, +1_F/20_F},
            {+1_F/20_F, +1_F/20_F, +1_F/20_F, +1_F/10_F}
        };
    }
    if constexpr (O == ElementOrder::QUADRATIC) {
        return 
        Eigen::Matrix<Float,ENIV_COUNT<S,O>,ENIV_COUNT<S,O>> {
            { +1_F/70_F, +1_F/420_F, +1_F/420_F, +1_F/420_F, -1_F/105_F,
                -1_F/105_F, -1_F/105_F,  -1_F/70_F,  -1_F/70_F,  -1_F/70_F},
            {+1_F/420_F,  +1_F/70_F, +1_F/420_F, +1_F/420_F, -1_F/105_F,
                 -1_F/70_F,  -1_F/70_F, -1_F/105_F, -1_F/105_F,  -1_F/70_F},
            {+1_F/420_F, +1_F/420_F,  +1_F/70_F, +1_F/420_F,  -1_F/70_F,
                -1_F/105_F,  -1_F/70_F, -1_F/105_F,  -1_F/70_F, -1_F/105_F},
            {+1_F/420_F, +1_F/420_F, +1_F/420_F,  +1_F/70_F,  -1_F/70_F,
                 -1_F/70_F, -1_F/105_F,  -1_F/70_F, -1_F/105_F, -1_F/105_F},
            {-1_F/105_F, -1_F/105_F,  -1_F/70_F,  -1_F/70_F, +8_F/105_F,
                +4_F/105_F, +4_F/105_F, +4_F/105_F, +4_F/105_F, +2_F/105_F},
            {-1_F/105_F,  -1_F/70_F, -1_F/105_F,  -1_F/70_F, +4_F/105_F,
                +8_F/105_F, +4_F/105_F, +4_F/105_F, +2_F/105_F, +4_F/105_F},
            {-1_F/105_F,  -1_F/70_F,  -1_F/70_F, -1_F/105_F, +4_F/105_F,
                +4_F/105_F, +8_F/105_F, +2_F/105_F, +4_F/105_F, +4_F/105_F},
            { -1_F/70_F, -1_F/105_F, -1_F/105_F,  -1_F/70_F, +4_F/105_F,
                +4_F/105_F, +2_F/105_F, +8_F/105_F, +4_F/105_F, +4_F/105_F},
            { -1_F/70_F, -1_F/105_F,  -1_F/70_F, -1_F/105_F, +4_F/105_F,
                +2_F/105_F, +4_F/105_F, +4_F/105_F, +8_F/105_F, +4_F/105_F},
            { -1_F/70_F,  -1_F/70_F, -1_F/105_F, -1_F/105_F, +2_F/105_F,
                +4_F/105_F, +4_F/105_F, +4_F/105_F, +4_F/105_F, +8_F/105_F}
        };
    }
}();

template<ElementShape S, ElementOrder O>
Eigen::Matrix<Float, ENIS_COUNT<S,O>, ENIS_COUNT<S,O>>
DAMP_MATRIX_CONST_PART = [] {
    if constexpr (O == ElementOrder::LINEAR) {
        return 
        Eigen::Matrix<Float,ENIS_COUNT<S,O>,ENIS_COUNT<S,O>> {
            { +1_F/6_F, +1_F/12_F, +1_F/12_F},
            {+1_F/12_F,  +1_F/6_F, +1_F/12_F},
            {+1_F/12_F, +1_F/12_F,  +1_F/6_F}
        };
    }
    if constexpr (O == ElementOrder::QUADRATIC) {
        return
        Eigen::Matrix<Float,ENIS_COUNT<S,O>,ENIS_COUNT<S,O>> {
        { +1_F/30_F, -1_F/180_F, -1_F/180_F,      +0_F,      +0_F, -1_F/45_F},
        {-1_F/180_F,  +1_F/30_F, -1_F/180_F,      +0_F, -1_F/45_F,      +0_F},
        {-1_F/180_F, -1_F/180_F,  +1_F/30_F, -1_F/45_F,      +0_F,      +0_F},
        {      +0_F,       +0_F,  -1_F/45_F, +8_F/45_F, +4_F/45_F, +4_F/45_F},
        {      +0_F,  -1_F/45_F,       +0_F, +4_F/45_F, +8_F/45_F, +4_F/45_F},
        { -1_F/45_F,       +0_F,       +0_F, +4_F/45_F, +4_F/45_F, +8_F/45_F}
        };
    }
}();

template<ElementShape S, ElementOrder O>
Eigen::Matrix<Float,ENIS_COUNT<S,O>,1UL> FORC_VECTOR_CONST_PART = [] {
    if constexpr (O == ElementOrder::LINEAR) {
        return Eigen::Matrix<Float,ENIS_COUNT<S,O>,1UL> {
            1_F/3_F, 1_F/3_F, 1_F/3_F
        };
    }
    if constexpr (O == ElementOrder::QUADRATIC) {
        return Eigen::Matrix<Float,ENIS_COUNT<S,O>,1UL> {
            0_F, 0_F, 0_F, 1_F/3_F, 1_F/3_F, 1_F/3_F
        };
    }
}();

} // namespace numav
