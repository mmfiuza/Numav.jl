# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# This file defines all the Option singletons, used to specify modes of
# operation in functions of Numav.

export
    Fem,
    Helmholtz,
    Tetrahedron,
    Constant,
    Linear,
    Quadratic,
    Logarithmic,
    Automatic,
    Light,
    Dark,
    Magnitude,
    RMS,
    SPL,
    RealPart,
    ImaginaryPart,
    Phase

abstract type Option end

struct FemOptionType <: Option end
const Fem = FemOptionType()

struct HelmholtzOptionType <: Option end
const Helmholtz = HelmholtzOptionType()

struct TetrahedronOptionType <: Option end
const Tetrahedron = TetrahedronOptionType()

struct ConstantOptionType <: Option end
const Constant = ConstantOptionType()

struct LinearOptionType <: Option end
const Linear = LinearOptionType()

struct QuadraticOptionType <: Option end
const Quadratic = QuadraticOptionType()

struct LogarithmicOptionType <: Option end
const Logarithmic = LogarithmicOptionType()

struct AutomaticOptionType <: Option end
const Automatic = AutomaticOptionType()

struct LightOptionType <: Option end
const Light = LightOptionType()

struct DarkOptionType <: Option end
const Dark = DarkOptionType()

struct MagnitudeOptionType <: Option end
const Magnitude = MagnitudeOptionType()

struct RMSOptionType <: Option end
const RMS = RMSOptionType()

struct SPLOptionType <: Option end
const SPL = SPLOptionType()

struct RealPartOptionType <: Option end
const RealPart = RealPartOptionType()

struct ImaginaryPartOptionType <: Option end
const ImaginaryPart = ImaginaryPartOptionType()

struct PhaseOptionType <: Option end
const Phase = PhaseOptionType()
