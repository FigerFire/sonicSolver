/// @file SF_WENO7.h
/// @brief 由七点标量模板的候选多项式和光滑度权重计算 WENO7 重构值。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once
#include <cmath>

namespace SF {
namespace WENO7 {

/// WENO7 重构核心
double weno7_core(const double* v);   // v[7]

} // namespace WENO7
} // namespace SF
