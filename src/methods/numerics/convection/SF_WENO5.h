/// @file SF_WENO5.h
/// @brief 由五点标量模板的候选多项式和光滑度权重计算 WENO5 重构值。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once
#include <cmath>

namespace SF {
namespace WENO5 {

/// WENO5 重构核心 (Jiang & Shu 1996)
double weno5_core(const double* v);   // v[5]

} // namespace WENO5
} // namespace SF
