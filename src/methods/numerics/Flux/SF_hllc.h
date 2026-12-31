/// @file SF_hllc.h
/// @brief 由两侧理想气体守恒量求三波 HLLC 面通量。

#pragma once

namespace SF::Flux::HLLCFlux {

/// @brief 按 Davis 外波估计与接触波跳跃关系计算 Euler 法向数值通量。
/// @param[in] qL,qR 左、右守恒量 [ρ,ρu,ρv,ρw,ρE]，密度和内能必须为正。
/// @param[in] normal 从左侧指向右侧的物理空间单位法向。
/// @param[out] fluxOut 调用方的五分量通量缓冲区。结果按单位面积给出，面度量由装配层乘入一次。
/// @param[in] gamma 当前理想气体的比热比，须大于 1。
/// @throws std::invalid_argument 输入缺失、法向不合法或比热比不合法。
/// @throws std::runtime_error 左右状态无法闭合、波序不成立或通量不可表示。
/// 只用当前面的两个状态，不访问网格、改写物理场或执行通信。
void flux(const double qL[5], const double qR[5], const double normal[3],
          double fluxOut[5], double gamma);

} // namespace SF::Flux::HLLCFlux
