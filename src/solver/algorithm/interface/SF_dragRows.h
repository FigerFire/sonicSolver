#pragma once
/// @file SF_dragRows.h
/// @brief 点相取样转置的规范格支撑与质量内积阻力行。二维按单位跨距，三维按真实体积。
#include <array>
#include <cstddef>

namespace SF::SolverAlgorithm {

/// @brief 插值矩阵的非零项，按规范格和点 ID 排序。point 为本地系数表下标，非全域 ID。
struct DragLink {int cell;std::size_t point;double weight;};

/// @brief 格心的反向冲量及消去小球速度后的向量行，分量顺序为 x,y[,z]。
template<int D> struct DragRow {
    int cell;
    std::size_t begin,end; ///< 当前格的 DragLink 半开区间。
    double mass; ///< 步首质量，二维 [kg/m]，三维 [kg]。
    std::array<double,D> x{},residual{},direction{},image{},impulse{}; ///< 前四项速度 [m/s]，末项为该格反向冲量。
};

} // namespace SF::SolverAlgorithm
