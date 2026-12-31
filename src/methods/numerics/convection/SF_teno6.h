#pragma once

/// @file SF_teno6.h
/// @brief 六点 TENO 标量重构。光滑区恢复标准六阶中心通量差的半网格系数。

namespace SF::TENO6 {

/// @brief 同一次标量求值的重构量和四个子模板是否全部入选，供整面的光滑判定使用。
struct Selection {
    double value;
    bool fullStencil;
};

/// @brief 使用与 reconstruct 相同的六点数据，附带返回非线性筛选结果。
Selection select(const double (&v)[6]);

/// @brief 由四个增宽子模板重构一个特征分量的单侧面量。
/// @param[in] v 调用者提供的六个等计算间距样本，目标面位于 v[2] 与 v[3] 之间。
/// 左状态按 i−2 到 i+3 排列，右状态反序。不得传入五点模板。
/// @return 同量纲的标量重构值，不含度量、面积或时间步。输入或计算非有限时抛出异常。
double reconstruct(const double (&v)[6]);

/// @brief 用中心差分的辅助面系数组合六个节点的物理 Euler 通量。
/// @param[in] q 正向物理节点 i−2 到 i+3 的五分量守恒量，均已由阶段准备。
/// @param[in] normal 正向单位法向。gamma 是当前理想气体的比热比。
/// @param[out] out 单位面积面通量。外层仍负责共用通量的限制、乘面积及两侧差分。
void centralFlux(const double (&q)[6][5],const double normal[3],double gamma,double out[5]);

} // namespace SF::TENO6
