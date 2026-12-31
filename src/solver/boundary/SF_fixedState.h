#pragma once

/// @file SF_fixedState.h
/// @brief 将给定原始态按端面切向坐标绑定到物理节点，成组发布 Euler 守恒量及法向外层。

#include "core/config/SF_configTypes.h"
#include "core/field/SF_field.h"

#include <array>
#include <set>
#include <vector>

namespace SF::Boundary::FixedState {

/// @brief 固定网格上的边界取值。相交定值面共用一个物理节点，各自拥有本方向的域外层。
struct Node {
    std::array<int,3> point;
    std::array<double,5> conserved; ///< 当前状态模型由给定 ρ、U、p 生成的恒定边界数据。
    std::array<int,3> outward{};   ///< 各定值面的法向索引增量，低端 −1，高端 +1，不相交取 0。
    std::array<int,3> symmetry{};  ///< 横向对称面或滑移壁端点的反射方向，符号朝外。
};

/// @brief 从已冻结的物理坐标和边界状态构造端面表。要求域外层已分配、活动方向和 EOS 已绑定。
/// @param[in] field 单块五分量守恒场。只核对几何、点集和状态模型，不读写阶段解。
/// @param[in] config 编译后的外边界条件。分界坐标与网格坐标同单位。
/// @param[in,out] coupledEdges 补入定值端面独占的对称交线和滑移端点，普通条件不再写这些物理节点。
/// @return 供边界执行器持有的常量表。几何、状态模型或边界定义改变后须重新绑定。
std::vector<Node> bind(const Field& field, const FDM::BoundaryConfig& config,
                       std::set<int>& coupledEdges);

/// @brief 将表中物理节点和各法向外层写入 field。先发布全部给定态，再按对称性发布交线外层。
/// @param[in,out] field 与绑定时布局一致的当前阶段守恒场。写后令派生热力学缓存失效。
/// @param[in] nodes 本场绑定时生成的端面表。无定值端面时为空。
void apply(Field& field, const std::vector<Node>& nodes);

} // namespace SF::Boundary::FixedState
