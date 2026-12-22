#pragma once
/// @file SF_characteristic.h
/// @brief 轴对齐单流体端面的法向亚音速特征闭合。
#include "core/config/SF_configTypes.h"
#include "core/interfaces/SF_boundaryPipeline.h"
#include "core/interfaces/SF_transportModel.h"
#include "reconstruction/ILW/SF_openBoundary.h"
#include <functional>
#include <set>

namespace SF::Boundary::Characteristic {
using Index=std::array<int,3>;
/// @brief 同一 patch 两个节点间能否直接读取。只在固定支撑的绑定阶段调用。
using Visibility=std::function<bool(int,int)>;
/// @brief 端面节点。area 为节点的物理积分权重 [m²]，周期副本不参与平均。
struct Trace {
    Index point;
    int sign;
    double area;
    Index symmetry{}; ///< 交棱上的侧面对称方向，符号朝外。
};
/// @brief 与 BoundaryConfig::characteristics 同序。反馈自由度按受控出口单独分配。
struct Patch {
    int axis;
    std::vector<Trace> nodes;
    std::optional<std::size_t> mode;
    std::optional<OpenFace> ilw;
};
struct Binding {
    std::vector<Patch> patches;
    std::vector<FDM::ExplicitBoundaryMode> modes;
    std::set<int> edges; ///< 兼容交棱仅由端面写入。
    const FDM::ITransportModel* transport=nullptr;
};
/// @brief 网格和 IBM 分类就绪后绑定，拒绝角点多写、跨壁支撑和非轴向端面。
/// @param[in] viscous 由编译后的扩散项决定，不能由黏度常数推断。
/// @param[in] transport 可选的有效黏度提供者，借用到求解结束。
/// @param[in] visible 几何提供的只读线段查询，无浸入壁面时为空。返回后不持有回调。
Binding bind(const Field& field,const FDM::BoundaryConfig& config,bool viscous,
             const FDM::ITransportModel* transport,const Visibility& visible);
/// @brief 读取当前阶段内点和入射特征。写回边界及外层并计算反馈率，不积分或提交时间。
void apply(Field& field,const FDM::BoundaryConfig& config,Binding& binding);
}
