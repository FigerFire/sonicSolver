#pragma once

/// @file SF_boundaryPipeline.h
/// @brief Boundary and immersed-boundary ports used by solver execution.
///
/// @par 接口约定
/// 待处理的场、求值时刻及 dt 由阶段调用方提供。边界准备可写入节点或 halo，物理时钟由步提交操作维护。

#include "core/field/SF_field.h"
#include "SF_immersedConstraint.h"
#include "SF_stencilBoundary.h"
#include "SF_immersedSystem.h"

#include <vector>

namespace SF::State { struct StateBundle; }

namespace SF::FDM {

/// @brief 边界闭合持有的独立标量自由度。边界准备只写 rate，公共显式阶段只写 value。
struct ExplicitBoundaryMode {
    double value, rate, maxDeltaT; ///< 时间导数按秒计，maxDeltaT 是该自由度贡献的步长上界 [s]。
};

class IBoundaryPipeline {
public:
    virtual ~IBoundaryPipeline() = default;
    /// @return 可选的显式边界自由度。绑定后地址不变，阶段快照及斜率归求解器。
    virtual std::vector<ExplicitBoundaryMode>* explicitModes() { return nullptr; }
    /// @brief 为物理步入口准备当前状态，是否可复用初次准备由实现决定。
    virtual void prepareStepStart(State::StateBundle& state) = 0;
    /// @brief 在指定阶段时刻就地准备这些 patch 的可读边界，dt 为本步物理步长。
    virtual void prepare(
        const std::vector<Field*>& fields, double time, double dt) = 0;
};

class IImmersedBoundary {
public:
    virtual ~IImmersedBoundary() = default;
    /// @brief 分侧模板单独发布。返回空指针时按节点写回物理 backing。
    /// @brief 整步积分完成后、发布边界前更新几何和新流体状态。返回是否需要重建面计划。
    virtual bool commitGeometry(Field&,double) { return false; }
    virtual IStencilBoundary* stencilBoundary() { return nullptr; }
    virtual void apply(Field& field, double time, double dt) = 0;
    virtual void apply(
            const std::vector<Field*>& fields, double time, double dt) {
        for (Field* field : fields) if (field) apply(*field,time,dt);
    }
};

struct ImmersedCouplingPorts {
    IImmersedBoundary* boundary = nullptr;
    IImmersedConstraint* constraint = nullptr;
    IImmersedSystem* system = nullptr;

    bool hasBoundaryReconstruction() const { return boundary != nullptr; }
    bool hasVariationalConstraint() const {
        return constraint != nullptr || system != nullptr;
    }
};

} // namespace SF::FDM
