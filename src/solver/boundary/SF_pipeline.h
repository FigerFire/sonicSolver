#pragma once

/// @file SF_pipeline.h
/// @brief fitted/IBM geometry 与 algebraic/ILW 重构的统一边界管线。
///
/// @par 接口约定
/// 待处理的场、求值时刻及 dt 由阶段调用方提供。边界准备可写入节点或 halo，物理时钟由步提交操作维护。

#include "SF_applicator.h"
#include "core/interfaces/SF_boundaryPipeline.h"
#include "core/interfaces/SF_executionRuntime.h"

#include <optional>
#include <utility>

namespace SF::System { struct BoundaryClosureContract; enum class BoundaryStep; }

namespace SF::Boundary {

/// @brief 将物理边界、halo 同步和 IBM ghost 闭合按稳定顺序组合。
///
/// `Applicator` 内部按配置选择 algebraic 或 ILW 物理边界重构；IBM 服务拥有
/// body geometry 和 ghost-cell 重构。求解器只调用 `prepare()`。
class Pipeline final : public FDM::IBoundaryPipeline {
public:
    struct Services {
        Applicator* physical = nullptr;
        FDM::IExecutionRuntime* runtime = nullptr;
        FDM::IImmersedBoundary* immersed = nullptr;
        bool synchronizeAfterImmersed = false;
        int conservativeHaloDepth = 1;
    };

    Pipeline(Services services, const std::vector<System::BoundaryClosureContract>& closures);
    std::vector<FDM::ExplicitBoundaryMode>* explicitModes() override {
        return services_.physical ? &services_.physical->explicitModes() : nullptr;
    }

    /// Prepare the initialized Q for output without advancing the physical clock.
    void prepareInitial(State::StateBundle& state);
    void prepareStepStart(State::StateBundle& state) override;

    /// @brief 应用 physical BC -> halo -> IBM，并按配置刷新 IBM 后 halo。
    void prepare(const std::vector<Field*>& fields,
                 double time, double dt) override;

private:
    using Revisions = std::vector<std::pair<int, unsigned long long>>;
    struct InitialPreparation {
        const State::StateBundle* state;
        double time;
        int step;
        Revisions revisions;
        bool current = true;
    };

    Services services_;
    std::vector<System::BoundaryStep> order_;
    std::optional<InitialPreparation> initialPreparation_;
    static Revisions conservativeRevisions(State::StateBundle& state);
    void synchronize();
};

} // namespace SF::Boundary
