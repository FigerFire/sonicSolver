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

    /// @brief 为完整的线性零梯度正交边界绑定常值延拓。仅在编译后的模板要求外棱时调用一次。
    /// @param[in] field 已核验的单块直角网格。控件遍历真实边界集合，不写入守恒量。
    /// @param[in] offset,size 本区首个实点的全局下标及全域真实节点数，按 x,y,z 排列。
    /// @param[in] depth 物理边界和棱角所需的层数。计划缓存地址，重分区后须重新绑定。
    void bindNormalExtension(Field& field,const std::array<int,3>& offset,
                             const std::array<int,3>& size,int depth);

    /// Prepare the initialized Q for output without advancing the physical clock.
    void prepareInitial(State::StateBundle& state);
    void prepareStepStart(State::StateBundle& state) override;

    /// @brief 按计划求物理边界闭合，发布守恒量新版本并准备相应邻区，随后执行已配置的浸入边界操作。
    /// @details 真实边界写入会使之前读入的分区邻值失效。所有分区按相同顺序发布，持有者向副本 COPY。
    /// @param[in,out] fields 运行时借用的物理场。修改边界迹、外延格和对应版本，不改时钟与内部演化方程。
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

    struct Extension {
        std::array<int,3> source,target;
    };
    const Field* extendedPatch_=nullptr;
    std::vector<Extension> normalExtension_; ///< 真实迹和物理外层之间的地址对。读端可包含已 COPY 的切向副本。
    Services services_;
    std::vector<System::BoundaryStep> order_;
    std::optional<InitialPreparation> initialPreparation_;
    static Revisions conservativeRevisions(State::StateBundle& state);
    void synchronize();
};

} // namespace SF::Boundary
