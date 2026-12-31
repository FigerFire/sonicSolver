#pragma once

/// @file SF_executionRuntime.h
/// @brief 基于 freshness 和显式 contract 的同步执行 Runtime。
///
/// @par 接口约定
/// 调用者应按对象语义选择通信。共享状态和同一物理面的数值通量从 owner 复制；同一自由度的残差贡献要求和。串行接口保留相同的调用边界。

#include "core/interfaces/SF_executionRuntime.h"
#include "core/interfaces/SF_parallelCoordinatorContract.h"

namespace SF::Execution {

/// @brief 可用于单元测试和性能诊断的确定性 Runtime 计数器。
struct RuntimeStatistics {
    unsigned long long preparedOperators = 0;
    unsigned long long finalizedOperators = 0;
    unsigned long long haloRequests = 0;
    unsigned long long haloExchanges = 0;
    unsigned long long freshHaloReuses = 0;
    unsigned long long ownedWrites = 0;
    unsigned long long canonicalFaceAssemblies = 0;
    unsigned long long globalDofAssemblies = 0;
};

/// @brief 把抽象分布式服务隐藏在 Runtime 后方。
class Runtime final : public FDM::IExecutionRuntime {
public:
    explicit Runtime(FDM::IParallelCoordinator* parallel = nullptr)
        : parallel_(parallel) {}

    void attachState(State::StateBundle& state) override;
    void prepare(const OperatorContract& contract) override;
    void finalize(const OperatorContract& contract) override;
    void synchronizeCanonicalFaceFluxes(
        const std::vector<Field*>& fields,
        const std::vector<FluxField*>& fluxes,
        const std::vector<Residual*>& residuals) override;
    void accumulateGlobalDofResiduals(
        const std::vector<Field*>& fields,
        const std::vector<Residual*>& residuals) override;
    double globalMinimum(double localValue) override;
    double globalMaximum(double localValue) override;
    double globalSum(double localValue) override;
    std::int64_t globalMinimum(std::int64_t localValue) override;
    std::int64_t globalMaximum(std::int64_t localValue) override;
    std::int64_t globalSum(std::int64_t localValue) override;
    void globalSum(std::vector<double>& values) override;
    void globalMaximum(std::vector<double>& values) override;
    void globalIdentifierUnion(std::vector<std::int64_t>& ids) override;
    void routeEntities(const std::vector<int>& destinationBlocks, int components,
                       std::vector<std::int64_t>& ids, std::vector<double>& values) override;
    bool ownsCanonicalEntity(std::int64_t entityId) const override;
    bool distributed() const override;
    void copyCanonicalEntities(
        const std::vector<std::int64_t>& entityIds,
        std::vector<double>& values) override;
    FDM::DistributedIndexRange allocateDistributedIndices(
        std::int64_t localCount) override;
    void synchronizeTransient(
        const std::vector<State::DistributedFieldView>& fields) override;
    void synchronizeIdentifiers(
        const Field& geometry, int blockId,
        std::vector<std::int64_t>& values, int xyPlane = -1) override;

    const RuntimeStatistics& statistics() const { return statistics_; }

private:
    FDM::IParallelCoordinator* parallel_ = nullptr;
    State::StateBundle* state_ = nullptr;
    RuntimeStatistics statistics_;
};

} // namespace SF::Execution
