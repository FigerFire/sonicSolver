#pragma once

/// @file SF_localExecutionRuntime.h
/// @brief Deterministic serial implementation of the execution contract.
///
/// @par 接口约定
/// 调用者应按对象语义选择通信。共享状态和同一物理面的数值通量从 owner 复制；同一自由度的残差贡献要求和。串行接口保留相同的调用边界。

#include "core/interfaces/SF_executionRuntime.h"

#include <cmath>
#include <stdexcept>

namespace SF::Execution {

class LocalRuntime final : public FDM::IExecutionRuntime {
public:
    void attachState(State::StateBundle& state) override { state_ = &state; }
    void prepare(const OperatorContract& contract) override;
    void finalize(const OperatorContract& contract) override;
    void synchronizeCanonicalFaceFluxes(
        const std::vector<Field*>&,
        const std::vector<FluxField*>&,
        const std::vector<Residual*>&) override {}
    void accumulateGlobalDofResiduals(
        const std::vector<Field*>&,
        const std::vector<Residual*>&) override {}
    double globalMinimum(double value) override { return value; }
    double globalMaximum(double value) override { return value; }
    double globalSum(double value) override { return value; }
    std::int64_t globalMinimum(std::int64_t value) override { return value; }
    std::int64_t globalMaximum(std::int64_t value) override { return value; }
    std::int64_t globalSum(std::int64_t value) override { return value; }
    void globalSum(std::vector<double>&) override {}
    void globalMaximum(std::vector<double>&) override {}
    void globalIdentifierUnion(std::vector<std::int64_t>&) override {}
    void routeEntities(const std::vector<int>& destinationBlocks, int components,
                       std::vector<std::int64_t>& ids, std::vector<double>& values) override;
    bool ownsCanonicalEntity(std::int64_t entityId) const override;
    bool distributed() const override { return false; }
    void copyCanonicalEntities(
        const std::vector<std::int64_t>& entityIds,
        std::vector<double>& values) override;
    FDM::DistributedIndexRange allocateDistributedIndices(
        std::int64_t localCount) override;
    void synchronizeTransient(
        const std::vector<State::DistributedFieldView>&) override {}
    void synchronizeIdentifiers(
        const Field&, int, std::vector<std::int64_t>&, int = -1) override {}

private:
    State::StateBundle* state_ = nullptr;
};

} // namespace SF::Execution
