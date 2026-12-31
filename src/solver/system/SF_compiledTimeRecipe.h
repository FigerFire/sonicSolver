#pragma once

/// @file SF_compiledTimeRecipe.h
/// @brief Temporal-method output consumed by the existing stage backend.
///
/// @par 接口约定
/// 编译结果保存已选择的状态、算子或时间系数；消费者按其身份及调用位置读取，不从模型名称重新推断运行顺序。

#include "core/config/types/SF_timeRecipe.h"

#include <array>
#include <cstddef>
#include <stdexcept>

namespace SF::System {

struct TimeStage {
    double abscissa = 0.0;
    double baseWeight = 0.0;
    double incrementWeight = 0.0;
};

/// A frozen backend selected by the selected recipe. The existing
/// numerical stage kernels consume this tag during the migration.
enum class ExplicitStageBackend { ForwardEuler, SSPRK3, ClassicalRK4 };

/// Frozen method mathematics. Construction is owned by compileTimeRecipe.
/// Execution retains the validated numerical kernels during migration.
class CompiledTimeRecipe {
public:
    static CompiledTimeRecipe fromMethod(
        FDM::TimeRecipe selected, std::array<TimeStage,4> stages,
        int count, ExplicitStageBackend backend,
        std::array<double,4> finalWeights = {},
        double finalDivisor = 1.0) {
        if (count < 1 || count > 4 || count != selected.stageCount()
            || finalDivisor == 0.0)
            throw std::runtime_error("Temporal method stage contract is invalid.");
        CompiledTimeRecipe result;
        result.selected_ = selected;
        result.stages_ = stages;
        result.backend_ = backend;
        result.finalWeights_ = finalWeights;
        result.finalDivisor_ = finalDivisor;
        return result;
    }

    FDM::TimeRecipeId id() const { return selected_.id(); }
    FDM::TimeRecipe selected() const { return selected_; }
    ExplicitStageBackend backend() const { return backend_; }
    FDM::TimeFamily family() const { return selected_.family(); }
    FDM::TimeTopology topology() const { return selected_.topology(); }
    int order() const { return selected_.order(); }
    int stageCount() const { return selected_.stageCount(); }
    /// @return 单步更新除当前 RHS 外仍需保存的历史斜率列数。
    /// @details SSPRK3 用步首值和当前值递推。经典 RK4 的最后一列直接取当前右端。
    int historyCount() const {
        return backend_==ExplicitStageBackend::ClassicalRK4 ? stageCount()-1 : 0;
    }
    void requireProviderStages(int providerStages) const {
        if (providerStages!=stageCount())
            throw std::runtime_error("Explicit time provider stage count disagrees with compiled recipe.");
    }
    const TimeStage& stage(int index) const {
        if (index < 0 || index >= stageCount())
            throw std::out_of_range("Compiled time stage index is invalid.");
        return stages_[(size_t)index];
    }
    std::array<double,4> finalWeights() const { return finalWeights_; }
    double finalDivisor() const { return finalDivisor_; }

    /// @return 当前 RHS 对本阶段输出的无量纲系数。RK4 的末次更新用最终组合中的当前项。
    /// @details 约束求解仅对当前未知增量求响应，已投影的历史增量保持冻结。
    double responseWeight(int index) const {
        const auto& row=stage(index);
        if(backend_==ExplicitStageBackend::ClassicalRK4 && index+1==stageCount())
            return finalWeights_.at(index)/finalDivisor_;
        return row.incrementWeight;
    }
    /// @return 第 index 次显式求值的输出位置。最后一次到步末，其余输出供下一次 RHS 使用。
    double outputAbscissa(int index) const {
        (void)stage(index);
        return index+1==stageCount()?1.:stage(index+1).abscissa;
    }

private:
    FDM::TimeRecipe selected_ = FDM::builtInTimeRecipe(FDM::TimeRecipeId::ForwardEuler);
    std::array<TimeStage,4> stages_{};
    ExplicitStageBackend backend_ = ExplicitStageBackend::ForwardEuler;
    std::array<double,4> finalWeights_{};
    double finalDivisor_ = 1.0;
};

} // namespace SF::System
