#pragma once

/// @file SF_planExecutor.h
/// @brief Runtime-neutral traversal of structured compiled control flow.
///
/// @par 接口约定
/// 计划解释器按树执行已绑定操作，循环停止由残差或信号决定。执行位置和采样可用性不同，应按本轮真实发布的残差判断。

#include "core/system/SF_solveProgram.h"

#include <functional>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace SF::Run {

/// @brief Optional immutable values printed when SF_PLAN_TRACE is enabled.
struct PlanTraceContext {
    int step = 0;
    double time = 0.0;
    const double* dt = nullptr;
};

/// @brief Signals belong to one plan execution and never outlive its step.
class LoopSignalState {
public:
    void reset(const System::LoopSignalId& id);
    void publish(const System::LoopSignalId& id, bool value);
    [[nodiscard]] bool value(const System::LoopSignalId& id) const;

private:
    std::unordered_map<System::LoopSignalId,bool> values_;
};

/// @brief Minimal dynamic position within structured plan execution.
struct ExecutionContext {
    int stageIndex = -1;
    int stageCount = 0;
    LoopSignalState* signals = nullptr;
    const System::CompiledTarget* target = nullptr;
    /// 最近一层普通循环若确定还会完整执行下一轮，则借用它在计划中的 id，否则为空。
    /// 不预判信号或残差。只供声明了跨轮读写版本的操作选择本轮发布范围。
    std::string_view continuingLoop{};
};

class OpRegistry {
public:
    using Operation = std::function<void()>;
    using ContextOperation = std::function<void(const ExecutionContext&)>;
    using ResidualOperation = std::function<std::vector<double>(const ExecutionContext&)>;
    using ResidualAvailability = std::function<bool(const ExecutionContext&)>;
    void bind(System::OpId id, Operation operation);
    void bind(System::OpId id, ContextOperation operation);
    void bind(System::OpId id,std::string provider,Operation operation);
    void bind(System::OpId id,std::string provider,ContextOperation operation);
    void invoke(const System::OpId& id,
                const ExecutionContext& context,std::string_view provider = {}) const;
    [[nodiscard]] bool contains(const System::OpId& id) const;
    [[nodiscard]] bool contains(const System::OpId& id,std::string_view provider) const;
    /// @brief 借用已绑定方法的真实状态/残差；范数、归一化和继续迭代判断由残差模块负责。
    void bindResidual(std::string id,std::string provider,ResidualOperation operation,ResidualAvailability available={});
    [[nodiscard]] bool residualAvailable(std::string_view id,std::string_view provider,const ExecutionContext&) const;
    [[nodiscard]] bool containsResidual(std::string_view id,std::string_view provider) const;
    [[nodiscard]] std::vector<double> sampleResidual(std::string_view id,
        std::string_view provider,const ExecutionContext&) const;
    /// @brief 只保留编译期已分配给当前 runtime provider 的 OpId。
    void retain(const std::vector<System::OpId>& assigned);

private:
    friend class PlanExecutor;
    /// @brief 单流体和双欧拉推进器各借用其不可变计划。封存后禁止重新绑定。
    const System::CompiledSolvePlan* sealedPlan_ = nullptr;
    void requireMutable() const;
    struct Entry { System::OpId id; std::string provider; ContextOperation operation; };
    std::vector<Entry> entries_;
    struct ResidualEntry { std::string id,provider; ResidualOperation operation; ResidualAvailability available; };
    std::vector<ResidualEntry> residuals_;
};

class PlanExecutor {
public:
    /// @brief Fail before execution if any Plan leaf lacks a provider.
    static void validateBindings(const System::CompiledSolvePlan& plan,
                                 const OpRegistry& operations);

    /// @brief 启动时验证并封存，调用者必须保持该计划不变且存活至操作表释放。
    static void sealBindings(const System::CompiledSolvePlan& plan,OpRegistry& operations);

    /// @brief 遍历已编译的作用域和循环，叶节点以当前执行位置调用已绑定操作。
    /// @param[in] plan 在执行期间保持有效的控制流。
    /// @param[in] operations 本次计划的运行操作及其所借用的资源。
    /// @param[in] trace 可选的观测上下文，不用于选择算法。
    static void execute(const System::CompiledSolvePlan& plan,
                        const OpRegistry& operations,
                        const PlanTraceContext* trace = nullptr);

};

} // namespace SF::Run
