#pragma once

/// @file SF_explicit.h
/// @brief 显式时间离散的单 stage 数学与临时状态 contract。
///
/// Data flow:
///   State_n + dt + stageIndex -> RHS -> stage combination -> published state
///
/// 本文件不选择 governing equations、MPI topology 或 global timestep loop。

#include "SF_config.h"
#include "core/interfaces/SF_equationCoupling.h"
#include "core/state/SF_state.h"
#include "solver/algorithm/SF_patchWorkspace.h"
#include "solver/system/SF_compiledTimeRecipe.h"

#include <array>
#include <functional>
#include <vector>

namespace SF::Time::Explicit {

using SolverAlgorithm::PatchWorkspace;
using AssembleRHS = std::function<void(const std::vector<Field*>&,
                                       std::vector<PatchWorkspace>&, double)>;
/// @brief 调用方在阶段更新后、验证前发布物理场。第二参数是更新前后追踪所需的输出标签。
using Publish = std::function<void(const std::vector<Field*>&, const char*)>;
using Validate = std::function<void(const std::vector<Field*>&, const char*)>;

/// @brief 注册标量的步首值和正时间导数历史。当前导数仍由原变量的 RHS 工作数组提供。
struct ScalarRKStorage {
    std::vector<double> q0;
    std::array<std::vector<double>, 3> history;
};

/// @brief 守恒量的步首值和强残差历史。按配方使用前 historyCount() 列，末次直接消费当前 RHS。
struct RKStorage {
    std::vector<double> q0;
    std::array<std::vector<double>, 3> history;
    std::vector<ScalarRKStorage> registered;
};

/// @brief Solver-owned storage spanning the stages of one explicit step.
struct Workspace {
    System::CompiledTimeRecipe recipe;
    bool active = false;
    bool rhsReady = false;
    int nextStage = 0;
    std::vector<RKStorage> patches;
};

/// @brief 显式配方和守恒量 PISO 预测均执行一次 Q ← Q − dt R，失效物性缓存并消费本次残差。
void forwardEuler(Field& field, Residual& residual, double dt);

/// @brief 开启物理步的显式工作区；多阶段方法保存 Qⁿ 以及所需注册变量，ForwardEuler 不分配这份步首快照。
void begin(Workspace& workspace,
           const std::vector<Field*>& fields,
           State::StateBundle& state,
           const System::CompiledTimeRecipe& recipe,
           FDM::IEquationSystemCoupling* equationSystem);

/// @brief 在 tⁿ + cᵢ·dt 装配当前阶段 RHS，写入 patch 工作区并标记可读。边界准备可写 Ghost，活动 Q 的时间推进在下一操作完成。
void evaluateRHS(Workspace&,int,const std::vector<Field*>&,std::vector<PatchWorkspace>&,State::StateBundle&,const AssembleRHS&);

/// @brief 消费一个阶段的 RHS 并写入对应的场。已评价的 RHS 直接复用，此入口不提交物理时钟。
/// @param[in,out] workspaces 本次推进消费各块已发布的残差。调用期间不得更换块或活动点集。
/// @param[in,out] workspace 保存步首值、仍需复用的历史和下一阶段编号。
/// @param[in] equationSystem 只借用注册变量及其独立 RHS 数组，直至本阶段更新完毕。
void executeStage(
    Workspace& workspace,
    int stageIndex,
    const std::vector<Field*>& fields,
    std::vector<PatchWorkspace>& workspaces,
    State::StateBundle& state,
    FDM::IEquationSystemCoupling* equationSystem,
    const AssembleRHS& assembleRHS,
    const Publish& publish,
    const Validate& validate);

} // namespace SF::Time::Explicit
