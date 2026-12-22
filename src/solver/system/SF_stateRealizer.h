#pragma once

/// @file SF_stateRealizer.h
/// @brief STATE runtime: bind physical authorities and realize requested views.
///
/// @par 接口约定
/// OldTime 在本步快照发布后可读。Stage 在准备结束后可读，参与者全部 RHS 就绪后才能推进；视图句柄借用的存储须仍然有效。
#include "core/system/SF_stateRegistry.h"
#include "core/system/SF_stateViews.h"
#include "SF_runtimeRequirements.h"
#include "core/state/SF_stateBundle.h"
#include <memory>
#include <map>
#include <tuple>
#include <vector>

namespace SF::System {
/// @brief A stable non-owning handle to a base variable.
struct RealizedUnknown {
    const StateSymbol* descriptor=nullptr;
    std::vector<State::DistributedFieldView*> fields;
};
/// @brief A compiler-requested view, independent of equation identity or order.
struct RealizedStateView {
    CompiledStateView descriptor;
    std::vector<State::DistributedFieldView*> fields;
};
/// @brief Solver execution owns temporary storage; StateBundle remains the physical authority.
class StateRealization {
public:
    const RealizedUnknown& at(std::string_view id) const;
    const RealizedStateView& view(std::string_view symbol,StateViewKind kind,
        int stage=-1) const;
    bool requestsView(std::string_view symbol,StateViewKind kind,int stage=-1) const;
    /// @brief Bind a numerical provider's existing array, without allocating a second copy.
    void bindView(std::string_view symbol,StateViewKind kind,
        State::DistributedFieldView& field,int stage=-1);
    /// @brief 准备所选真实视图；相同时间/代次的共享消费者不重复写边界。
    void prepareSpatial(const StateUse&,double time,int stage=-1);
    std::size_t size() const { return unknowns_.size(); }
    /// @brief Scope-qualified reads; binding is stable, availability is per stage.
    std::function<double(int,int)> stageReader(std::string_view symbol,int stages);
    /// @brief 借用原 q0/old 数组；只在本步全部 snapshot 完成后可读，绝不回退 Current。
    std::function<double(int,int)> oldTimeReader(std::string_view symbol);
    /// @brief 借用明确版本和分量的只读数据；不刷新、不同步、不替换版本。
    std::function<double(int,int)> reader(const StateUse&,int stages);
    /// @brief 数值 workspace 的发布代次；物理数组仍使用其原 registry generation。
    /// Borrow an unsliced spatial input on this mesh. Stage and OldTime
    /// access checks run on use, after the corresponding publication barrier.
    std::function<State::DistributedFieldView&()> spatialReader(
        const StateUse&,Field&,int stages);
    using InputRevisions=std::vector<std::pair<StateUse,unsigned long long>>;
    /// Capture dependencies after evaluation. Frozen consumers keep their own capture interval.
    void captureInputs(const std::vector<StateUse>&,InputRevisions&,StateVersion version=StateVersion::Current) const;
    void requireUnchanged(const InputRevisions&,const std::string& consumer) const;
    unsigned long long revision(std::string_view symbol) const;
    unsigned long long revision(const StateUse&) const;
    void publishWorkspace(std::string_view symbol);
    void publishWorkspace(std::string_view symbol,StateViewKind kind);
    /// @brief 关闭上次快照的可读窗口，待全部本步快照完成后才能发布 OldTime。
    void beginOldTime();
    void publishOldTime();
    /// @brief 开始从零计数的阶段，记录阶段时刻并失效该阶段的派生视图。
    void beginStage(int index,int count,double time);
    void stageReady();
    /// @brief 将当前阶段从允许读取切换到允许推进；调用方已完成共同 RHS 屏障。
    void rhsReady();
    void finishStage();
    void requireStageRead(int index,double time) const;
    void requireStageAdvance(int index,double time) const;
    /// @brief provider 已绑定输入版本后，在启动阶段绑定显式声明的派生视图。
    void bindDerivedViews();
    /// @brief 仅供已有 HOW Update callback 调用；读取绝不隐式更新。
    void updateView(std::string_view symbol,StateViewKind kind,int stage=-1);
private:
    enum class StagePhase { Closed, Preparing, Reading, Advancing };
    struct StageEpoch { int index=-1;int oldTimeStep=-1;double time=0;StagePhase phase=StagePhase::Closed; };
    std::shared_ptr<StageEpoch> epoch_=std::make_shared<StageEpoch>();
    State::StateBundle* state_=nullptr;
    const StateRegistry* symbols_=nullptr;
    struct DerivedView {
        CompiledStateView descriptor;
        State::DistributedFieldView field;
        std::function<void()> update;
        std::vector<unsigned long long> versions;
        unsigned long long outputVersion=0;
        bool ready=false;
    };
    std::vector<std::shared_ptr<DerivedView>> derived_;
    void bindDerived(const CompiledStateView& descriptor);
    friend StateRealization realizeState(const StateRegistry&,const RuntimeRequirements&,
        State::StateBundle&,const std::vector<CompiledStateView>&);
    struct ViewStorage {
        std::vector<double> values;
        State::DistributedFieldView field;
    };
    struct SpatialReady {const State::DistributedFieldView* field=nullptr;unsigned long long revision=0;double time=0;int step=-1;};
    std::map<std::tuple<std::string,StateVersion,TargetKind,int>,SpatialReady> spatialReady_;
    std::vector<RealizedUnknown> unknowns_;
    std::map<std::string,unsigned long long> workspaceRevisions_;
    std::vector<RealizedStateView> views_;
    std::vector<std::unique_ptr<ViewStorage>> owned_;
};

/// @brief 需求与实际借用端口逐项对应；不选择binder、不分配、不执行同步。
void validatePhysicalResources(const CompiledExecutionProgram&,const std::vector<ResourceView>&);

/// @brief Startup-only allocation: absent Working/Correction demands allocate nothing.
StateRealization realizeState(const StateRegistry& symbols,
    const RuntimeRequirements& requirements,State::StateBundle& state,
    const std::vector<CompiledStateView>& views={});
} // namespace SF::System
