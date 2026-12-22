/// @file SF_equationBinding.h
/// @brief 为普通方程调用查找状态视图、边界值和区间提交端口。
///
/// @par 接口约定
/// 旧物理时间层与上一轮迭代值分别使用。固定时间求解中只能从同一步基值构造候选值；松弛使用上一迭代值。

#pragma once
#include "core/interfaces/SF_solverStepper.h"
#include "solver/system/SF_stateRealizer.h"
#include "solver/algorithm/time/SF_stageGroup.h"
#include "solver/algorithm/SF_stageFlux.h"
#include <map>
#include <memory>
namespace SF::SolverAlgorithm {
class CellEquationExecution;
class FaceFluxExecution;

/// @brief 普通标量/向量共用的 occurrence 资源查找；不创建存储或选择方法。
const FDM::ScalarInstanceData& equationData(const FDM::SolverServices&,const std::string&);
const std::string& fieldPort(const System::CompiledEquationCall&);
void extendNearestInterior(const Field&,std::vector<double>&);
/// @brief 普通数值调用共享的物理区间戳；不选择 dt、不推进 clock。
struct EquationInterval {
    int step=-1;double time=0,dt=0;
    void open(const State::StateBundle&,const std::string&);
    void require(const State::StateBundle&,const std::string&) const;
};
/// @brief 校验并借用普通 Current/Working 场；不创建数组或运行准备。
State::DistributedFieldView& equationField(System::StateRealization&,const System::StateUse&,
    Field&,bool writable=false,bool unsliced=false);
/// @brief 单元素显式recipe组合；输入R为正时间导数，不包含时间或存储所有权。
inline double explicitValue(const System::CompiledTimeRecipe& recipe,int n,double dt,double old,double current,
        double rhs,const std::array<double,4>& increments) {
    if(recipe.backend()==System::ExplicitStageBackend::SSPRK3)
        return recipe.stage(n).baseWeight*old+recipe.stage(n).incrementWeight*(current+dt*rhs);
    if(n+1<recipe.stageCount() || recipe.stageCount()==1)return old+recipe.stage(n).incrementWeight*dt*rhs;
    double sum=0;const auto weights=recipe.finalWeights();
    for(int i=0;i<recipe.stageCount();++i)sum+=weights[i]*increments[i];
    return old+dt*sum/recipe.finalDivisor();
}

/// @brief 绑定读者时可借用已实例化的共享通量。函数本身保留实际 owner。
struct FluxReaders {
    /// Physical step-entry maxima by output symbol. No Stage publication.
    std::map<std::string,std::function<double()>> coefficientBounds;
    std::function<StageMassFluxView(StageFluxIdentity)> mass;
    std::function<double(std::string_view,int,int)> volume;
};

/// @brief 物理区间的启动动作与 dt 提议；带 prepare 的调用先建立状态和边界读取。
struct IntervalBinding {
    std::function<void()> prepare;
    std::function<double()> stepSize;
    std::function<void()> snapshot,accept;
    bool publishesOldTime=false;
};

/// @brief 一次 occurrence 的启动接线。构造时已挂接输出布局，数值操作随后安装。
struct BoundEquation {
    /// @brief 跨调用输出借用在普通实例全部挂接之后完成。
    std::function<void()> attach;
    std::function<void(const FluxReaders&)> connect;
    std::function<void(Run::OpRegistry&)> install;
    Time::TemporalCallbacks stage;
    IntervalBinding interval;
};

/// @brief 启动接线中的实际响应与面 owner。操作只保留自己借用的 owner。
struct EquationBindingPorts {
    FluxReaders readers;
    std::map<std::string,std::shared_ptr<CellEquationExecution>> momentumResponses;
    std::shared_ptr<FaceFluxExecution> faces;
};

/// @brief 调用绑定阶段借用实际执行生命周期的数据；输入及启动端口容器不能被运行回调按引用捕获。
struct EquationBindingInput {
    const System::CompiledEquationCall& call;
    const System::CompiledNumericalSystem& numerical;
    const std::vector<System::BoundaryClosureContract>& boundaries;
    State::StateBundle& state;
    const FDM::SolverServices& services;
    System::StateRealization& views;
    const System::RuntimeRequirements& requirements;
    EquationBindingPorts& ports;
    const double& limit;
    std::vector<const System::ResidualDefinition*> residuals;
};

void bindVariableCommits(Run::OpRegistry&,const System::ExecutionScope&,State::StateBundle&,System::StateRealization&);
}
