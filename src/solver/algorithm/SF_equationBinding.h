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
#include <optional>
#include <memory>
namespace SF::SolverAlgorithm {
class CellEquationExecution;
class FaceFluxExecution;
class VolumeInterval;
struct ConductorFaces;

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
/// @brief 用正时间导数更新一个分量，不写物理场或阶段存储。
/// @param[in] previous 按零起始的阶段下标读取同一分量的历史斜率。只有末次加权组合读取它。
/// @param[in] rhs 本阶段当前斜率。投影预测传入未含当前约束项的显式斜率。
template<class ReadRate>
inline double explicitValue(const System::CompiledTimeRecipe& recipe,int n,double dt,double old,double current,
        double rhs,ReadRate previous) {
    if(recipe.backend()==System::ExplicitStageBackend::SSPRK3)
        return recipe.stage(n).baseWeight*old+recipe.stage(n).incrementWeight*(current+dt*rhs);
    if(n+1<recipe.stageCount() || recipe.stageCount()==1)return old+recipe.stage(n).incrementWeight*dt*rhs;
    double sum=0;const auto weights=recipe.finalWeights();
    for(int i=0;i<n;++i)sum+=weights[i]*previous(i);
    sum+=weights[n]*rhs;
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
    /// @brief 绝对时钟的正整数倍事件 [s]。各分区声明同一周期，选步时并入共同端点，无独立计时器。
    std::optional<double> endpointPeriod;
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
    /// 相体积和动量算子共享已发布的有向面通量，绑定结束后由计划回调保活。
    std::shared_ptr<VolumeInterval> volume;
    std::shared_ptr<ConductorFaces> conductor; ///< 三维电流约束发布网格供稳态导热复用，仅自磁场还需规范面电流。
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
    std::vector<const System::ResidualDefinition*> residuals;
};

void bindVariableCommits(Run::OpRegistry&,const System::ExecutionScope&,State::StateBundle&,System::StateRealization&);
}
