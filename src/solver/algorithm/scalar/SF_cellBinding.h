/// @file SF_cellBinding.h
/// @brief 按一次 cell 方程调用绑定输入、边界、阶段工作区及输出发布。
///
/// @par 接口约定
/// 一次方程调用持有自己的瞬态工作区，读取指定版本后形成候选状态及响应。校验发布与写回物理量有各自入口。

#pragma once
#include "solver/algorithm/SF_equationBinding.h"
#include "solver/system/SF_cell.h"
#include "solver/boundary/SF_planeWall.h"
#include "solver/boundary/SF_immersedLinks.h"
namespace SF::SolverAlgorithm {
/// @brief 单次 HOW occurrence 的 cell 数值数组；借用物理 STATE/边界，不拥有 clock 或循环。
class CellEquationExecution {
    const System::CompiledEquationCall& call_;
    const System::CompiledCellEquation& contract_;
    const System::CompiledNumericalSystem& numerical_;
    State::StateBundle& state_;
    System::StateRealization& realized_;
    FDM::IExecutionRuntime* runtime_;
    Field& mesh_;
    struct FieldPort {
        State::DistributedFieldView* view;
        std::weak_ptr<const FDM::ScalarEquationData> data;
        std::vector<unsigned char> boundary;
        std::array<bool,6> sides{};
        unsigned long long prepared=~0ULL;double time=0;
        std::vector<std::size_t> ordinary; ///< 按实际写入顺序引用普通条件，排除相容算法拥有的速度开口。
        std::vector<unsigned char> projectedHalo; ///< 定压开口第一层域外 p，通用存储填充不得覆盖。
    };
    std::vector<FieldPort> fields_;
    std::vector<Boundary::PlaneWall> walls_;
    std::vector<Discretization::CellFace> faces_;
    std::vector<Discretization::CellFaceGeometry> faceMetrics_;
    std::vector<unsigned char> pressureDirichlet_;
    std::vector<double> advectiveFlux_;
    void bindFaces(const FDM::ScalarEquationData& velocity,const FDM::ScalarEquationData* pressure,
                   const std::vector<int>& candidates);
    std::optional<Boundary::ImmersedLinks> links_;
    const State::DistributedFieldView* wallVelocity_=nullptr;
    unsigned long long wallRevision_=~0ULL;
    using ViewReader=std::function<State::DistributedFieldView&()>;
    struct SpatialTerm {
        const System::CompiledSpatialBinding* compiled;
        System::PrimitiveMomentumSource source;
        ViewReader coefficient;
        bool prepareCoefficient=false;
    };
    std::vector<SpatialTerm> terms_;
    std::vector<ViewReader> gradients_;
    State::DistributedFieldView workingView_;
    State::DistributedFieldView* physical_;
    std::vector<double> working_,candidate_,rhs_,old_,stage_,withoutGradient_;
    std::vector<std::vector<double>> increments_; ///< 只保存后续组合仍要读的斜率，压力投影保存校正后的有效斜率。
    State::DistributedFieldView oldView_,stageView_;
    int nextStage_=-1;double evaluationTime_=0;
    // 当前阶段的响应区间 βᵢ Δt。候选量冻结至约束迭代结束，不重新推进显式项。
    double projectionDt_=0.;
    bool stageCandidateReady_=false;
    void assembleProjection();
    void evaluate(State::DistributedFieldView&);
    const std::vector<double>* base_=nullptr;
    std::vector<double> previousIterate_;
    int frozenStep_=-1,fixedIteration_=0;
    std::vector<int> cells_; ///< 仅规范持有的行。面归属独立，在绑定时遍历含本地副本的候选行。
    bool retainWorking_=false,ready_=false,assembled_=false,inputsBound_=false;
    unsigned long long revision_=0,preparedRevision_=~0ULL,predictionRevision_=0,potentialRevision_=0;
    EquationInterval interval_;
    int preparedStep_=-1,updated_=-1;
    unsigned long long generation_=0;
    double preparedTime_=0;
    void prepareField(FieldPort&,State::DistributedFieldView&,const State::DistributedFieldView* velocity=nullptr);
    std::vector<std::function<double()>> stressBounds_;
    void prepareAdvection(const State::DistributedFieldView&);
    double transportLimit(const std::vector<double>& flux,
        const std::vector<Discretization::CellEquation::Contribution>& published,double stressBound=0) const;
public:
    CellEquationExecution(const System::CompiledEquationCall&,const System::CompiledNumericalSystem&,
        State::StateBundle&,const FDM::SolverServices&,System::StateRealization&,bool responseRequired,
        const std::vector<System::BoundaryClosureContract>&);
    void snapshot();
    void prepareStage(const Run::ExecutionContext&);
    void evaluateStage(const Run::ExecutionContext&);
    void advanceStage(const Run::ExecutionContext&);
    void validatePublish();
    void publish();
    void bindInputs(const FluxReaders&);
    void begin();
    double stepSize();
    void assemble();
    void advance();
    void accept() const;
    void prepareOutput(State::DistributedFieldView&,bool force=false);
    /// @brief 读响应前按版本准备两场。就地更新时，发布代次尚未前进，显式标记哪个内点场已变。
    enum class BoundaryUpdate { Read, VelocityChanged, PotentialChanged, PairChanged };
    /// @param[in,out] velocity 当前预测或校正使用的速度。Read 或 PairChanged 时准备其端点及外层。
    /// @details 就地更新该响应绑定的物理势场端点和外层，不写压力修正量。
    void prepareResponseBoundary(State::DistributedFieldView& velocity,BoundaryUpdate update);
    void copyToPhysical();
    void invalidateWorking() {ready_=false;}
    void freezeBase();
    void beginFixedIteration();
    /// @brief 借用同一物理步的旧值，将本阶段的有效时间系数和当前壁面版本绑定到速度响应。
    void beginProjectionStage(const Run::ExecutionContext&);
    /// @brief 在速度、压力、面通量校正后，保留下一阶段需要的投影增量。物理时钟保持不变。
    void endProjectionStage(const Run::ExecutionContext&);
    /// @return 当前预测的压力响应时间尺度 [s]。普通 Step 取整个物理区间。
    double responseInterval() const { return numerical_.projectedStages()?projectionDt_:state_.dt; }
    bool hasFrozenBase() const {return frozenStep_==state_.step;}
    const std::vector<double>& previousIterate() const {return previousIterate_;}
    void requireResponse() const;
    /// @return 当前有效时间区间除以已编译的正恒定容量。只对实际绑定响应的预测器有意义。
    double momentumResponse() const;
    /// @brief 从固定面表的规范持有者复制三个方向的面槽，通量按方向转号，系数保留符号。
    void synchronizeFaces(std::vector<double>& values,State::ExchangeKind kind) const;
    /// @return 本地负责计算的唯一有向面。压力路径的固定度量与之按下标一一对应。
    const auto& faces() const {return faces_;}
    const auto& faceMetrics() const {return faceMetrics_;}
    const auto& pressureDirichlet() const {return pressureDirichlet_;}
    const System::CompiledEquationCall& call() const {return call_;}
    const std::vector<double>& candidate() const {return candidate_;}
    unsigned long long generation() const {return generation_;}
    /// @return 固定网格上的截断连接和本次实际速度压力版本的样本。面和压力操作借用至响应解除绑定。
    const Boundary::ImmersedLinks* links() const {return links_ ? &*links_ : nullptr;}
    /// @return 当前响应是否必须在同一版本上联合准备 U、p 的外边界或浸入样本。
    bool hasCoupledBoundary() const {return links_.has_value() || !walls_.empty();}
    const std::vector<int>& cells() const {return cells_;}
    const std::vector<unsigned char>& boundary() const {return fields_.front().boundary;}
    const std::array<bool,6>& sides() const {return fields_.front().sides;}
    State::DistributedFieldView& physical() {return *physical_;}
    State::DistributedFieldView& output() {return call_.target.kind==System::TargetKind::Working?workingView_:*physical_;}
    State::DistributedFieldView& working() {return workingView_;}
};
}
