/// @file
/// @brief 将预测速度及动量响应接入面通量构造，并管理预测与校正通量的发布。
///
/// @par 接口约定
/// 面面积向量决定通量方向。构造需要速度、压力及动量响应；校正使用压力修正差。普通消费者读取已发布结果，无需重算。

#pragma once
#include "scalar/SF_cellBinding.h"
#include "solver/discretization/pressure/SF_rhieChow.h"
namespace SF::SolverAlgorithm {
/// @brief 按已编译的 predictor occurrence 借用速度和响应，接线实际面输出。
BoundEquation bindFaceFlux(const EquationBindingInput&);

/// @brief 单份面数组及发布状态；借用显式 cell 响应，不拥有压力求解器或时间循环。
class FaceFluxExecution {
    const System::CompiledEquationCall& call_;
    const System::CompiledFaceFlux& contract_;
    std::shared_ptr<CellEquationExecution> predictor_;
    State::StateBundle& state_;
    FDM::IExecutionRuntime& runtime_;
    State::DistributedFieldView *pressure_,*physical_;
    State::DistributedFieldView predictedView_,correctedView_;
    std::vector<Pressure::RhieChow::Face> faces_;
    std::vector<std::size_t> exteriorFaces_; ///< 只引用与活动行相邻的物理面。角点、halo 标记和截断连接不能锚定压力。
    std::vector<double> predicted_,corrected_,response_;
    std::vector<unsigned char> pressureDirichlet_;
    unsigned long long consumed_=0,generation_=0,epochGeneration_=0,predictionGeneration_=0;
    EquationInterval interval_;
    bool predictedReady_=false,correctedReady_=false;
    void requireInterval() const;
public:
    FaceFluxExecution(const System::CompiledEquationCall&,std::shared_ptr<CellEquationExecution>,
        State::StateBundle&,FDM::IExecutionRuntime&,System::StateRealization&);
    void beginEpoch();
    /// @brief 保留当前物理区间，使上一阶段的预测及校正面都失效。
    void invalidateFaces();
    /// @brief 要求本阶段的校正面通量已经发布，压力迭代结束后才可消费该版本。
    void requireCorrected() const;
    void predict();
    void reconstruct(std::vector<double>&,const State::DistributedFieldView&);
    void invalidateCorrected() {correctedReady_=false;}
    void publishCorrected();
    void requirePrediction() const;
    /// @return 本地是否存在既连到活动压力行、又对压力修正有响应的定压面。
    bool hasPressureOpening() const;
    /// @brief 串行纯 Neumann 校正钉住参考行前，按外法向核验当前边界体积通量之和 [m³/s]。
    /// @details 读取预测后、可能已多次校正的面数组，不调整边界值或参考压力。
    void requireBalancedBoundaryFlux() const;
    /// @brief 读取已发布的校正面通量。axis 为计算方向，lower 为该方向下面节点的线性索引。
    double published(std::string_view,int axis,int lower) const;
    void synchronize(std::vector<double>&,int,State::ExchangeKind);
    CellEquationExecution& predictor() {return *predictor_;}
    const System::CompiledFaceFlux& contract() const {return contract_;}
    State::DistributedFieldView& pressure() {return *pressure_;}
    std::vector<double>& corrected() {return corrected_;}
    const std::vector<double>& predicted() const {return predicted_;}
    const std::vector<double>& response() const {return response_;}
    const std::vector<unsigned char>& pressureDirichlet() const {return pressureDirichlet_;}
};
}
