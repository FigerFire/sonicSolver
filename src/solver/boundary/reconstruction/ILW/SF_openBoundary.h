#pragma once
/// @file SF_openBoundary.h
/// @brief 端面特征约束和法向 ILW 相容关系。局部基依次为外法向和两个正轴切向。
#include "core/config/SF_configTypes.h"
#include "methods/math/discrete/SF_oneSidedTaylor.h"

namespace SF::Boundary::Characteristic {
/// @brief 局部 (Un, Ut1, Ut2, p, T, μeff, κ) 采用 SI 单位。最后两项仅用于黏性相容关系。
using Values=std::array<double,7>;
using Direction=std::array<double,3>;
/// @brief 将内侧出域信息与物理约束联立，返回端面值。shift 是入射不变量增量 [m/s]。
/// @param[in] direction 入口方向投影到局部基，出口不使用。
Values traceState(const FDM::CharacteristicPatch& bc,const ThermophysicalContract& gas,
                  Values q,double sound,Direction direction,double shift);

/// @brief 一个完整笛卡尔端面的阶段导数表。线编号为 i + size[0]*j，i、j 是两个切向索引。
/// @details 先给每个节点 setLine，再一次性 impose。外部不读取未闭合的一阶法向导数。
class OpenFace {
    using Jet=std::vector<Values>;
    int order_;
    Direction h_;
    std::array<int,2> size_;
    std::array<bool,2> periodic_;
    bool viscous_;
    Math::Polynomial::OneSidedTaylor extrapolation_;
    std::vector<double> first_,second_;
    std::vector<Jet> lines_;
    std::vector<Values> normal_;
    Values sample(int i,int j,int derivative) const;
    Values compatible(int i,int j,const FDM::CharacteristicPatch&,const ThermophysicalContract&,
                      Direction direction,double incidentRate) const;
public:
    /// @param[in] h 步长 [m]，按局部基排列，非活动切向为 0。周期长度包含重复端点。
    OpenFace(FDM::ExteriorReconstruction selected,Direction h,std::array<int,2> size,
             std::array<bool,2> periodic,bool viscous);
    /// @brief 读取最近的 2r 个真实内点，计算出域信息及约束后的端面值，返回本阶段局部状态。
    Values setLine(int line,const std::vector<Values>& inward,const FDM::CharacteristicPatch& bc,
                   const ThermophysicalContract& gas,Direction direction,double shift);
    /// @brief 所有端面值就绪后联立时间相容关系。incidentRate 是本阶段 dJ-/dt [m/s²]。
    void impose(const FDM::CharacteristicPatch& bc,const ThermophysicalContract& gas,
                Direction direction,double incidentRate);
    /// @return 法向 layer 层处的局部状态，0 为端面，正数为外层。输运在状态模型中重算。
    Values at(int line,int layer) const;
};
}
