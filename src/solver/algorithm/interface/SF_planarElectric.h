#pragma once
/// @file SF_planarElectric.h
/// @brief 给定磁场下的电流无散约束。与压力复用有向面投影算法，独立持有电势代数行和临时电流。
#include "SF_planarGrid.h"
#include "core/config/types/SF_electric.h"
#include "solver/algorithm/pressure/SF_faceProjection.h"

namespace SF::SolverAlgorithm {
/// @brief 由同一物理区间持有。每个活动格一行电势，电导率、面电流、热和力全部来自一次电势解。
class PlanarElectric {
public:
    using Array=std::vector<double>;
    /// @param[in] grid,input 借用固定拓扑、已就绪的格宽和只读模型，生命周期覆盖本工作区。
    /// @param[out] field 指定空间梯度时借用并初始化 STATE 的 magneticZ [T]，含一层副本。常量时为空。
    PlanarElectric(const PlanarGrid& grid,const FDM::ElectricInput& input,Array* field);
    /// @brief 静电供气先投影有向电流，不动步首力、热或积分。返回工作区中已 COPY 的规范面 J [A/m²]。
    /// @param[in] alpha,occupied 端点气相率与可选占位，必须保持不变直至同一端点的 solve。
    const Array& projectInlet(const Array& alpha,const Array* occupied);
    /// @brief 初始或投影及交接完成后求电势与功率。若已有同一端点的供气电流则直接结算，均不提交物理场。
    /// @details 面响应按实际法向半格与可选电极比接触电阻串联，投影借用与压力相同的只读规范行格宽。
    ///          每个规范面仅产生一份有向电流密度，COPY 后两相邻格各用自己的半格核算热和功。
    /// @param[in] alpha,velocity 端点气体分数和本征速度 [m/s]，含一层副本。速度按 xy 分量连续存放。
    /// @param[in] occupied 可选点相占位，须与电导率混合律中第三份额一致。
    /// @param[in] faces 同一端点的本征面速度 [m/s]。规范面已 COPY，若发生点相交接须先恢复端点本征速度。
    void solve(const Array& alpha,const Array& velocity,const Array& faces,const Array* occupied);
    /// @return 选择 oppositeFaces 时动生项与机械功使用的面平均速度 [m/s]。两个分量，直至下次求解。
    const Array& electricVelocity() const {return pairedVelocity_;}
    /// @return 当前投影后的正轴电流密度 [A/m²]。电极速度迭代只读本区持有的入口面。
    const Array& faceCurrent() const {return flux_;}
    /// @brief 以已接受的电磁加速度和动生电流阻尼限制下一步。局部上界由流体统一归约。
    double stepLimit(double cfl,double maximum,double minimumDensity) const;
    /// @return 规范行及一层邻格上的载流体力密度 [N/m³]，按 xy 分量排列，到下一次 solve 前有效。
    const Array& force() const {return force_;}
    /// @return 最新候选的电势 [V]，初值求解前不可读。零电导格返回约定基准，物理电势仅在导电格定义。
    double potential(int cell) const {return origin_+potential_[cell];}
    /// @return 电导率 [S/m]、仅电解质内部的体积焦耳功率 [W/m³] 和半面还原电流密度 [A/m²]，与力同一版本。
    double conductivity(int cell) const {return conductivity_[cell];}
    double heating(int cell) const {return heat_[cell];}
    double current(int cell,int axis) const {return current_[axis*grid_.total+cell];}
    /// @return solve 完成后某一物理侧的全域外向电流 [A/m]，按 −x,+x,−y,+y 排列。供同端点气量核算。
    double terminalCurrent(std::size_t side) const {return sums_.at(side);}
    /// @brief 接受后记录本次电流约束、外向电极电流及功率 [W/m]。接触层按侧单列，每个物理面只累计一次。
    void report(int step,double time) const;
private:
    const PlanarGrid& grid_;
    const FDM::ElectricInput& input_;
    Pressure::FaceProjection projection_;
    const Array* field_; ///< 每格外场借用已绑定的物理存储，不为电流另存一份。
    double magneticZ(int c) const {return field_?(*field_)[grid_.fieldCell(c)]:input_.magneticZ;}
    const Array* pendingAlpha_=nullptr;
    const Array* pendingOccupied_=nullptr;
    /// @brief 投影电流密度。仅省略动生项的静电供气允许先投影、稍后补上功率所需的速度。
    void project(const Array& alpha,const Array* velocity,const Array* occupied);
    /// @return 正轴向动生场分量 [V/m]。格心速度按 xy 两列存放。
    double emf(const Array* velocity,int cell,int axis) const;
    double damping_=0.; ///< 当前分区 max |Bz|² max σ [kg/(m³ s)]，用于全系统同一限步。
    double origin_=0.; ///< 全绝缘用给定参考值，存在电极时用第一电极电势，工作区只解相对势。
    Array potential_,conductivity_,current_,heat_,force_;
    /// 仅在有绝缘相时按四邻面判定导电连通片，实际面响应 COPY 后共同更新。正电导支撑未变时复用。
    Pressure::FaceProjection::ElectricalRegions regions_;
    Array pairedVelocity_; ///< 由规范行上实际相对两面的本征速度还原。静电预投影后单独 COPY 一层。
    Array predicted_,conductance_,flux_; ///< 含已知项的电流密度、每伏电流响应和校正面电流，均按规范面排列。
    enum Index {Left,Right,Bottom,Top,Power,Joule,Mechanical,ForceX,ForceY,FixedFaceWork,CellWork,Contact};
    /// 接触列由 Contact+物理面组号索引。与体积功率一次 SUM，理想电极保持原列宽。
    Array sums_;
    double divergence_=0.,maxForce_=0.;
    /// @return 实际物理 patch 号。网格内台阶与流场使用同一个显式映射。
    int boundary(const PlanarGrid::Face& face) const;
};
} // namespace SF::SolverAlgorithm
