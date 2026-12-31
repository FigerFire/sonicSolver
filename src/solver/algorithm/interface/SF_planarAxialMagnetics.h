#pragma once
/// @file SF_planarAxialMagnetics.h
/// @brief 给定轴向场强时，按端点相分布求磁矢势与截面磁场，向载流体提供洛伦兹力和焦耳热。
#include "SF_planarGrid.h"
#include "core/config/types/SF_axialMagnetics.h"
#include "solver/algorithm/pressure/SF_faceProjection.h"

namespace SF::SolverAlgorithm {
/// @brief 同一物理区间内的磁静力工作区。无独立时钟或通信器，固定几何和磁导率允许复用面响应与矩阵。
class PlanarAxialMagnetics {
public:
    using Array=std::vector<double>;
    /// @param[in] grid,input 借用的固定网格和不可变模型。绑定时计算并发布正轴面响应、已知边界项。
    PlanarAxialMagnetics(const PlanarGrid& grid,const FDM::AxialMagneticsInput& input);
    /// @brief 求初始或相交接完成后的候选端点。由区间接受操作统一写回物理状态。
    /// @param[in] alpha,occupied 规范单元的气相体积分数和可选点相占位，与电导率混合律所需份额一致。
    void solve(const Array& alpha,const Array* occupied);
    /// @return 下一时间区间由旧载流加速度给出的本地步长上界 [s]，仍由流体统一归约。
    double stepLimit(double cfl,double maximum,double minimumDensity) const;
    /// @return 当前解的 xy 载流力 [N/m³]。本地活动格和规范面的活动端点可读，至下次 solve 为止。
    const Array& force() const {return force_;}
    /// @brief 最近一次求解的绝对 A_z [T m]、电导率 [S/m]、焦耳热 [W/m³]、轴向电流 [A/m²] 及 B [T]。
    ///        本地活动格可读，磁感应强度的 axis 为 0 或 1。不存在轴向磁场分量。
    double potential(int c) const {return origin_+potential_[c];}
    double conductivity(int c) const {return conductivity_[c];}
    double heating(int c) const {return heat_[c];}
    double currentZ(int c) const {return jz_[c];}
    double induction(int c,int axis) const {return induction_[axis*grid_.total+c];}
    /// @brief 报告已接受端点的安培平衡与磁场能离散恒等式，只按物理面、规范单元计一次。
    void report(int step,double time) const;
private:
    const PlanarGrid& grid_;
    const FDM::AxialMagneticsInput& input_;
    Pressure::FaceProjection projection_;
    double origin_; ///< 首个定值面给出的磁矢势零点。行解和能量恒等式均用相对量。
    Array potential_,conductivity_,jz_,heat_,induction_,force_;
    Array predicted_,response_,flux_; ///< 正轴已知项、标量响应和 −∂d Az/μ，按规范面槽排列。
    enum Index {Left,Right,Bottom,Top,Current,Joule,ForceX,ForceY,Energy,SourceWork,BoundaryWork,Columns};
    Array sums_;
    double residual_=0.,maxForce_=0.;
    /// @return 外边界或流动模型显式指定的内台阶边界编号。
    int boundary(const PlanarGrid::Face& face) const;
};
} // namespace SF::SolverAlgorithm
