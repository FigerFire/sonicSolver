/// @file SF_positivity.h
/// @brief 将 Euler 凸限制绑定到已准备的结构节点、面方向、体积和本阶段步长。
#pragma once

#include "core/config/types/SF_termRecipe.h"
#include "methods/numerics/Flux/SF_convexFlux.h"
#include "methods/numerics/Flux/SF_rusanovEOS.h"
#include "methods/numerics/structured/SF_structured.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace SF::Flux {

/// @brief 本次右端求值的节点观测量，按 Field::getIdx 索引。由块工作区持有。
/// @details 取所有邻接参与面的系数最小值，空集合无约束，记为 1。
struct PositivityFactors {
    std::vector<double> fluxTheta,stateTheta;
};

/// @brief 每轴最大谱半径 [s⁻¹]。步首供选步，阶段供联合分裂权重，两者均需最新物理边界。
/// @details 仅用于已核对的均匀正向直角网格。定值入口虽不积分，仍是首个内面的状态。
inline std::array<double,3> eulerDirectionalRates(const Field& field,
        const Physics::FluidStateModel::Model& model) {
    std::array<double,3> rate{};
    const int g=field.NG();
    const double invWidth[]={field.XiX(g,g,g),field.EtY(g,g,g),field.ZeZ(g,g,g)};
    Math::forInterior(field,[&](int i,int j,int k) {
        double q[5];
        for (int v=0;v<5;++v) q[v]=field(i,j,k,v);
        const auto w=model.closeEuler(q,5);
        for (int d=0;d<3;++d) if (Math::isDirectionActiveIndex(d)) {
            const double local=(std::abs(w.velocity[d])+w.soundSpeed)*invWidth[d];
            if (!(local>0.) || !std::isfinite(local))
                throw std::domain_error("convexFlux: nonpositive or nonfinite directional Euler wave speed.");
            rate[d]=std::max(rate[d],local);
        }
    });
    const double sum=rate[0]+rate[1]+rate[2];
    if (!(sum>0.) || !std::isfinite(sum))
        throw std::domain_error("convexFlux: invalid sum of directional Euler wave speeds.");
    return rate;
}

/// @brief 单次空间求值借用的几何、每方向分裂权和观测数组。只限制面工作量，不修改物理场。
class ConvexEulerStage {
    const Field& field_;
    const Physics::FluidStateModel::Model& model_;
    PositivityFactors& factors_;
    double reserve_;
    std::array<double,3> splitTime_{}; ///< 2 dt / w_d [s]，w_d 由阶段方向谱半径归一化。
    [[noreturn]] void faceError(int i,int j,int k,Math::Dir d,const std::exception& error) const {
        std::ostringstream message;
        message<<"convexFlux face ("<<i<<","<<j<<","<<k<<"), axis="<<d
               <<", 2 dt / weight="<<splitTime_[d]<<": "<<error.what();
        throw std::runtime_error(message.str());
    }
public:
    /// @param[in] field 已完成本阶段边界准备的五分量 Euler 场。
    /// @param[in,out] factors 清空上次因子并收集本阶段最低保留比例。
    /// @param[in] dt 本次前向 Euler 子更新使用的完整步长 [s]。
    ConvexEulerStage(const Field& field,const Physics::FluidStateModel::Model& model,
                     PositivityFactors& factors,const FDM::ConvexFluxLimiting& rule,double dt)
        :field_(field),model_(model),factors_(factors),reserve_(rule.reserve) {
        if (!(dt>0.) || !std::isfinite(dt))
            throw std::domain_error("convexFlux: invalid Euler update time step.");
        const auto rate=eulerDirectionalRates(field,model);
        const double sum=rate[0]+rate[1]+rate[2];
        for (int d=0;d<3;++d)
            if (Math::isDirectionActiveIndex(d)) splitTime_[d]=2.*dt*(sum/rate[d]);
        factors_.fluxTheta.assign(field.TotalSize(),1.);
        factors_.stateTheta.assign(field.TotalSize(),1.);
    }

    /// @brief 先对两侧面状态分别作凸限制，调用原面通量核，再对两侧共用的反扩散量限制一次。
    /// @param[in] i,j,k 下面节点的含 halo 索引，d 从低索引指向高索引。
    /// @param[in] left,right 同一模板内相邻两节点的阶段输入。
    /// @param[in,out] qL,qR 左右高阶状态。以下修改只作用于面局部数组。
    /// @param[out] flux 限制后的单位面积有向通量，调用方再乘一次面积。
    template<class Compute>
    void face(int i,int j,int k,Math::Dir d,const double left[5],const double right[5],
              double qL[5],double qR[5],const double normal[3],double area,
              double flux[5],const Compute& compute) const {
        double stateTheta;
        try {
            const double l=Numerics::ConvexFlux::limitState(left,qL,reserve_);
            const double r=Numerics::ConvexFlux::limitState(right,qR,reserve_);
            stateTheta=std::min(l,r);
            compute(qL,qR,normal,flux);
        } catch (const std::exception& error) {
            faceError(i,j,k,d,error);
        }
        limitCandidate(i,j,k,d,left,right,normal,area,flux,stateTheta);
    }

    /// @brief 检查同一正向候选通量对两端的影响，更新工作区内的两份最小保留比例。
    /// @param[in] stateTheta 两侧重构态保留比例的较小值。直接组合物理节点通量时无需限制面态，取 1。
    /// @param[in,out] flux 单位面积面通量。面积只进入可行域尺度，写回后尚未乘面积。
    void limitCandidate(int i,int j,int k,Math::Dir d,const double left[5],const double right[5],
                        const double normal[3],double area,double flux[5],double stateTheta) const {
        try {
            int di,dj,dk;
            Math::dirOffset(d,di,dj,dk);
            const auto scale=[&](int x,int y,int z) {
                const int at[]={x,y,z}, extent[]={field_.NX(),field_.NY(),field_.NZ()};
                if (at[d]<field_.NG() || at[d]>=field_.NG()+extent[d] ||
                    field_.isSolverBoundaryPoint(x,y,z) || !Math::isSolvedFluidCell(field_,x,y,z)) return 0.;
                // 半体积的法向只有一个内面，分得完整 w_d，抵消逆体积中的 2。
                // 切向仍有两面各分 w_d/2，传入的面积已减半，需使用 2J。
                const int wall=field_.slipWallNormal(x,y,z);
                const bool tangent=wall && std::abs(wall)!=static_cast<int>(d)+1;
                return splitTime_[d]*area*field_.Jac(x,y,z)*(tangent?2.:1.);
            };
            const double a=scale(i,j,k),b=scale(i+di,j+dj,k+dk);
            if (a==0. && b==0.) return;
            const double theta=Numerics::ConvexFlux::limitFlux(left,right,a,b,flux,reserve_,[&](double low[5]) {
                Numerics::RusanovEOS::faceFlux(model_,left,right,
                    {normal[0],normal[1],normal[2]},low,5);
            });
            for (const int index:{field_.getIdx(i,j,k),field_.getIdx(i+di,j+dj,k+dk)}) {
                factors_.fluxTheta[index]=std::min(factors_.fluxTheta[index],theta);
                factors_.stateTheta[index]=std::min(factors_.stateTheta[index],stateTheta);
            }
        } catch (const std::exception& error) {
            faceError(i,j,k,d,error);
        }
    }
};

} // namespace SF::Flux
