/// @file
/// @brief 沿有向面将六个守恒节点的分裂通量投影到特征空间并作五阶重构。
///
/// @par 接口约定
/// 模板宽度及固定面的处理方式由所选方法和几何决定。状态重构与分裂通量重构的输入不同；近壁面按绑定的计划取支撑。

#pragma once

#include "SF_WENO.h"
#include "core/state/SF_fluidStateModel.h"
#include "methods/numerics/convection/SF_WENO5.h"

#include <algorithm>
#include <array>

namespace SF::Flux::FDWeno {

using Physics::FluidStateModel::EulerState;

/// @brief 把单个状态的物理速度投影到传入的法向。
inline double normalVelocity(const EulerState& state, const double* normal) {
    return state.velocity[0]*normal[0]+state.velocity[1]*normal[1]+state.velocity[2]*normal[2];
}

/// @brief 由状态模型闭合五分量模板节点并检查压力、密度、声速和速度是否可用于特征分裂。
inline EulerState closeNode(const Physics::FluidStateModel::Model& model, const double* q) {
    const auto node=model.closeEuler(q,5);
    if (!(node.density>0 && node.pressure>0 && node.soundSpeed>0)
            || !std::isfinite(node.density) || !std::isfinite(node.pressure) || !std::isfinite(node.soundSpeed)
            || !std::all_of(node.velocity.begin(),node.velocity.end(),[](double u){return std::isfinite(u);}))
        throw std::runtime_error("FDWENO5 requires finite physical stencil states and positive sound speed.");
    return node;
}

/// @brief Build a single oriented face flux from split nodal fluxes.
/// @param[in] q 围绕目标面的六个节点，各含五个守恒分量，左右中心节点为 q[2] 和 q[3]。
/// @param[in] cofactor 正计算方向的三分量面积向量。
/// @param[out] result 包含面积因子的五分量数值通量。
/// @param[in] recipe 编译时已选定的分裂及 LF 波速策略。
/// @param[in] gamma 特征变换和理想气体分裂使用的比热比。
/// @param[in] model 为当前模板提供压力、速度及声速的闭合模型。
inline void face(const double (&q)[6][5], const double* cofactor, double* result,
                 const FDM::TermRecipe& recipe, double gamma,
                 const Physics::FluidStateModel::Model& model) {
    const double area=std::hypot(cofactor[0],cofactor[1],cofactor[2]);
    if (!(area>0) || !std::isfinite(area)) throw std::runtime_error("FDWENO5: invalid face area.");
    const double n[]={cofactor[0]/area,cofactor[1]/area,cofactor[2]/area};
    double reference[5];
    for (int k=0;k<5;++k) reference[k]=0.5*(q[2][k]+q[3][k]);
    const auto center=closeNode(model,reference);
    double left[25],right[25];
    Riemann::buildCharacteristicMatrix(center.velocity.data(),center.soundSpeed,
        (reference[4]+center.pressure)/center.density,n,gamma,left,right);

    const bool lf=recipe.flux()==FDM::FluxSplitter::LaxFriedrichs;
    double positive[6][5], negative[6][5];
    std::array<double,5> alpha{};
    for (int j=0;j<6;++j) {
        const auto state=closeNode(model,q[j]);
        if (!lf) {
            double plus[5], minus[5];
            Riemann::splitStegerWarming(state.density,state.velocity.data(),state.soundSpeed,n,gamma,plus,minus);
            Riemann::gemv5(left,plus,positive[j]);
            Riemann::gemv5(left,minus,negative[j]);
            continue;
        }
        const double un=normalVelocity(state,n);
        const double c=state.soundSpeed;
        // Matches rows of L and columns of R: contact, two shears, acoustic -, acoustic +.
        const double lambda[]={un,un,un,un-c,un+c};
        for (int k=0;k<5;++k) alpha[k]=std::max(alpha[k],std::abs(lambda[k]));
        const double p=state.pressure;
        const double physical[]={q[j][0]*un,q[j][1]*un+p*n[0],q[j][2]*un+p*n[1],
            q[j][3]*un+p*n[2],(q[j][4]+p)*un};
        Riemann::gemv5(left,physical,positive[j]);
        Riemann::gemv5(left,q[j],negative[j]);
    }
    if (lf) {
        if (recipe.waveSpeed()==FDM::WaveSpeed::StencilMax)
            alpha.fill(*std::max_element(alpha.begin(),alpha.end()));
        for (int j=0;j<6;++j) for (int k=0;k<5;++k) {
            const double g=positive[j][k];
            const double dissipation=alpha[k]*negative[j][k];
            positive[j][k]=0.5*(g+dissipation);
            negative[j][k]=0.5*(g-dissipation);
        }
    }

    double characteristic[5];
    for (int k=0;k<5;++k) {
        double plus[5], minus[5];
        for (int s=0;s<5;++s) {
            plus[s]=positive[s][k];
            minus[s]=negative[5-s][k];
        }
        characteristic[k]=WENO5::weno5_core(plus)+WENO5::weno5_core(minus);
    }
    Riemann::gemv5(right,characteristic,result);
    for (int k=0;k<5;++k) {
        result[k]*=area;
        if (!std::isfinite(result[k])) throw std::runtime_error("FDWENO5 produced a non-finite face flux.");
    }
}

} // namespace SF::Flux::FDWeno
