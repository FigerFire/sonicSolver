/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_div.h
/// @brief 对流通量散度离散算子 (convective flux divergence).
///
/// 每个对流格式是一个独立的命名空间，内部提供统一的 div() 接口。
/// div 计算 ∇·F_c(Q) 时先将界面数值通量写入FluxField，
/// 再统一装配到结构方向残差缓存供 Math::spatialResidual 取散度。

#include "SF_field.h"
#include "SF_config.h"
#include "core/interfaces/SF_observer.h"
#include "methods/numerics/structured/SF_structured.h"
#include "solver/discretization/convection/SF_WENO.h"
#include "solver/discretization/convection/SF_fdWeno.h"
#include "solver/discretization/convection/SF_positivity.h"

#include "methods/numerics/Flux/SF_hllc.h"
#include "methods/numerics/Flux/SF_lw.h"
#include "methods/numerics/Flux/SF_lxF.h"
#include "methods/numerics/Flux/SF_roe.h"
#include "methods/numerics/Flux/SF_rusanovEOS.h"
#include "methods/numerics/Flux/SF_sw.h"

// 对流底层模块
#include "methods/numerics/convection/SF_WENO3.h"
#include "methods/numerics/convection/SF_WENO5.h"
#include "methods/numerics/convection/SF_TENO5.h"
#include "methods/numerics/convection/SF_teno6.h"
#include "methods/numerics/convection/SF_WENO7.h"

#include <cstdlib>
#include <stdexcept>

namespace SF {

namespace DivDetail {

/// @brief 通用WENO对流装配：WENO负责界面重构，flux负责面通量。
/// @param[in,out] fluxField 由调用者提供的有向面数组，选定方向的面通量写回这里。
/// @param[in] gamma 理想气体比热比。
/// @param[in,out] residual 本次装配写入的方程残差工作区。
/// @param[in] thermodynamics 供需要状态闭合的数值通量读取的流体状态模型。
/// @param field 结构网格场。
/// @param fluxMethod 用户选择的面通量方法。
/// @param dt 当前时间步，Lax-Wendroff 直接读取，正性限制通过本阶段分裂权读取。
/// @param[in] positivity 可选的正性分裂权与观测工作区，只在本阶段有效。
/// @param[in] smoothFlux 完整光滑模板上的通量构造。central6 只对 TENO6 物理六点面生效。
/// @param[out] selection 可选的节点计数工作区。以零初始化后逐面累加，记录限制前的候选选择。
/// @param plan 绑定的面操作和近壁通量。
/// @tparam Scheme 由同一重构选择确定单侧取样数、面支撑与最少邻区层数。
/// @param wenoCore 标量WENO核函数。
template <FDM::ConvectionScheme Scheme, typename WenoCore>
inline void wenoDiv(Field& field, FluxField& fluxField, Residual& residual,
                    FDM::FluxSplitter fluxMethod,
                    double dt,
                    const Flux::FacePlan& plan,
                    double gamma,
                    const Physics::FluidStateModel::Model& thermodynamics,
                    WenoCore&& wenoCore,const Flux::ConvexEulerStage* positivity,
                    FDM::SmoothFlux smoothFlux=FDM::SmoothFlux::ReconstructedStates,
                    std::vector<FDM::FaceSelectionCount>* selection=nullptr) {
    constexpr int requiredGhost=FDM::stateHaloWidth(Scheme);
    constexpr int NStencil=2*requiredGhost;
    constexpr int ScalarWidth=FDM::stateScalarWidth(Scheme);
    if (!Math::checkGhostDepth(field, requiredGhost, FDM::toString(Scheme))) std::exit(1);
    if (selection) {
        if (Scheme!=FDM::ConvectionScheme::TENO6 || smoothFlux!=FDM::SmoothFlux::Central6)
            throw std::invalid_argument("Face selection counts require smoothFlux central6 on TENO6.");
        selection->assign(field.TotalSize(),{});
    }

    Flux::computeAllFluxes<NStencil>(field, fluxField,
        [&](const auto& s, const auto& m, auto* f,
            int i, int j, int k, Math::Dir d) {
            const auto compute=[&](const double qLeft[5], const double qRight[5],
                                   const double normal[3], double out[5]) {
                    switch (fluxMethod) {
                    case FDM::FluxSplitter::StegerWarming:
                        Flux::StegerWarmingFlux::flux(
                            qLeft, qRight, normal, out, gamma);
                        return;
                    case FDM::FluxSplitter::Rusanov:
                        Numerics::RusanovEOS::faceFlux(
                            thermodynamics, qLeft, qRight,
                            {normal[0], normal[1], normal[2]}, out, 5);
                        return;
                    case FDM::FluxSplitter::LaxFriedrichs:
                        Flux::LaxFriedrichsFlux::flux(
                            qLeft, qRight, normal, out, gamma);
                        return;
                    case FDM::FluxSplitter::Roe:
                        Flux::RoeFlux::flux(
                            qLeft, qRight, normal, out, gamma);
                        return;
                    case FDM::FluxSplitter::HLLC:
                        Flux::HLLCFlux::flux(
                            qLeft, qRight, normal, out, gamma);
                        return;
                    case FDM::FluxSplitter::LaxWendroff:
                        Flux::LaxWendroffFlux::flux(
                            qLeft, qRight, normal, dt,
                            Flux::faceSpacing(field, i, j, k, d, normal),
                            out, gamma);
                        return;
                    case FDM::FluxSplitter::UpwindAdvection:
                        throw std::runtime_error(
                            "Primitive advective upwind cannot enter characteristic WENO.");
                    }
                    throw std::runtime_error(
                        "Unknown reconstructed-face numerical flux.");
            };
            // 一张面只作一次选择。全模板条件是正反两次、五个特征分量的交集。
            // 模板跨越物理端面时，按该端面已声明的外延和双状态通量计算。
            bool useCentral=false;
            if constexpr (Scheme==FDM::ConvectionScheme::TENO6) {
                const int at[]={i,j,k},size[]={field.NX(),field.NY(),field.NZ()};
                const int first=field.NG();
                useCentral=smoothFlux==FDM::SmoothFlux::Central6 &&
                           at[d]-2>=first && at[d]+3<first+size[d];
            }
            const auto reconstruct=[&](const auto& samples) {
                if constexpr (Scheme==FDM::ConvectionScheme::TENO6) {
                    const auto selection=wenoCore(samples);
                    useCentral=useCentral && selection.fullStencil;
                    return selection.value;
                } else return wenoCore(samples);
            };
            Flux::characteristicWENOFaceFlux<NStencil,ScalarWidth>(
                s,m,f,reconstruct,[&](double qLeft[5],double qRight[5],
                                  const double normal[3],double area,double out[5]) {
                    if constexpr (Scheme==FDM::ConvectionScheme::TENO6) {
                        if (selection) {
                            const int at[]={i,j,k},size[]={field.NX(),field.NY(),field.NZ()};
                            if (at[d]>=field.NG() && at[d]+1<field.NG()+size[d]) {
                                int di,dj,dk;
                                Math::dirOffset(d,di,dj,dk);
                                for (int node:{field.getIdx(i,j,k),field.getIdx(i+di,j+dj,k+dk)}) {
                                    auto& count=(*selection)[node];
                                    ++count.physical;
                                    if (useCentral) ++count.central;
                                }
                            }
                        }
                        if (useCentral) {
                            ::SF::TENO6::centralFlux(s,normal,gamma,out);
                            if (positivity) positivity->limitCandidate(
                                i,j,k,d,s[2],s[3],normal,area,out,1.);
                            return;
                        }
                    }
                    if (!positivity) return compute(qLeft,qRight,normal,out);
                    constexpr int c=NStencil/2-1;
                    positivity->face(i,j,k,d,s[c],s[c+1],qLeft,qRight,normal,area,out,compute);
                },gamma,positivity!=nullptr);
        },
        plan, gamma, thermodynamics,&residual);
    Math::assembleFaceFluxResidual(field, fluxField, residual);
}

} // namespace DivDetail

// ─────────────────────────────────────────────
//  WENO3 — 三阶 WENO 对流
// ─────────────────────────────────────────────
namespace WENO3 {

/// WENO3 对流项 (需要 ghost ≥ 2)
/// @param[in,out] fluxField 由调用者提供的有向面数组，选定方向的面通量写回这里。
/// @param[in] gamma 理想气体比热比。
/// @param[in,out] residual 本次装配写入的方程残差工作区。
/// @param[in] thermodynamics 供需要状态闭合的数值通量读取的流体状态模型。
/// @param field 物理场。
/// @param fluxMethod 已绑定的双状态通量，包括 HLLC。
/// @param dt 传给含时间步的面通量核。
/// @param[in] positivity 若显式启用，限制本阶段左右态和共用通量，并记录系数。
/// @param plan 绑定的面操作和近壁通量。
inline void div(Field& field, FluxField& fluxField, Residual& residual,
                FDM::FluxSplitter fluxMethod,
                double dt,
                const Flux::FacePlan& plan,
                double gamma,
                const Physics::FluidStateModel::Model& thermodynamics,
                const Flux::ConvexEulerStage* positivity=nullptr) {
    DivDetail::wenoDiv<FDM::ConvectionScheme::WENO3>(field,fluxField,residual,fluxMethod,
        dt,plan,gamma,thermodynamics,::SF::WENO3::weno3_core,positivity);
}

} // namespace WENO3

// ─────────────────────────────────────────────
//  WENO5 — 五阶 WENO 对流
// ─────────────────────────────────────────────
namespace WENO5 {

/// WENO5 对流项 (需要 ghost ≥ 3)
/// @param[in,out] fluxField 由调用者提供的有向面数组，选定方向的面通量写回这里。
/// @param[in] gamma 理想气体比热比。
/// @param[in,out] residual 本次装配写入的方程残差工作区。
/// @param[in] thermodynamics 供需要状态闭合的数值通量读取的流体状态模型。
/// @param field 物理场。
/// @param fluxMethod 已绑定的双状态通量，包括 HLLC。
/// @param dt 传给含时间步的面通量核。
/// @param[in] positivity 若显式启用，限制本阶段左右态和共用通量，并记录系数。
/// @param plan 绑定的面操作和近壁通量。
inline void div(Field& field, FluxField& fluxField, Residual& residual,
                FDM::FluxSplitter fluxMethod,
                double dt,
                const Flux::FacePlan& plan,
                double gamma,
                const Physics::FluidStateModel::Model& thermodynamics,
                const Flux::ConvexEulerStage* positivity=nullptr) {
    DivDetail::wenoDiv<FDM::ConvectionScheme::WENO5>(field,fluxField,residual,fluxMethod,
        dt,plan,gamma,thermodynamics,::SF::WENO5::weno5_core,positivity);
}

} // namespace WENO5

// ─────────────────────────────────────────────
//  TENO5 — 五阶 TENO 对流
// ─────────────────────────────────────────────
namespace TENO5 {

/// TENO5 对流项 (需要 ghost ≥ 3)
/// @param[in,out] fluxField 由调用者提供的有向面数组，选定方向的面通量写回这里。
/// @param[in] gamma 理想气体比热比。
/// @param[in,out] residual 本次装配写入的方程残差工作区。
/// @param[in] thermodynamics 供需要状态闭合的数值通量读取的流体状态模型。
/// @param field 物理场。
/// @param fluxMethod 已绑定的双状态通量，包括 HLLC。
/// @param dt 传给含时间步的面通量核。
/// @param[in] positivity 若显式启用，限制本阶段左右态和共用通量，并记录系数。
/// @param plan 绑定的面操作和近壁通量。
inline void div(Field& field, FluxField& fluxField, Residual& residual,
                FDM::FluxSplitter fluxMethod,
                double dt,
                const Flux::FacePlan& plan,
                double gamma,
                const Physics::FluidStateModel::Model& thermodynamics,
                const Flux::ConvexEulerStage* positivity=nullptr) {
    DivDetail::wenoDiv<FDM::ConvectionScheme::TENO5>(field,fluxField,residual,fluxMethod,
        dt,plan,gamma,thermodynamics,::SF::TENO5::teno5_core,positivity);
}

} // namespace TENO5

namespace TENO6 {

/// @brief 在同一个六节点面上分别按正、反顺序取满六点，要求三个已准备的邻区层。
/// @param[in] field 当前阶段的守恒量。plan 给出本侧支撑与近壁操作。
/// @param[in,out] fluxField,residual 调用者的有向面通量与方向残差工作区。
/// @param[in] positivity 若显式启用，在本阶段限制重构态与共用通量。
/// @param[in] smoothFlux 若为 central6，只有六点均属物理节点且全部特征模板保留时，才用节点物理通量的中心组合。
/// @param[out] selection 可选的中心候选与物理邻面计数，本次求值覆盖。
inline void div(Field& field, FluxField& fluxField, Residual& residual,
                FDM::FluxSplitter fluxMethod, double dt, const Flux::FacePlan& plan,
                double gamma, const Physics::FluidStateModel::Model& thermodynamics,
                const Flux::ConvexEulerStage* positivity=nullptr,
                FDM::SmoothFlux smoothFlux=FDM::SmoothFlux::ReconstructedStates,
                std::vector<FDM::FaceSelectionCount>* selection=nullptr) {
    DivDetail::wenoDiv<FDM::ConvectionScheme::TENO6>(field,fluxField,residual,fluxMethod,
        dt,plan,gamma,thermodynamics,::SF::TENO6::select,positivity,smoothFlux,selection);
}

} // namespace TENO6

// ─────────────────────────────────────────────
//  WENO7 — 七阶 WENO 对流
// ─────────────────────────────────────────────
namespace WENO7 {

/// WENO7 对流项 (需要 ghost ≥ 4)
/// @param[in,out] fluxField 由调用者提供的有向面数组，选定方向的面通量写回这里。
/// @param[in] gamma 理想气体比热比。
/// @param[in,out] residual 本次装配写入的方程残差工作区。
/// @param[in] thermodynamics 供需要状态闭合的数值通量读取的流体状态模型。
/// @param field 物理场。
/// @param fluxMethod 已绑定的双状态通量，包括 HLLC。
/// @param dt 传给含时间步的面通量核。
/// @param[in] positivity 若显式启用，限制本阶段左右态和共用通量，并记录系数。
/// @param plan 绑定的面操作和近壁通量。
inline void div(Field& field, FluxField& fluxField, Residual& residual,
                FDM::FluxSplitter fluxMethod,
                double dt,
                const Flux::FacePlan& plan,
                double gamma,
                const Physics::FluidStateModel::Model& thermodynamics,
                const Flux::ConvexEulerStage* positivity=nullptr) {
    DivDetail::wenoDiv<FDM::ConvectionScheme::WENO7>(field,fluxField,residual,fluxMethod,
        dt,plan,gamma,thermodynamics,::SF::WENO7::weno7_core,positivity);
}

} // namespace WENO7

/// @brief 按配置把抽象 `div(flux)` 绑定到具体对流格式。
inline void divDispatch(
        Field& field, FluxField& fluxField, Residual& residual,
        const FDM::TermRecipe& recipe,
        double timeStep,
        const Flux::FacePlan& plan,
        double idealGasGamma,
        const Physics::FluidStateModel::Model& thermodynamics,
        const Flux::ConvexEulerStage* positivity=nullptr,
        FDM::SmoothFlux smoothFlux=FDM::SmoothFlux::ReconstructedStates,
        std::vector<FDM::FaceSelectionCount>* selection=nullptr) {
    if (selection && smoothFlux!=FDM::SmoothFlux::Central6)
        throw std::invalid_argument("Face selection counts require smoothFlux central6.");
    if (smoothFlux==FDM::SmoothFlux::Central6 && recipe.convection()!=FDM::ConvectionScheme::TENO6)
        throw std::invalid_argument("smoothFlux central6 requires TENO6 stencil selections.");
    if (recipe.fdWeno()) {
        if (positivity) throw std::invalid_argument("convexFlux requires reconstructed states, not split nodal fluxes.");
        if (plan.nearWallFlux || (plan.strategy!=FDM::IBMNearWallFlux::None
            && !(plan.strategy==FDM::IBMNearWallFlux::ClosedStencil && plan.boundary)))
            throw std::runtime_error("FDWENO5 requires an uncut or side-specific stencil.");
        if (!Math::checkGhostDepth(field,recipe.haloWidth(),"FDWENO5")) std::exit(1);
        Flux::computeAllFluxes<6>(field,fluxField,
            [&](const auto& stencil,const auto& metrics,double* result,int,int,int,Math::Dir) {
                Flux::FDWeno::face(stencil,metrics,result,recipe,idealGasGamma,thermodynamics);
            },plan,idealGasGamma,thermodynamics,&residual);
        Math::assembleFaceFluxResidual(field,fluxField,residual);
        return;
    }
    const auto flux=recipe.flux();
    switch (recipe.convection()) {
        case FDM::ConvectionScheme::WENO3:
            WENO3::div(field, fluxField, residual, flux, timeStep, plan,
                       idealGasGamma, thermodynamics,positivity);
            return;
        case FDM::ConvectionScheme::WENO5:
            WENO5::div(field, fluxField, residual, flux, timeStep, plan,
                       idealGasGamma, thermodynamics,positivity);
            return;
        case FDM::ConvectionScheme::TENO5:
            TENO5::div(field, fluxField, residual, flux, timeStep, plan,
                       idealGasGamma, thermodynamics,positivity);
            return;
        case FDM::ConvectionScheme::TENO6:
            TENO6::div(field, fluxField, residual, flux, timeStep, plan,
                       idealGasGamma, thermodynamics,positivity,smoothFlux,selection);
            return;
        case FDM::ConvectionScheme::WENO7:
            WENO7::div(field, fluxField, residual, flux, timeStep, plan,
                       idealGasGamma, thermodynamics,positivity);
            return;
        case FDM::ConvectionScheme::Upwind1:
            throw std::runtime_error(
                "Primitive upwind convection requires the pressure-momentum provider.");
    }
    throw std::runtime_error("Unknown convection discretization.");
}

} // namespace SF
