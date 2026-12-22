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
#include "methods/numerics/structured/SF_structured.h"
#include "solver/discretization/convection/SF_WENO.h"
#include "solver/discretization/convection/SF_fdWeno.h"

#include "methods/numerics/Flux/SF_lw.h"
#include "methods/numerics/Flux/SF_lxF.h"
#include "methods/numerics/Flux/SF_roe.h"
#include "methods/numerics/Flux/SF_rusanovEOS.h"
#include "methods/numerics/Flux/SF_sw.h"

// 对流底层模块
#include "methods/numerics/convection/SF_WENO3.h"
#include "methods/numerics/convection/SF_WENO5.h"
#include "methods/numerics/convection/SF_TENO5.h"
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
/// @param dt 当前时间步；仅Lax-Wendroff使用。
/// @param plan 绑定的面操作和近壁通量。
/// @param schemeName 日志/报错用格式名。
/// @param requiredGhost 当前WENO阶数需要的ghost层数。
/// @param wenoCore 标量WENO核函数。
template <int NStencil, typename WenoCore>
inline void wenoDiv(Field& field, FluxField& fluxField, Residual& residual,
                    FDM::FluxSplitter fluxMethod,
                    double dt,
                    const Flux::FacePlan& plan,
                    const char* schemeName,
                    int requiredGhost,
                    double gamma,
                    const Physics::FluidStateModel::Model& thermodynamics,
                    WenoCore&& wenoCore) {
    if (!Math::checkGhostDepth(field, requiredGhost, schemeName)) std::exit(1);

    Flux::computeAllFluxes<NStencil>(field, fluxField,
        [&](const auto& s, const auto& m, auto* f,
            int i, int j, int k, Math::Dir d) {
            Flux::characteristicWENOFaceFlux<NStencil>(
                s, m, f, wenoCore,
                [&](const double qLeft[5], const double qRight[5],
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
                }, gamma);
        },
        plan, gamma, thermodynamics,&residual);
    Math::assembleConvectiveFluxResidual(field, fluxField, residual);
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
/// @param fluxMethod 面通量方法：StegerWarming/LaxFriedrichs/Roe/LaxWendroff。
/// @param dt 当前时间步；仅LaxWendroff使用。
/// @param plan 绑定的面操作和近壁通量。
inline void div(Field& field, FluxField& fluxField, Residual& residual,
                FDM::FluxSplitter fluxMethod,
                double dt,
                const Flux::FacePlan& plan,
                double gamma,
                const Physics::FluidStateModel::Model& thermodynamics) {
    DivDetail::wenoDiv<4>(field, fluxField, residual, fluxMethod, dt, plan, "WENO3",
                          Math::minGhostWENO3, gamma, thermodynamics,
                          ::SF::WENO3::weno3_core);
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
/// @param fluxMethod 面通量方法：StegerWarming/LaxFriedrichs/Roe/LaxWendroff。
/// @param dt 当前时间步；仅LaxWendroff使用。
/// @param plan 绑定的面操作和近壁通量。
inline void div(Field& field, FluxField& fluxField, Residual& residual,
                FDM::FluxSplitter fluxMethod,
                double dt,
                const Flux::FacePlan& plan,
                double gamma,
                const Physics::FluidStateModel::Model& thermodynamics) {
    DivDetail::wenoDiv<6>(field, fluxField, residual, fluxMethod, dt, plan, "WENO5",
                          Math::minGhostWENO5, gamma, thermodynamics,
                          ::SF::WENO5::weno5_core);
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
/// @param fluxMethod 面通量方法：StegerWarming/LaxFriedrichs/Roe/LaxWendroff。
/// @param dt 当前时间步；仅LaxWendroff使用。
/// @param plan 绑定的面操作和近壁通量。
inline void div(Field& field, FluxField& fluxField, Residual& residual,
                FDM::FluxSplitter fluxMethod,
                double dt,
                const Flux::FacePlan& plan,
                double gamma,
                const Physics::FluidStateModel::Model& thermodynamics) {
    DivDetail::wenoDiv<6>(field, fluxField, residual, fluxMethod, dt, plan, "TENO5",
                          Math::minGhostWENO5, gamma, thermodynamics,
                          ::SF::TENO5::teno5_core);
}

} // namespace TENO5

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
/// @param fluxMethod 面通量方法：StegerWarming/LaxFriedrichs/Roe/LaxWendroff。
/// @param dt 当前时间步；仅LaxWendroff使用。
/// @param plan 绑定的面操作和近壁通量。
inline void div(Field& field, FluxField& fluxField, Residual& residual,
                FDM::FluxSplitter fluxMethod,
                double dt,
                const Flux::FacePlan& plan,
                double gamma,
                const Physics::FluidStateModel::Model& thermodynamics) {
    DivDetail::wenoDiv<8>(field, fluxField, residual, fluxMethod, dt, plan, "WENO7",
                          Math::minGhostWENO7, gamma, thermodynamics,
                          ::SF::WENO7::weno7_core);
}

} // namespace WENO7

/// @brief 按配置把抽象 `div(flux)` 绑定到具体对流格式。
inline void divDispatch(
        Field& field, FluxField& fluxField, Residual& residual,
        const FDM::TermRecipe& recipe,
        double timeStep,
        const Flux::FacePlan& plan,
        double idealGasGamma,
        const Physics::FluidStateModel::Model& thermodynamics) {
    if (recipe.fdWeno()) {
        if (plan.nearWallFlux || (plan.strategy!=FDM::IBMNearWallFlux::None
            && !(plan.strategy==FDM::IBMNearWallFlux::ClosedStencil && plan.boundary)))
            throw std::runtime_error("FDWENO5 requires an uncut or side-specific stencil.");
        if (!Math::checkGhostDepth(field,recipe.haloWidth(),"FDWENO5")) std::exit(1);
        Flux::computeAllFluxes<6>(field,fluxField,
            [&](const auto& stencil,const auto& metrics,double* result,int,int,int,Math::Dir) {
                Flux::FDWeno::face(stencil,metrics,result,recipe,idealGasGamma,thermodynamics);
            },plan,idealGasGamma,thermodynamics,&residual);
        Math::assembleConvectiveFluxResidual(field,fluxField,residual);
        return;
    }
    const auto flux=recipe.flux();
    switch (recipe.convection()) {
        case FDM::ConvectionScheme::WENO3:
            WENO3::div(field, fluxField, residual, flux, timeStep, plan,
                       idealGasGamma, thermodynamics);
            return;
        case FDM::ConvectionScheme::WENO5:
            WENO5::div(field, fluxField, residual, flux, timeStep, plan,
                       idealGasGamma, thermodynamics);
            return;
        case FDM::ConvectionScheme::TENO5:
            TENO5::div(field, fluxField, residual, flux, timeStep, plan,
                       idealGasGamma, thermodynamics);
            return;
        case FDM::ConvectionScheme::WENO7:
            WENO7::div(field, fluxField, residual, flux, timeStep, plan,
                       idealGasGamma, thermodynamics);
            return;
        case FDM::ConvectionScheme::Upwind1:
            throw std::runtime_error(
                "Primitive upwind convection requires the pressure-momentum provider.");
    }
    throw std::runtime_error("Unknown convection discretization.");
}

} // namespace SF
