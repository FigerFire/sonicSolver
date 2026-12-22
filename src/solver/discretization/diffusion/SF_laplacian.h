/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_laplacian.h
/// @brief 粘性扩散项离散算子 (viscous flux divergence).
///
/// 每个中心差分阶数是一个独立的命名空间，内部提供统一的 laplacian() 接口。
/// 调用方式:
/// @code
///   CENTRAL2::laplacian(field, mu, Pr);
///   CENTRAL4::laplacian(field, mu, Pr);
/// @endcode
///
/// laplacian 计算 ∇·F_v(Q, ∇Q) 并将粘性通量减入 ResX/ResY/ResZ，
/// 后续由 Math::spatialResidual 取散度，符号为 −∇·F_v。

#include "SF_field.h"
#include "core/residual/SF_residual.h"
#include "SF_transportModel.h"
#include "methods/numerics/structured/SF_structured.h"
#include "SF_viscous.h"
#include "SF_viscousCentral6.h"
#include "solver/discretization/convection/SF_facePlan.h"

#include <cstdlib>
#include <string>

namespace SF {

// ─────────────────────────────────────────────
//  CENTRAL2 — 二阶中心差分粘性项
// ─────────────────────────────────────────────
namespace CENTRAL2 {

/// @brief Assemble second-order central viscous flux divergence.
/// @param[in] idealGasConstant 比气体常数，单位 J/(kg·K)。
/// @param[in] idealGasGamma 理想气体比热比。
/// @param[in,out] residual 本次装配写入的方程残差工作区。
/// @param field Grid geometry and the state used to evaluate viscous fluxes.
/// @param mu Dynamic viscosity.
/// @param Pr Prandtl number.
/// @param transportModel 可选的有效粘度/湍流闭合接口。
inline void laplacian(Field& field, Residual& residual, double mu, double Pr,
                      double idealGasGamma,
                      double idealGasConstant,
                      const FDM::ITransportModel* transportModel = nullptr);

/// 二阶中心差分粘性项 (需要 ghost ≥ 1)
/// @param[in,out] residual 本次装配写入的方程残差工作区。
/// @param field  物理场
/// @param mu     动力粘度
/// @param Pr     普朗特数 (默认 0.72)
// Compatibility-only short form: native production passes gamma/R explicitly.
inline void laplacian(Field& field, Residual& residual, double mu, double Pr = 0.72) {
    laplacian(field, residual, mu, Pr, 1.4, 287.05);
}

inline void laplacian(Field& field, Residual& residual, double mu, double Pr,
                      double idealGasGamma,
                      double idealGasConstant,
                      const FDM::ITransportModel* transportModel) {
    if (!Math::checkGhostDepth(field, 1, "CENTRAL2 viscous")) {
        std::exit(1);
    }

    Viscous::TransportProperties transport;
    transport.mu = mu;
    transport.pr = Pr;
    transport.idealGasGamma = idealGasGamma;
    transport.idealGasConstant = idealGasConstant;
    transport.transportModel = transportModel;

    Viscous::computeCentralViscousRHS(field, residual, Viscous::CentralOrder::SECOND, transport);
}

} // namespace CENTRAL2

// ─────────────────────────────────────────────
//  CENTRAL4 — 四阶中心差分粘性项
// ─────────────────────────────────────────────
namespace CENTRAL4 {

/// @brief Assemble fourth-order central viscous flux divergence.
/// @param[in] idealGasConstant 比气体常数，单位 J/(kg·K)。
/// @param[in] idealGasGamma 理想气体比热比。
/// @param[in,out] residual 本次装配写入的方程残差工作区。
/// @param field Grid geometry and the state used to evaluate viscous fluxes.
/// @param mu Dynamic viscosity.
/// @param Pr Prandtl number.
/// @param transportModel 可选的有效粘度/湍流闭合接口。
inline void laplacian(Field& field, Residual& residual, double mu, double Pr,
                      double idealGasGamma,
                      double idealGasConstant,
                      const FDM::ITransportModel* transportModel = nullptr);

/// 四阶中心差分粘性项 (需要 ghost ≥ 2)
/// @param[in,out] residual 本次装配写入的方程残差工作区。
/// @param field  物理场
/// @param mu     动力粘度
/// @param Pr     普朗特数 (默认 0.72)
// Compatibility-only short form: native production passes gamma/R explicitly.
inline void laplacian(Field& field, Residual& residual, double mu, double Pr = 0.72) {
    laplacian(field, residual, mu, Pr, 1.4, 287.05);
}

inline void laplacian(Field& field, Residual& residual, double mu, double Pr,
                      double idealGasGamma,
                      double idealGasConstant,
                      const FDM::ITransportModel* transportModel) {
    if (!Math::checkGhostDepth(field, 2, "CENTRAL4 viscous")) {
        std::exit(1);
    }

    Viscous::TransportProperties transport;
    transport.mu = mu;
    transport.pr = Pr;
    transport.idealGasGamma = idealGasGamma;
    transport.idealGasConstant = idealGasConstant;
    transport.transportModel = transportModel;

    Viscous::computeCentralViscousRHS(field, residual, Viscous::CentralOrder::FOURTH, transport);
}

} // namespace CENTRAL4

/// @brief Subtract sixth-order Cartesian fluxes from the existing directional slots.
/// The caller publishes all three halo layers and edges before this operation.
/// @param[in] plan 可选共享面支撑，虚拟样本须已从本阶段 Q 发布。
inline void subtractCentral6(Field& field,Residual& residual,const Viscous::TransportProperties& tr,
                             const Flux::FacePlan* plan=nullptr) {
    const bool sided=plan && plan->boundary;
    if (sided && (!field.hasStateModel() || tr.transportModel))
        throw std::runtime_error("Side-specific CENTRAL6 requires molecular transport from a bound state model");
    const int g=field.NG();
    if(g<3)throw std::runtime_error("CENTRAL6 needs three viscous ghost layers");
    std::array<double,3> h{};
    const auto xyz=[&](int i,int j,int k){return Vector3(field.X(i,j,k),field.Y(i,j,k),field.Z(i,j,k));};
    const auto origin=xyz(g,g,g);
    for(int n=0;n<3;++n)if(Math::isDirectionActiveIndex(n)) {
        h[n]=xyz(g+(n==0),g+(n==1),g+(n==2))[n]-origin[n];
        if(!(h[n]>0.) || !std::isfinite(h[n]))throw std::runtime_error("CENTRAL6 requires positive Cartesian spacing");
    }
    std::array<int,3> m{RU,RV,RW};
    if (field.hasStateModel()) for (int c=0;c<3;++c) m[c]=field.stateModel()->momentumIndex(c);
    const int e=field.hasStateModel()?field.stateModel()->energyIndex():E;
    std::vector<double> flux(field.NVar(),0.);
    for(int n=0;n<3;++n)if(h[n]>0.) {
        const auto dir=static_cast<Math::Dir>(n);
        std::size_t face=0;
        Math::forFaces(field,dir,[&](int i,int j,int k) {
            const auto idx=face++;
            if(field.periodic.replicaFace(n,i,j,k)) return;
            if (sided && plan->directions[n].at(idx)==Flux::FaceOperation::Zero) return;
            const auto* side=sided ? plan->side(n,idx) : nullptr;
            int at[]={i,j,k};
            if(at[n]>=g) {
                const auto x=xyz(i,j,k);
                const double expected=origin[n]+(at[n]-g)*h[n];
                if(!std::isfinite(x[n]) || std::abs(x[n]-expected)>1.e-10*h[n])
                    throw std::runtime_error("CENTRAL6 requires uniform Cartesian axes");
            }
            double area[4];
            Math::faceMetrics(field,i,j,k,dir,area);
            const auto evaluate=[&](const Flux::StencilSide* support) {
                return Viscous::central6Face(n,h,[&](int offset,int tangent,int shift){
                    if (support) if (const auto* virtualQ=support->read(*plan->boundary,plan->support,offset,shift,
                            shift && plan->support.tangentCount==2 && tangent==(n+2)%3 ? 1 : 0)) {
                        const auto q=field.stateModel()->close(virtualQ,field.NVar());
                        if (q.dynamicViscosity!=tr.mu || !(q.thermalConductivity>0.) || !std::isfinite(q.thermalConductivity))
                            throw std::runtime_error("Invalid molecular transport at virtual CENTRAL6 sample");
                        return Viscous::ViscousSample{{q.velocity[0],q.velocity[1],q.velocity[2]},
                                                      q.temperature,q.dynamicViscosity,q.thermalConductivity};
                    }
                    int a[]={i,j,k};
                    a[n]+=offset;
                    a[tangent]+=shift;
                    const auto q=Viscous::primitiveAt(field,a[0],a[1],a[2],tr);
                    const double mu=Viscous::dynamicViscosityAt(field,a[0],a[1],a[2],tr);
                    const double conductivity=field.hasStateModel()?q.thermalConductivity:
                        mu*tr.idealGasGamma*tr.idealGasConstant/((tr.idealGasGamma-1.)*tr.pr);
                    if(!std::isfinite(conductivity) || conductivity<=0.)
                        throw std::runtime_error("CENTRAL6 requires positive finite conductivity");
                    return Viscous::ViscousSample{{q.u,q.v,q.w},q.T,mu,conductivity};
                });
            };
            const bool split=side && side->split;
            for (int s=0;s<(split?2:1);++s) {
                const auto f=evaluate(side ? side+s : nullptr);
                int p[]={i,j,k};
                p[n]+=s;
                for (int c=0;c<4;++c) {
                    const double value=f[c]*area[n];
                    if (!std::isfinite(value)) throw std::runtime_error("Non-finite CENTRAL6 viscous flux");
                    const int variable=c==3?e:m[c];
                    if (split) residual.addBoundaryFlux(p[0],p[1],p[2],variable,s==0 ? -value : value);
                    else flux[variable]=value;
                }
            }
            if (!split) Viscous::subtractFlux(field,residual,i,j,k,dir,flux);
        });
    }
}

/// @brief 按配置把抽象 `diffusion(coefficient, unknown)` 绑定到中心格式。
inline void laplacianDispatch(
        Field& field, Residual& residual,
        FDM::ViscousScheme scheme,
        double dynamicViscosity,
        double prandtl = 0.72,
        double idealGasGamma = 1.4,
        double idealGasConstant = 287.05,
        const FDM::ITransportModel* transport = nullptr,
        const Flux::FacePlan* plan = nullptr) {
    if (scheme == FDM::ViscousScheme::Central6) {
        subtractCentral6(field,residual,{dynamicViscosity,prandtl,idealGasGamma,idealGasConstant,transport},plan);
        return;
    }
    if (scheme == FDM::ViscousScheme::Central4) {
        CENTRAL4::laplacian(
            field, residual, dynamicViscosity, prandtl,
            idealGasGamma, idealGasConstant, transport);
        return;
    }
    CENTRAL2::laplacian(
        field, residual, dynamicViscosity, prandtl,
        idealGasGamma, idealGasConstant, transport);
}

} // namespace SF
