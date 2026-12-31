/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_viscous.h
/// @brief 中心差分黏性通量离散核。
///
/// 本文件实现 CENTRAL2/CENTRAL4 共享的黏性通量组装工具，由
/// `discretization/diffusion/SF_laplacian.h` 调度调用。
///
/// @par 接口约定
/// 从当前阶段节点值形成面梯度及黏性牵引，再把面贡献装配到残差。曲壁拟合中的诊断导数不能直接替代此处的离散梯度。

#include "core/interfaces/SF_transportModel.h"
#include "SF_field.h"
#include "core/residual/SF_residual.h"
#include "methods/numerics/structured/SF_structured.h"
#include "SF_utility.h"
#include "methods/math/SF_newtonian.h"
#include "methods/numerics/structured/SF_vectorCalculus.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace SF {
namespace Viscous {

enum class CentralOrder { SECOND = 2, FOURTH = 4 };

struct TransportProperties {
    double mu = 0.0;
    double pr = 0.72;
    double idealGasGamma = 1.4;
    double idealGasConstant = 287.05;
    const FDM::ITransportModel* transportModel = nullptr;
};

struct Primitive {
    double rho = 1.0;
    double u = 0.0;
    double v = 0.0;
    double w = 0.0;
    double p = 0.0;
    double T = 0.0;
    double thermalConductivity = 0.0;
};

inline Primitive primitiveAt(const SF::Field& field, int i, int j, int k,
                             const TransportProperties& transport) {
    Primitive q;
    if (field.hasStateModel()) {
        const auto state = field.thermodynamicState(i,j,k);
        q.rho = state.density;
        q.p = state.pressure;
        q.u = state.velocity[0];
        q.v = state.velocity[1];
        q.w = state.velocity[2];
        q.T = state.temperature;
        q.thermalConductivity = state.thermalConductivity;
        return q;
    }
    q.rho = field(i, j, k, RHO);
    q.p = Numerics::requirePhysicalState(
        "viscous primitiveAt", q.rho,
        field(i, j, k, RU), field(i, j, k, RV), field(i, j, k, RW),
        field(i, j, k, E), transport.idealGasGamma);
    q.u   = field(i, j, k, RU) / q.rho;
    q.v   = field(i, j, k, RV) / q.rho;
    q.w   = field(i, j, k, RW) / q.rho;
    q.T = q.p / (q.rho * transport.idealGasConstant);
    return q;
}

inline double primitiveComponent(const SF::Field& field, int i, int j, int k,
                                 int c,
                                 const TransportProperties& transport) {
    Primitive q = primitiveAt(field, i, j, k, transport);
    if (c == 0) return q.u;
    if (c == 1) return q.v;
    if (c == 2) return q.w;
    return q.T;
}

inline double dynamicViscosityAt(const SF::Field& field,
                                 int i, int j, int k,
                                 const TransportProperties& transport) {
    double value = transport.mu;
    if (field.hasStateModel()) {
        value = field.thermodynamicState(i,j,k).dynamicViscosity;
    }
    if (transport.transportModel) {
        value = transport.transportModel->dynamicViscosity(field, i, j, k,
                                                           value);
    }
    if (!std::isfinite(value) || value < 0.0) {
        std::cerr << "[SF FATAL] invalid dynamic viscosity at ("
                  << i << "," << j << "," << k << "): mu=" << value
                  << std::endl;
        std::exit(1);
    }
    return value;
}

inline bool hasStencil(const SF::Field& field, int i, int j, int k,
                       Math::Dir d, int radius) {
    int di, dj, dk;
    Math::dirOffset(d, di, dj, dk);
    int im = i - radius * di, ip = i + radius * di;
    int jm = j - radius * dj, jp = j + radius * dj;
    int km = k - radius * dk, kp = k + radius * dk;
    return im >= 0 && ip < field.MX()
        && jm >= 0 && jp < field.MY()
        && km >= 0 && kp < field.MZ();
}

inline double centralDerivative2(const SF::Field& field, int i, int j, int k,
                                 Math::Dir d, int component,
                                 const TransportProperties& transport) {
    int di, dj, dk;
    Math::dirOffset(d, di, dj, dk);

    double fp = primitiveComponent(
        field, i + di, j + dj, k + dk, component, transport);
    double fm = primitiveComponent(
        field, i - di, j - dj, k - dk, component, transport);
    return 0.5 * (fp - fm);
}

inline double centralDerivative4(const SF::Field& field, int i, int j, int k,
                                 Math::Dir d, int component,
                                 const TransportProperties& transport) {
    int di, dj, dk;
    Math::dirOffset(d, di, dj, dk);

    double fpp = primitiveComponent(
        field, i + 2 * di, j + 2 * dj, k + 2 * dk, component, transport);
    double fp  = primitiveComponent(
        field, i + di, j + dj, k + dk, component, transport);
    double fm  = primitiveComponent(
        field, i - di, j - dj, k - dk, component, transport);
    double fmm = primitiveComponent(
        field, i - 2 * di, j - 2 * dj, k - 2 * dk, component, transport);
    return (-fpp + 8.0 * fp - 8.0 * fm + fmm) / 12.0;
}

inline double derivative(const SF::Field& field, int i, int j, int k,
                         Math::Dir d, int component, CentralOrder order,
                         const TransportProperties& transport) {
    if (!Math::isDirectionActive(d)) return 0.0;

    if (order == CentralOrder::FOURTH) {
        if (!hasStencil(field, i, j, k, d, 2)) {
            throw std::runtime_error(
                "CENTRAL4 stencil unavailable at ("
                + std::to_string(i) + "," + std::to_string(j) + ","
                + std::to_string(k) + "), direction="
                + std::to_string(static_cast<int>(d))
                + ". Select viscous type CENTRAL2 explicitly for a "
                  "second-order boundary closure.");
        }
        return centralDerivative4(
            field, i, j, k, d, component, transport);
    }
    return centralDerivative2(field, i, j, k, d, component, transport);
}

inline Vector3 physicalGradientAt(const SF::Field& field,
                                  int i, int j, int k,
                                  int component,
                                  CentralOrder order,
                                  const TransportProperties& transport) {
    const double dXi = derivative(
        field, i, j, k, Math::XI, component, order, transport);
    const double dEt = derivative(
        field, i, j, k, Math::ETA, component, order, transport);
    const double dZe = derivative(
        field, i, j, k, Math::ZETA, component, order, transport);

    return Numerics::VectorCalculus::physicalGradient(
        field, dXi, dEt, dZe, i, j, k);
}

/// @brief 仅速度梯度调用的无状态 ideal-gas 兼容入口。
inline Vector3 physicalGradientAt(const SF::Field& field,
                                  int i, int j, int k,
                                  int component,
                                  CentralOrder order) {
    return physicalGradientAt(
        field, i, j, k, component, order, TransportProperties{});
}

/// @brief 在面两端分别求物理梯度，返回二者的算术平均。读者须先准备所选阶数的邻域。
inline Vector3 faceGradient(const SF::Field& field,
                            int i, int j, int k,
                            Math::Dir faceDir,
                            int component,
                            CentralOrder order,
                            const TransportProperties& transport) {
    int di, dj, dk;
    Math::dirOffset(faceDir, di, dj, dk);
    const Vector3 left =
        physicalGradientAt(field, i, j, k, component, order, transport);
    const Vector3 right =
        physicalGradientAt(field, i + di, j + dj, k + dk,
                           component, order, transport);
    return {
        0.5 * (left.x + right.x),
        0.5 * (left.y + right.y),
        0.5 * (left.z + right.z)
    };
}

/// @brief 单元中心速度梯度，第一下标为速度分量。
inline Tensor3 velocityGradientAt(
        const SF::Field& field,
        int i, int j, int k,
        CentralOrder order,
        const TransportProperties& transport = TransportProperties{}) {
    Tensor3 result;
    for (int component = 0; component < 3; ++component) {
        result[(size_t)component] = physicalGradientAt(
            field, i, j, k, component, order, transport);
    }
    return result;
}

/// @brief 面中心速度梯度，由相邻单元中心梯度算术平均获得。
inline Tensor3 faceVelocityGradient(
        const SF::Field& field,
        int i, int j, int k,
        Math::Dir faceDir,
        CentralOrder order,
        const TransportProperties& transport) {
    Tensor3 result;
    for (int component = 0; component < 3; ++component) {
        result[(size_t)component] = faceGradient(
            field, i, j, k, faceDir, component, order, transport);
    }
    return result;
}

/// @brief 读取同一节点的分子热导率及 WHAT 选择的附加热流系数 [W/(m K)]，边界与邻区须已准备。
inline double thermalConductivityAt(const Field& field,int i,int j,int k,
                                   const TransportProperties& transport,const Primitive& q) {
    double value=q.thermalConductivity;
    if(!field.hasStateModel()) {
        const double cp=transport.idealGasGamma*transport.idealGasConstant/(transport.idealGasGamma-1.);
        value=transport.mu*cp/transport.pr;
    }
    if(transport.transportModel)
        value=transport.transportModel->thermalConductivity(field,i,j,k,value);
    if(!(value>0.) || !std::isfinite(value))
        throw std::runtime_error("Viscous heat flux requires finite positive effective thermal conductivity");
    return value;
}

inline Primitive facePrimitive(const SF::Field& field, int i, int j, int k,
                               Math::Dir faceDir,
                               const TransportProperties& transport) {
    int di, dj, dk;
    Math::dirOffset(faceDir, di, dj, dk);
    Primitive a = primitiveAt(field, i, j, k, transport);
    Primitive b = primitiveAt(
        field, i + di, j + dj, k + dk, transport);
    Primitive f;
    f.rho = 0.5 * (a.rho + b.rho);
    f.u   = 0.5 * (a.u + b.u);
    f.v   = 0.5 * (a.v + b.v);
    f.w   = 0.5 * (a.w + b.w);
    f.p   = 0.5 * (a.p + b.p);
    f.T   = 0.5 * (a.T + b.T);
    f.thermalConductivity=0.5*(thermalConductivityAt(field,i,j,k,transport,a)
        +thermalConductivityAt(field,i+di,j+dj,k+dk,transport,b));
    return f;
}

/// @brief 写入该面经几何投影的黏性守恒通量。积分静滑移壁只保留法向牵引，切向牵引、热通量和壁面机械功为零。
inline void viscousFluxAtFace(const SF::Field& field, int i, int j, int k,
                              Math::Dir faceDir, CentralOrder order,
                              const TransportProperties& transport,
                              std::vector<double>& flux) {
    flux.assign((size_t)field.NVar(), 0.0);
    int wi,wj,wk;
    if (Math::slipWallFaceNode(field,i,j,k,faceDir,wi,wj,wk)) {
        const auto gradient=velocityGradientAt(field,wi,wj,wk,order,transport);
        const auto stress=Constitutive::Newtonian::stress(
            dynamicViscosityAt(field,wi,wj,wk,transport),gradient);
        double cofactor[4];
        Math::faceMetrics(field,i,j,k,faceDir,cofactor);
        const int n=static_cast<int>(faceDir);
        // Stationary free slip: only normal viscous traction, zero wall
        // mechanical work, and zero normal heat flux.
        const Vector3 area(cofactor[0],cofactor[1],cofactor[2]);
        const auto traction=Constitutive::Newtonian::traction(stress,area);
        flux[RU+n]=n==0?traction.x:n==1?traction.y:traction.z;
        return;
    }
    Primitive q = facePrimitive(field, i, j, k, faceDir, transport);

    const Tensor3 gradU = faceVelocityGradient(
        field, i, j, k, faceDir, order, transport);
    const Vector3 gradT =
        faceGradient(field, i, j, k, faceDir, 3, order, transport);

    int di, dj, dk;
    Math::dirOffset(faceDir, di, dj, dk);
    double localMu = 0.5 * (dynamicViscosityAt(field, i, j, k, transport)
                          + dynamicViscosityAt(field, i + di, j + dj, k + dk, transport));
    if (!std::isfinite(transport.pr) || transport.pr <= 1.0e-12) {
        std::cerr << "[SF FATAL] invalid Prandtl number for heat conduction: Pr="
                  << transport.pr << std::endl;
        std::exit(1);
    }
    const double kappa=q.thermalConductivity;

    const SymmTensor3 stress =
        Constitutive::Newtonian::stress(localMu, gradU);

    double cofactor[4];
    Math::faceMetrics(field, i, j, k, faceDir, cofactor);
    const double cx = cofactor[0];
    const double cy = cofactor[1];
    const double cz = cofactor[2];
    const Vector3 area(cx, cy, cz);
    const Vector3 viscousTraction =
        Constitutive::Newtonian::traction(stress, area);
    const int momentum = field.hasStateModel()
        ? field.stateModel()->momentumIndex(0) : RU;
    const int energy = field.hasStateModel()
        ? field.stateModel()->energyIndex() : E;
    flux[(size_t)momentum] = viscousTraction.x;
    flux[(size_t)momentum+1] = viscousTraction.y;
    flux[(size_t)momentum+2] = viscousTraction.z;

    const Vector3 velocity(q.u, q.v, q.w);
    flux[(size_t)energy] = dot(velocity, viscousTraction)
                         + kappa * dot(area, gradT);
    for (int n = 0; n < field.NVar(); ++n) {
        if (!std::isfinite(flux[(size_t)n])) {
            std::cerr << "[SF FATAL] non-finite viscous conservative flux at face ("
                      << i << "," << j << "," << k << "), component="
                      << n << ", value=" << flux[(size_t)n] << std::endl;
            std::exit(1);
        }
    }
}

/// @brief 在规范持有者上形成有向总通量 F = F_c − F_v。密度分量的 F_v 恒为零。
/// @param[in,out] residual 半面方向槽持有对流候选，扣除黏性通量后供本地面差使用。
/// @param[out] faces 生产装配把同一结果写回面工作区，随后按规范方向 COPY。独立单块算子可只读残差。
inline void subtractFlux(SF::Field& field, SF::Residual& residual,
                         int i, int j, int k,
                         Math::Dir d, const std::vector<double>& flux, FluxField* faces) {
    if ((int)flux.size() != field.NVar()) {
        throw std::runtime_error("Viscous flux size differs from Field NVar.");
    }
    const auto face=static_cast<std::size_t>(d)*field.TotalSize()+field.getIdx(i,j,k);
    for (int v=0;v<field.NVar();++v) {
        auto& value=d==Math::XI?residual.x(i,j,k,v):d==Math::ETA?residual.y(i,j,k,v):residual.z(i,j,k,v);
        value-=flux[static_cast<std::size_t>(v)];
        if(!std::isfinite(value))throw std::runtime_error("Non-finite combined conservative face flux");
        if(faces)(*faces)(face,v)=value;
    }
}

/// @brief 在已准备的模板上求二、四阶黏性项，只更新本区持有的面和对应方向槽，不更新 Q。
/// @details 调用者负责准备物理边界及邻层。副本不求导，等完整有向通量 COPY 后才能作面差。
inline void computeCentralViscousRHS(SF::Field& field, FluxField& faces, SF::Residual& residual,
                                     CentralOrder order,
                                     const TransportProperties& transport) {
    auto computeDir = [&](Math::Dir d) {
        if (!Math::isDirectionActive(d)) return;
        std::vector<double> flux;
        Math::forFaces(field, d, [&](int i, int j, int k) {
            if(!Math::shouldCalculateFaceFlux(field,d,i,j,k))return;
            viscousFluxAtFace(field, i, j, k, d, order, transport, flux);
            subtractFlux(field, residual, i, j, k, d, flux,&faces);
        });
    };

    computeDir(Math::XI);
    computeDir(Math::ETA);
    computeDir(Math::ZETA);
}

} // namespace Viscous
} // namespace SF
