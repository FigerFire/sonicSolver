/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_WENO.h
/// @brief WENO界面重构和Flux模块通量方法的统一装配入口。
///
/// 本文件属于对流离散层: WENO负责把单元中心状态重构到界面左右状态。
/// 真正的面通量算法(Roe/Lax-Wendroff/Lax-Friedrichs/Steger-Warming/ILW)
/// 全部通过数值通量核调用。
///
/// @par 接口约定
/// 模板宽度及固定面的处理方式由所选方法和几何决定。状态重构与分裂通量重构的输入不同；近壁面按绑定的计划取支撑。

#include "solver/discretization/convection/SF_facePlan.h"
#include "core/field/SF_field.h"
#include "core/residual/SF_residual.h"
#include "methods/numerics/Flux/SF_face.h"
#include "methods/numerics/Flux/SF_lowOrder.h"
#include "methods/numerics/structured/SF_structured.h"
#include "methods/numerics/convection/SF_riemann.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

namespace SF {
namespace Flux {

template <int NStencil>
inline constexpr int scalarWENOStencilWidth() {
    if constexpr (NStencil == 4) {
        return 4;
    } else if constexpr (NStencil == 6) {
        return 5;
    } else if constexpr (NStencil == 8) {
        return 7;
    } else {
        static_assert(NStencil == 4 || NStencil == 6 || NStencil == 8,
                      "Unsupported WENO stencil size");
        return 0;
    }
}

template <int NStencil>
inline void fillScalarWENOStencils(const double characteristicStencil[NStencil][5],
                                   int component,
                                   double left[8],
                                   double right[8]) {
    constexpr int width = scalarWENOStencilWidth<NStencil>();
    for (int s = 0; s < width; ++s) {
        left[s] = characteristicStencil[s][component];
        right[s] = characteristicStencil[NStencil - 1 - s][component];
        if (!std::isfinite(left[s]) || !std::isfinite(right[s])) {
            std::cerr << "[SF FATAL] non-finite characteristic WENO stencil "
                      << "value, NStencil=" << NStencil
                      << ", component=" << component
                      << ", scalarIndex=" << s
                      << ", left=" << left[s]
                      << ", right=" << right[s] << std::endl;
            std::exit(1);
        }
    }
}

/// @brief 特征空间WENO重构左右界面状态，再交给直接面通量函数。
/// @tparam NStencil 模板点数，WENO3=4、WENO5=6、WENO7=8。
/// @tparam WenoKernel 标量WENO核函数类型。
/// @tparam FaceFlux 直接面通量函数类型。
/// @param[in] gamma 理想气体比热比。
/// @param qStencil 守恒变量模板数组。
/// @param metrics 半网格面度规。
/// @param flux 输出已乘面积的离散面通量。
/// @param wenoCore 标量WENO核函数。
/// @param faceFlux 直接面通量函数: `(qL, qR, normal, fluxNoArea)`。
template <int NStencil, typename WenoKernel, typename FaceFlux>
inline void characteristicWENOFaceFlux(const double qStencil[NStencil][5],
                                       const double metrics[4],
                                       double* flux,
                                       WenoKernel&& wenoCore,
                                       FaceFlux&& faceFlux,
                                       double gamma = 1.4) {
    const double sx = metrics[0];
    const double sy = metrics[1];
    const double sz = metrics[2];
    const double smag = std::sqrt(sx * sx + sy * sy + sz * sz);
    if (!std::isfinite(smag) || smag <= 1.0e-300) {
        std::cerr << "[SF FATAL] characteristic WENO face flux received a "
                  << "degenerate face cofactor, area=" << smag << std::endl;
        std::exit(1);
    }
    const double normal[3] = {
        sx / smag,
        sy / smag,
        sz / smag
    };
    const double area = smag;

    constexpr int centerLeft = NStencil / 2 - 1;
    double qAverage[5];
    for (int v = 0; v < 5; ++v) {
        qAverage[v] = 0.5 * (qStencil[centerLeft][v] + qStencil[centerLeft + 1][v]);
    }

    double leftEigen[25], rightEigen[25];
    Riemann::buildCharacteristicMatrix(
        qAverage, normal, gamma, leftEigen, rightEigen);

    double characteristicStencil[NStencil][5];
    for (int s = 0; s < NStencil; ++s) {
        Riemann::gemv5(leftEigen, qStencil[s], characteristicStencil[s]);
    }

    double wLeft[5], wRight[5];
    for (int v = 0; v < 5; ++v) {
        double stencilLeft[8] = {};
        double stencilRight[8] = {};
        fillScalarWENOStencils<NStencil>(characteristicStencil, v,
                                         stencilLeft, stencilRight);
        wLeft[v] = wenoCore(stencilLeft);
        wRight[v] = wenoCore(stencilRight);
        if (!std::isfinite(wLeft[v]) || !std::isfinite(wRight[v])) {
            std::cerr << "[SF FATAL] scalar WENO reconstruction produced "
                      << "non-finite characteristic value, NStencil="
                      << NStencil << ", component=" << v
                      << ", left=" << wLeft[v]
                      << ", right=" << wRight[v] << std::endl;
            std::exit(1);
        }
    }

    double qLeft[5], qRight[5], faceFluxNoArea[5];
    Riemann::gemv5(rightEigen, wLeft, qLeft);
    Riemann::gemv5(rightEigen, wRight, qRight);
    faceFlux(qLeft, qRight, normal, faceFluxNoArea);
    for (int v = 0; v < 5; ++v) flux[v] = faceFluxNoArea[v] * area;
}

/// @brief 计算一个方向的WENO面通量。
/// @tparam NStencil 模板点数，WENO3=4、WENO5=6、WENO7=8。
/// @tparam Kernel 面通量装配核函数类型。
/// @param[in,out] fluxField 由调用者提供的有向面数组，选定方向的面通量写回这里。
/// @param[in] gamma 理想气体比热比。
/// @param[in] thermodynamics 供需要状态闭合的数值通量读取的流体状态模型。
/// @param field 结构网格场，ConvectiveFlux会被写入。
/// @param d 计算坐标方向。
/// @param kernel 负责从模板计算面通量的函数。
/// @param[in] plan 绑定的面操作和近壁通量。
/// @param[in,out] residual 隔断面的两侧写入各自节点的有向通量，普通连通面只写 fluxField。
template <int NStencil, typename Kernel>
inline void computeDirectionalFlux(Field& field, FluxField& fluxField,
                                   Math::Dir d, Kernel&& kernel,
                                   const FacePlan& plan, double gamma,
                                   const Physics::FluidStateModel::Model& thermodynamics,
                                   Residual* residual=nullptr) {
    constexpr auto& offsets = wenoOffsets<NStencil>();
    if (plan.boundary && NStencil!=plan.support.convectionWidth)
        throw std::runtime_error("Convection stencil width differs from compiled support.");
    const auto compute = [&](FaceOperation operation, int i, int j, int k, const StencilSide* side=nullptr) {
        int wi,wj,wk;
        if (operation!=FaceOperation::Skip && Math::slipWallFaceNode(field,i,j,k,d,wi,wj,wk)) {
            double q[5], metrics[4], flux[5]{};
            for (int v=0;v<5;++v) q[v]=field(wi,wj,wk,v);
            Math::faceMetrics(field,i,j,k,d,metrics);
            const double p=thermodynamics.closeEuler(q,5).pressure;
            flux[RU+static_cast<int>(d)]=p*metrics[static_cast<int>(d)];
            Math::storeFlux(fluxField,field,i,j,k,d,flux);
            return;
        }
        switch (operation) {
        case FaceOperation::Skip:
            return;
        case FaceOperation::Zero: {
            double zero[5] = {};
            Math::storeFlux(fluxField, field, i, j, k, d, zero);
            return;
        }
        case FaceOperation::Adjacent:
        case FaceOperation::FluidLinearUpstream:
        case FaceOperation::FluidLinearDownstream:
        case FaceOperation::FluidLinearBoth:
            LowOrderFlux::storeFaceFlux(
                fluxField, field, i, j, k, d, *plan.nearWallFlux, gamma, thermodynamics,
                operation == FaceOperation::FluidLinearUpstream
                    || operation == FaceOperation::FluidLinearBoth,
                operation == FaceOperation::FluidLinearDownstream
                    || operation == FaceOperation::FluidLinearBoth);
            return;
        case FaceOperation::HighOrder:
        case FaceOperation::ClosedStencil:
            break;
        }

        double stencil[NStencil][5];
        double metrics[4];
        double flux[5];
        Math::faceMetrics(field, i, j, k, d, metrics);
        const bool split=side && side->split;
        if (split && !residual) throw std::runtime_error("Disconnected wall flux needs a residual workspace");
        for (int s=0;s<(split?2:1);++s) {
            if (!side) Math::extractStencil(field,i,j,k,d,offsets,NStencil,&stencil[0][0]);
            else {
                for (int a=0;a<NStencil;++a) {
                    const auto* q=side[s].read(*plan.boundary,plan.support,offsets[a]);
                    int p[]={i,j,k};
                    p[d]+=offsets[a];
                    for (int v=0;v<5;++v) stencil[a][v]=q ? q[v] : field(p[0],p[1],p[2],v);
                }
            }
            kernel(stencil, metrics, flux, i, j, k, d);
            if (operation == FaceOperation::ClosedStencil) for (double component : flux)
                if (!std::isfinite(component))
                    throw std::runtime_error("Non-finite closed-stencil flux at face ("
                        + std::to_string(i) + "," + std::to_string(j) + "," + std::to_string(k) + ")");
            if (split) {
                int p[]={i,j,k};
                p[d]+=s;
                for (int v=0;v<5;++v) residual->addBoundaryFlux(p[0],p[1],p[2],v,s==0 ? flux[v] : -flux[v]);
            }
        }
        // There is no common transport face through a solid sheet.
        if (split) std::fill_n(flux,5,0.);
        Math::storeFlux(fluxField, field, i, j, k, d, flux);
    };

    const auto& operations = plan.directions[d];
    if (plan.classification == FaceClassification::Fixed) {
        if (operations.size() != directionalFaceCount(field, d))
            throw std::runtime_error("Fixed Ghost face plan needs rebinding after a layout change.");
        std::size_t face = 0;
        Math::forFaces(field, d, [&](int i, int j, int k) {
            compute(operations[face],i,j,k,plan.side(d,face));
            ++face;
        });
    } else if (plan.classification == FaceClassification::Inspect) {
        Math::forFaces(field, d, [&](int i, int j, int k) {
            compute(classifyFace(field, d, i, j, k, offsets, NStencil, plan), i, j, k);
        });
    } else {
        Math::forFaces(field, d, [&](int i, int j, int k) {
            if (Math::shouldCalculateFaceFlux(field, d, i, j, k))
                compute(FaceOperation::HighOrder, i, j, k);
        });
    }
}

/// @brief 计算三个方向的WENO面通量。
/// @tparam NStencil 模板点数，WENO3=4、WENO5=6、WENO7=8。
/// @tparam Kernel 面通量装配核函数类型。
/// @param[in,out] fluxField 由调用者提供的有向面数组，选定方向的面通量写回这里。
/// @param[in] gamma 理想气体比热比。
/// @param[in] plan 已绑定的面分类、模板选择与近壁通量。
/// @param[in,out] residual 由调用者拥有的隔断面通量工作区，分侧模板必需。
/// @param[in] thermodynamics 供需要状态闭合的数值通量读取的流体状态模型。
/// @param field 结构网格场，ConvectiveFlux会被写入。
/// @param kernel 负责从模板计算面通量的函数。
template <int NStencil, typename Kernel>
inline void computeAllFluxes(Field& field, FluxField& fluxField,
                             Kernel&& kernel,
                             const FacePlan& plan, double gamma,
                             const Physics::FluidStateModel::Model& thermodynamics,
                                   Residual* residual=nullptr) {
    for (const auto direction : {Math::XI, Math::ETA, Math::ZETA})
        computeDirectionalFlux<NStencil>(
            field, fluxField, direction, kernel, plan, gamma, thermodynamics,residual);
}

} // namespace Flux
} // namespace SF
