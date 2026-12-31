/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_WENO.h
/// @brief WENO界面重构和Flux模块通量方法的统一装配入口。
///
/// 特征重构从已准备的节点模板得到左右面状态，回调按选定的 HLLC、Roe 等方法求通量。
/// 外边界和浸入面模板由上游闭合提供，此处不触发边界求解。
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
#include <type_traits>

namespace SF {
namespace Flux {

/// @brief 仅给直接按面宽调用原 WENO 核的代码提供既有单侧宽度。
/// 生产分派按重构名显式传入两种宽度，六节点面的 TENO6 不能由面宽推断。
template <int NStencil>
inline constexpr int scalarWENOStencilWidth() {
    static_assert(NStencil==4 || NStencil==6 || NStencil==8,
                  "Unsupported WENO stencil size");
    if constexpr (NStencil==4) return FDM::stateScalarWidth(FDM::ConvectionScheme::WENO3);
    if constexpr (NStencil==6) return FDM::stateScalarWidth(FDM::ConvectionScheme::WENO5);
    return FDM::stateScalarWidth(FDM::ConvectionScheme::WENO7);
}

/// @brief 从同一面特征基的投影中按正序和反序提取单侧样本。
/// @param[out] left,right 调用者的面局部数组，至少容纳 ScalarWidth 个元素。六点面可对应单侧五点或六点。
template <int NStencil, int ScalarWidth=scalarWENOStencilWidth<NStencil>()>
inline void fillScalarWENOStencils(const double characteristicStencil[NStencil][5],
                                   int component,
                                   double left[ScalarWidth],
                                   double right[ScalarWidth]) {
    static_assert(NStencil==2*((ScalarWidth+1)/2), "Invalid characteristic face support");
    for (int s = 0; s < ScalarWidth; ++s) {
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
/// @tparam NStencil 一个面的节点总数。
/// @tparam ScalarWidth 单侧标量取样数。WENO5 和 TENO5 为五，TENO6 为六。
/// @tparam WenoKernel 标量WENO核函数类型。
/// @tparam FaceFlux 直接面通量函数类型。
/// @param[in] gamma 理想气体比热比。
/// @param[in] projectDifferences 为真时投影相对于同一面平均态的增量，再将基态加回两侧。
/// @param qStencil 守恒变量模板数组。
/// @param metrics 半网格面度规。
/// @param flux 输出已乘面积的离散面通量。
/// @param wenoCore 标量WENO核函数。
/// @param faceFlux 在面局部左右态上求单位面积通量。带面积的回调可计算正性分裂；
/// 原四参回调只接收左右态、法向和输出。两者都由本函数统一乘面积。
template <int NStencil, int ScalarWidth=scalarWENOStencilWidth<NStencil>(),
          typename WenoKernel, typename FaceFlux>
inline void characteristicWENOFaceFlux(const double qStencil[NStencil][5],
                                       const double metrics[4],
                                       double* flux,
                                       WenoKernel&& wenoCore,
                                       FaceFlux&& faceFlux,
                                       double gamma = 1.4,
                                       bool projectDifferences = false) {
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
        const double left=qStencil[centerLeft][v],right=qStencil[centerLeft+1][v];
        qAverage[v]=projectDifferences ? .5*left+.5*right : .5*(left+right);
    }

    double leftEigen[25], rightEigen[25];
    Riemann::buildCharacteristicMatrix(
        qAverage, normal, gamma, leftEigen, rightEigen);

    double characteristicStencil[NStencil][5];
    for (int s = 0; s < NStencil; ++s) {
        // 对所有样本减去同一基态，精确算术下不改变平移不变的光滑度和重构。
        // 均匀射流的特征增量恰为零，避免把 L Q 中的动能消减误差带回静压。
        if (projectDifferences) {
            double delta[5];
            for (int v=0;v<5;++v) delta[v]=qStencil[s][v]-qAverage[v];
            Riemann::gemv5(leftEigen,delta,characteristicStencil[s]);
        } else {
            Riemann::gemv5(leftEigen,qStencil[s],characteristicStencil[s]);
        }
    }

    double wLeft[5], wRight[5];
    for (int v = 0; v < 5; ++v) {
        double stencilLeft[ScalarWidth], stencilRight[ScalarWidth];
        fillScalarWENOStencils<NStencil,ScalarWidth>(characteristicStencil,v,stencilLeft,stencilRight);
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
    if (projectDifferences) for (int v=0;v<5;++v) {
        qLeft[v]+=qAverage[v];
        qRight[v]+=qAverage[v];
    }
    if constexpr (std::is_invocable_v<FaceFlux&,double*,double*,const double*,double,double*>)
        faceFlux(qLeft, qRight, normal, area, faceFluxNoArea);
    else
        faceFlux(qLeft, qRight, normal, faceFluxNoArea);
    for (int v = 0; v < 5; ++v) flux[v] = faceFluxNoArea[v] * area;
}

/// @brief 计算一个方向的WENO面通量。
/// @tparam NStencil 两侧共用的节点总数，WENO3=4、WENO5/TENO5/TENO6=6、WENO7=8。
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
/// @tparam NStencil 两侧共用的节点总数，WENO3=4、WENO5/TENO5/TENO6=6、WENO7=8。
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
