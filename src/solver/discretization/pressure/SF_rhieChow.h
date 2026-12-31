#pragma once

/// @file SF_rhieChow.h
/// @brief Collocated pressure/velocity face coupling, independent of PISO.
///
/// @par 接口约定
/// 面面积向量决定通量方向。构造需要速度、压力及动量响应；校正使用压力修正差。普通消费者读取已发布结果，无需重算。

#include "core/state/SF_distributedField.h"
#include "methods/numerics/structured/SF_canonicalFace.h"
#include "solver/discretization/SF_cellFace.h"
#include <vector>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace SF::Pressure::RhieChow {

/// @brief 在 lower 到 upper 的有向面上，用单元平均速度及压力梯度差构造预测体积通量。
/// @return 有向通量 [m³/s]。间距与逆动量对角由固定度量和本阶段响应保证为正。
inline double predict(const std::array<double,3>& lowerVelocity,
                          const std::array<double,3>& upperVelocity,
                          const std::array<double,3>& lowerGradient,
                          const std::array<double,3>& upperGradient,
                          const Discretization::CellFaceGeometry& metric,
                          double lowerPressure, double upperPressure,
                          double inverseMomentumDiagonal) {
    const auto& area=metric.area;
    double velocityFlux=0.0, interpolatedGradient=0.0;
    for (int c=0;c<3;++c) {
        velocityFlux+=0.5*(lowerVelocity[(size_t)c]
            +upperVelocity[(size_t)c])*area[(size_t)c];
        interpolatedGradient+=0.5*(lowerGradient[(size_t)c]
            +upperGradient[(size_t)c])*area[(size_t)c];
    }
    const double directGradient=(upperPressure-lowerPressure)*metric.magnitude/metric.spacing;
    return velocityFlux-inverseMomentumDiagonal*(directGradient-interpolatedGradient);
}

/// @brief 从预测体积通量扣除 response 乘以 upper 与 lower 的压力修正差，返回校正通量。
inline double correct(double predictedFlux,double response,
                      double lowerCorrection,double upperCorrection) {
    return predictedFlux-response*(upperCorrection-lowerCorrection);
}

/// @brief 固定网格上的恒定动量响应预测，调用方负责面 COPY 和发布。
/// @param[in] response 已按所选阶段换算的正时间区间除以常密度 [s·m³/kg]。
/// @param[out] flux 规范面体积通量，使用本轮速度与物理压力。
/// @param[out] changedResponse 非空时同步写压力差响应系数。响应未变时保留上一版系数。
/// @param[in] gradient 本轮已求值的物理压力梯度。只访问有压差响应面的端点 [Pa/m]。
inline void construct(const State::DistributedFieldView& velocity,const State::DistributedFieldView& pressure,
        double response,const std::vector<Discretization::CellFace>& faces,
        const std::vector<Discretization::CellFaceGeometry>& metrics,
        const std::vector<std::array<double,3>>& gradient,
        std::vector<double>& flux,std::vector<double>* changedResponse) {
    for(std::size_t i=0;i<faces.size();++i) {
        const auto& f=faces[i];
        const auto& metric=metrics[i];
        const auto index=Discretization::cellFaceIndex(*velocity.geometry,f.axis,f.lower);
        if(f.blocked) {
            flux[index]=0.; // 虚拟速度只用于黏性模板。
            if(changedResponse)(*changedResponse)[index]=0.;
        } else if(f.hasPressureResponse()) {
            std::array<double,3> a{},b{};for(int c=0;c<3;++c){a[c]=velocity.read(f.lower,c);b[c]=velocity.read(f.upper,c);}
            flux[index]=predict(a,b,gradient[f.lower],gradient[f.upper],metric,
                                   pressure.read(f.lower,0),pressure.read(f.upper,0),response);
            if(changedResponse)(*changedResponse)[index]=response*metric.magnitude/metric.spacing;
        } else {
            flux[index]=Numerics::CanonicalFace::volumeFlux(metric.area,[&](int c){return velocity.read(f.boundary,c);});
            if(changedResponse)(*changedResponse)[index]=0.;
        }
    }
}

} // namespace SF::Pressure::RhieChow
