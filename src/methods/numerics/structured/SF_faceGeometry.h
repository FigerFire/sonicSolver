#pragma once

/// @file SF_faceGeometry.h
/// @brief 结构网格守恒面度量访问。
///
/// @par 接口约定
/// 面度量包含方向和面积信息。用 cofactor 投影得到的通量不能再按单位法向通量重复乘面积。

#include "methods/numerics/structured/SF_canonicalFace.h"
#include "methods/numerics/structured/SF_iteration.h"

namespace SF::Math {

inline double metricCofactor(double metric, double inverseJacobian) {
    return Numerics::CanonicalFace::metricCofactor(metric, inverseJacobian);
}

/// @brief The outer directional slot of a half-volume is its geometric wall.
inline bool slipWallFaceNode(const Field& field,int i,int j,int k,Dir d,
                              int& wi,int& wj,int& wk) {
    if (!field.hasIntegratedSlipWall()) return false;
    const int tag=static_cast<int>(d)+1;
    wi=i; wj=j; wk=k;
    if (field.slipWallNormal(wi,wj,wk)==tag) return true;
    int di,dj,dk;
    dirOffset(d,di,dj,dk);
    wi+=di; wj+=dj; wk+=dk;
    return field.slipWallNormal(wi,wj,wk)==-tag;
}

/// @brief A tangential shared face on a wall row has half the Cartesian area.
inline bool isSlipTangentFace(const Field& field,int i,int j,int k,Dir d) {
    if (!field.hasIntegratedSlipWall()) return false;
    const auto tangent=[&](int a,int b,int c) {
        const int tag=field.slipWallNormal(a,b,c);
        return tag!=0 && std::abs(tag)!=static_cast<int>(d)+1;
    };
    int di,dj,dk;
    dirOffset(d,di,dj,dk);
    return tangent(i,j,k) || tangent(i+di,j+dj,k+dk);
}

inline void faceMetrics(const Field& field,
                        int i, int j, int k, Dir d,
                        double metrics[4]) {
    const auto geometry = Numerics::CanonicalFace::geometry(
        field, static_cast<int>(d), i, j, k);
    metrics[0] = geometry.cofactor[0];
    metrics[1] = geometry.cofactor[1];
    metrics[2] = geometry.cofactor[2];
    metrics[3] = geometry.inverseJacobian;
    if (isSlipTangentFace(field,i,j,k,d))
        for (int c=0;c<3;++c) metrics[c]*=0.5;
}

} // namespace SF::Math
