#pragma once

/// @file SF_fieldAdapter.h
/// @brief IBM 方法访问 canonical Field 状态的内部适配器。
///
/// @par 接口约定
/// 按已选状态布局读取密度和动量。setMomentum 写回守恒动量；调用方须明确给定的是速度还是动量。

#include "SF_fluidStateModel.h"
#include "SF_field.h"

#include "core/mesh/SF_nodalQuadrature.h"

#include <cmath>
#include <stdexcept>

namespace SF::IBM::Forcing::FieldAdapter {

inline bool finiteVector(const Vector3& value) {
    return std::isfinite(value.x)
        && std::isfinite(value.y)
        && std::isfinite(value.z);
}

inline int momentumIndex(const Field& field) {
    return field.hasStateModel()
        ? field.stateModel()->momentumIndex(0) : RU;
}

inline int energyIndex(const Field& field) {
    return field.hasStateModel()
        ? field.stateModel()->energyIndex() : E;
}

inline double density(const Field& field, int i, int j, int k) {
    return field.hasStateModel()
        ? field.thermodynamicState(i,j,k).density
        : field(i,j,k,RHO);
}

inline double volume(const Field& field,int i,int j,int k) {
    return StructuredMesh::nodalVolume(field,i,j,k);
}

inline bool interior(const Field& field, int i, int j, int k) {
    const int ng = field.NG();
    return i >= ng && i < ng+field.NX()
        && j >= ng && j < ng+field.NY()
        && k >= ng && k < ng+field.NZ();
}

inline void validateState(const Field& field, int momentum, int energy,
                          int i, int j, int k) {
    const double rho = density(field,i,j,k);
    if (!std::isfinite(rho) || rho <= 0.0) {
        throw std::runtime_error("IBM method found a non-positive density.");
    }
    if (!std::isfinite(field(i,j,k,momentum))
        || !std::isfinite(field(i,j,k,momentum+1))
        || !std::isfinite(field(i,j,k,momentum+2))
        || !std::isfinite(field(i,j,k,energy))) {
        throw std::runtime_error("IBM predictor state is non-finite.");
    }
}

inline Vector3 velocity(const Field& field, int momentum,
                        int i, int j, int k) {
    const double rho = density(field,i,j,k);
    return {field(i,j,k,momentum)/rho,
            field(i,j,k,momentum+1)/rho,
            field(i,j,k,momentum+2)/rho};
}

inline void setMomentum(Field& field, int momentum,
                        int i, int j, int k, const Vector3& value) {
    field(i,j,k,momentum) = value.x;
    field(i,j,k,momentum+1) = value.y;
    field(i,j,k,momentum+2) = value.z;
}

} // namespace SF::IBM::Forcing::FieldAdapter
