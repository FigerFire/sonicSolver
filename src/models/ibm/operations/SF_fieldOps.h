#pragma once

/// @file SF_fieldOps.h
/// @brief IBM 对 canonical Field 的无状态读取、校验和写入操作。
///
/// @par 接口约定
/// 按已选状态布局读取密度和动量。setMomentum 写回守恒动量；调用方须明确给定的是速度还是动量。

#include "SF_fluidStateModel.h"
#include "SF_field.h"

#include "core/mesh/SF_nodalQuadrature.h"

#include <cmath>
#include <stdexcept>

namespace SF::IBM::FieldOps {

/// @brief 三维结构索引值对象。
struct Index3 {
    int i = 0;
    int j = 0;
    int k = 0;
};

inline Index3 index3(const Field& field, int localCell) {
    if (localCell < 0 || localCell >= field.TotalSize()) {
        throw std::runtime_error("IBM local cell index is outside Field storage.");
    }
    Index3 result;
    field.getIJK(localCell,result.i,result.j,result.k);
    return result;
}

inline int momentumIndex(const Field& field) {
    return field.hasStateModel()
        ? field.stateModel()->momentumIndex(0) : RU;
}

inline int energyIndex(const Field& field) {
    return field.hasStateModel()
        ? field.stateModel()->energyIndex() : E;
}

inline double density(const Field& field, const Index3& index) {
    return field.hasStateModel()
        ? field.thermodynamicState(index.i,index.j,index.k).density
        : field(index.i,index.j,index.k,RHO);
}

inline double volume(const Field& field,const Index3& index) {
    return StructuredMesh::nodalVolume(field,index.i,index.j,index.k);
}

inline bool interior(const Field& field, const Index3& index) {
    const int ng = field.NG();
    return index.i >= ng && index.i < ng+field.NX()
        && index.j >= ng && index.j < ng+field.NY()
        && index.k >= ng && index.k < ng+field.NZ();
}

inline void validateState(
        const Field& field,
        int momentum,
        int energy,
        const Index3& index) {
    const double rho = density(field,index);
    if (!std::isfinite(rho) || rho <= 0.0) {
        throw std::runtime_error("IBM method found a non-positive density.");
    }
    if (!std::isfinite(field(index.i,index.j,index.k,momentum))
        || !std::isfinite(field(index.i,index.j,index.k,momentum+1))
        || !std::isfinite(field(index.i,index.j,index.k,momentum+2))
        || !std::isfinite(field(index.i,index.j,index.k,energy))) {
        throw std::runtime_error("IBM predictor state is non-finite.");
    }
}

inline Vector3 velocity(
        const Field& field,
        int momentum,
        const Index3& index) {
    const double rho = density(field,index);
    return {field(index.i,index.j,index.k,momentum)/rho,
            field(index.i,index.j,index.k,momentum+1)/rho,
            field(index.i,index.j,index.k,momentum+2)/rho};
}

inline Vector3 momentum(
        const Field& field,
        int momentumIndex,
        const Index3& index) {
    return {field(index.i,index.j,index.k,momentumIndex),
            field(index.i,index.j,index.k,momentumIndex+1),
            field(index.i,index.j,index.k,momentumIndex+2)};
}

inline void setMomentum(
        Field& field,
        int momentumIndex,
        const Index3& index,
        const Vector3& value) {
    field(index.i,index.j,index.k,momentumIndex) = value.x;
    field(index.i,index.j,index.k,momentumIndex+1) = value.y;
    field(index.i,index.j,index.k,momentumIndex+2) = value.z;
}

} // namespace SF::IBM::FieldOps
