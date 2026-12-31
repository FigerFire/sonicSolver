/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_meshBoundaryGeometry.h
/// @brief 中立结构网格边界拓扑和几何查询。
///
/// @par 接口约定
/// 方向和面编号属于结构网格索引。构造物理法向时使用实际节点坐标和活动维度；不能用分量编号代替物理面法向。

#include "core/field/SF_field.h"
#include "core/mesh/SF_dimension.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <iostream>
#include <string>
#include <vector>

namespace SF::StructuredMesh::BoundaryGeometry {

/// @brief 边界 set 的结构化拓扑信息。
struct BoundarySetInfo {
    bool valid = false;
    int axis = -1;
    std::array<double, 3> normal{0.0, 0.0, 1.0};
};

inline int axisSize(const Field& field, int axis) {
    if (axis == 0) return field.NX();
    if (axis == 1) return field.NY();
    return field.NZ();
}

inline int coordinateIndexForAxis(int i, int j, int k, int axis) {
    if (axis == 0) return i;
    if (axis == 1) return j;
    return k;
}

inline bool onAxisBoundary(const Field& field,
                           int i, int j, int k,
                           int axis) {
    const int lo = field.NG();
    const int hi = lo + axisSize(field, axis) - 1;
    const int coord = coordinateIndexForAxis(i, j, k, axis);
    return coord == lo || coord == hi;
}

inline bool isPhysicalPoint(const Field& field, int i, int j, int k) {
    const int ng = field.NG();
    return i >= ng && i < ng + field.NX()
        && j >= ng && j < ng + field.NY()
        && k >= ng && k < ng + field.NZ();
}

/// @brief 仅查询存储位置与通信映射。数据是否已按当前版本 COPY 仍由外层计划保证。
inline bool isMappedPoint(const Field& field,int i,int j,int k) {
    if(i<0 || i>=field.MX() || j<0 || j>=field.MY() || k<0 || k>=field.MZ()) return false;
    return isPhysicalPoint(field,i,j,k) || field.isCommunicationHalo(i,j,k);
}

/// @brief 仅物理流体节点可充当内部模板的读点。通信副本不产生第二个物理读点。
inline bool isPhysicalFluidPoint(const Field& field,int i,int j,int k) {
    return isPhysicalPoint(field,i,j,k) && field.CellFlag(i,j,k)==FLUID_CELL;
}

/// @brief 识别已分类的非流体点。沿用周期缝的映射副本语义，普通域外层不参与分类。
inline bool isClassifiedNonFluidPoint(const Field& field,int i,int j,int k) {
    return (isPhysicalPoint(field,i,j,k) || (field.periodic.axis>=0 && isMappedPoint(field,i,j,k)))
        && field.CellFlag(i,j,k)!=FLUID_CELL;
}

inline std::array<double, 3> normalized(std::array<double, 3> v) {
    const double mag = std::hypot(v[0],v[1],v[2]);
    if (!(mag>0.) || !std::isfinite(mag))
        throw std::invalid_argument("Boundary normal requires a finite, nonzero geometric direction.");
    return {v[0] / mag, v[1] / mag, v[2] / mag};
}

inline double dot(const std::array<double, 3>& a,
                  const std::array<double, 3>& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline std::array<double, 3> cross(const std::array<double, 3>& a,
                                   const std::array<double, 3>& b) {
    return {
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0]
    };
}

inline std::array<double, 3> point(const Field& field, int i, int j, int k) {
    return {field.X(i, j, k), field.Y(i, j, k), field.Z(i, j, k)};
}

inline std::array<double, 3> subtract(const std::array<double, 3>& a,
                                      const std::array<double, 3>& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline std::array<double, 3> add(const std::array<double, 3>& a,
                                 const std::array<double, 3>& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

inline std::array<double, 3> estimateAxisNormal(const Field& field, int axis) {
    const int ng = field.NG();
    const int i0 = ng;
    const int j0 = ng;
    const int k0 = ng;
    const int i1 = ng + field.NX() - 1;
    const int j1 = ng + field.NY() - 1;
    const int k1 = ng + field.NZ() - 1;

    if (axisSize(field, axis) >= 2) {
        std::array<double, 3> sum{0.0, 0.0, 0.0};
        int n = 0;
        if (axis == 0) {
            for (int k = k0; k <= k1; ++k)
                for (int j = j0; j <= j1; ++j) {
                    sum = add(sum, subtract(point(field, i0 + 1, j, k),
                                            point(field, i0, j, k)));
                    ++n;
                }
        } else if (axis == 1) {
            for (int k = k0; k <= k1; ++k)
                for (int i = i0; i <= i1; ++i) {
                    sum = add(sum, subtract(point(field, i, j0 + 1, k),
                                            point(field, i, j0, k)));
                    ++n;
                }
        } else {
            for (int j = j0; j <= j1; ++j)
                for (int i = i0; i <= i1; ++i) {
                    sum = add(sum, subtract(point(field, i, j, k0 + 1),
                                            point(field, i, j, k0)));
                    ++n;
                }
        }
        if (n > 0) return normalized(sum);
    }

    const int a0 = (axis + 1) % 3;
    const int a1 = (axis + 2) % 3;
    auto shifted = [&](int i, int j, int k, int a) {
        if (a == 0 && field.NX() > 1) i = std::min(i + 1, i1);
        if (a == 1 && field.NY() > 1) j = std::min(j + 1, j1);
        if (a == 2 && field.NZ() > 1) k = std::min(k + 1, k1);
        return point(field, i, j, k);
    };

    const auto p0 = point(field, i0, j0, k0);
    const auto ta = subtract(shifted(i0, j0, k0, a0), p0);
    const auto tb = subtract(shifted(i0, j0, k0, a1), p0);
    return normalized(cross(ta, tb));
}

/// @brief 由实体点集合确定唯一结构法向。网格通信与边界闭合共用此判断。
/// @param[in] activeOnly 为真时排除已由 empty 声明的计算方向。
/// @return 唯一的轴号，空集、棱角或仍有歧义时返回 -1。不读取幽灵值。
inline int structuredBoundaryAxis(const Field& field,const std::vector<int>& indices,
                                  bool activeOnly=false) {
    std::array<int,3> ends{};
    for(int id:indices) {
        int i,j,k;
        field.getIJK(id,i,j,k);
        if(!isPhysicalPoint(field,i,j,k))continue;
        for(int d=0;d<3;++d) {
            const int pos=coordinateIndexForAxis(i,j,k,d)-field.NG();
            ends[d]|=pos==0 ? 1 : pos==axisSize(field,d)-1 ? 2 : 4;
        }
    }
    int axis=-1,count=0,thin=-1,both=0;
    for(int d=0;d<3;++d) {
        if(activeOnly && !Math::isDirectionActiveIndex(d))continue;
        if(!ends[d] || (ends[d]&4))continue;
        // 两点宽的切向跨距也只有两个端面。仅这一事实不能与已确定的法向并列。
        // 一个集合仍可同时登记某轴两侧。只有无其他候选且该轴唯一时，才能这样解释两点轴。
        if(ends[d]==3 && axisSize(field,d)==2) { thin=d; ++both; }
        else { axis=d; ++count; }
    }
    if(count==1)return axis;
    return count==0 && both==1 ? thin : -1;
}

inline BoundarySetInfo analyzeBoundarySet(const Field& field,
                                          const std::string& name) {
    const auto& sets = field.getAllSets();
    auto it = sets.find(name);
    if (it == sets.end() || it->second.empty()) return {};

    const int axis=structuredBoundaryAxis(field,it->second);
    if(axis<0)return {};
    BoundarySetInfo info;
    info.valid=true;
    info.axis=axis;
    info.normal = estimateAxisNormal(field, info.axis);
    return info;
}

inline int boundaryAxisForSet(const Field& field, const std::string& name) {
    const BoundarySetInfo info = analyzeBoundarySet(field, name);
    if (!info.valid) {
        std::cerr << "[SF FATAL] Boundary set '" << name
                  << "' is not located on one structured boundary direction."
                  << std::endl;
        std::exit(1);
    }
    return info.axis;
}

/// @brief 返回唯一的活动法向，缺少支撑或法向不唯一时由绑定方报告错误。
inline int activeBoundaryAxisForSet(const Field& field,
                                    const std::string& name) {
    const auto& sets = field.getAllSets();
    auto it = sets.find(name);
    if (it == sets.end() || it->second.empty()) {
        throw std::invalid_argument("Empty or missing boundary set: "+name);
    }

    const int axis=structuredBoundaryAxis(field,it->second,true);
    if(axis<0)
        throw std::invalid_argument("Boundary set must have one active structured normal: "+name);
    return axis;
}

} // namespace SF::StructuredMesh::BoundaryGeometry
