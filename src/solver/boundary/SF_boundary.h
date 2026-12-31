/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_boundary.h
/// @brief 物理边界条件统一调度入口。

#include "core/config/SF_configTypes.h"
#include "reconstruction/SF_reconstruction.h"
#include "reconstruction/ILW/SF_boundaryClosure.h"
#include "SF_boundaryGeometry.h"
#include "core/mesh/SF_dimension.h"
#include "SF_thermodynamicClosure.h"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <type_traits>

namespace SF {
namespace Boundary {

/// @brief 识别相邻的线性对称面和其它已占用节点。对称面需共同声明 ρ、U、p。
/// @param[in] own 本次要绑定的外壁，特征端面统一检查时传空字符串。
/// @param[out] occupied 不允许再次写入的节点。
/// @param[out] symmetry 节点各相交对称面的外法向符号，零表示不相交。
/// @param[in] includeSlipEndpoints 仅给定整态的端面可接管已绑定 Linear 滑移壁的非积分端点。
void collectSideConditions(const Field&,const FDM::BoundaryConfig&,const std::string& own,
                           std::set<int>& occupied,std::map<int,std::array<int,3>>& symmetry,
                           bool includeSlipEndpoints=false);
/// @brief 整个端面的外延写完后，按横向对称性写入交线外层及双轴外层。
/// @param[in] sign 端面外法向的坐标符号。symmetry 为各横向的外法向符号，零表示不相交。
void publishSymmetryEdges(Field&,const std::array<int,3>& at,int axis,int sign,
                          const std::array<int,3>& symmetry);

template <typename T>
struct AlwaysFalse : std::false_type {};

/// @brief 拷贝普通虚胞的网格度规。
void copyMetrics(Field& field, int i, int j, int k,
                 int ii, int jj, int kk);

/// @brief 计算普通物理边界虚胞的镜像实胞索引。
void getMirrorIJK(int i, int j, int k,
                  int ng, int nx, int ny, int nz,
                  int& ii, int& jj, int& kk);

/// @brief 判断索引是否位于普通物理边界虚胞层。
inline bool isBoundaryGhostCell(const Field& field, int i, int j, int k) {
    const int ng = field.NG();
    return (i < ng || i >= field.NX() + ng ||
            j < ng || j >= field.NY() + ng ||
            k < ng || k >= field.NZ() + ng);
}

/// @brief 对实边界点外侧虚胞层执行回调。
///
/// 只填充活跃方向的外层虚胞；被 EMPTY 关闭的方向不在此处填充，
/// 避免与 EMPTY 边界条件产生角点冲突。
template <typename Fn>
void forBoundaryGhosts(Field& field, int i, int j, int k, Fn&& fn) {
    const int ng = field.NG();
    if (Math::isDirectionActiveIndex(0)) {
        if (i == ng) {
            for (int b = 0; b < ng; ++b) fn(b, j, k, i, j, k);
        }
        if (i == field.NX() + ng - 1) {
            for (int b = 1; b <= ng; ++b) fn(i + b, j, k, i, j, k);
        }
    }
    if (Math::isDirectionActiveIndex(1)) {
        if (j == ng) {
            for (int b = 0; b < ng; ++b) fn(i, b, k, i, j, k);
        }
        if (j == field.NY() + ng - 1) {
            for (int b = 1; b <= ng; ++b) fn(i, j + b, k, i, j, k);
        }
    }
    if (Math::isDirectionActiveIndex(2)) {
        if (k == ng) {
            for (int b = 0; b < ng; ++b) fn(i, j, b, i, j, k);
        }
        if (k == field.NZ() + ng - 1) {
            for (int b = 1; b <= ng; ++b) fn(i, j, k + b, i, j, k);
        }
    }
}

/// @brief 只沿指定普通物理边界法向填充外侧虚胞层。
///
/// 该函数用于按 patch 法向应用边界条件，避免角点处一个 patch 的 BC
/// 写入另一个 patch 的 ghost 层。
template <typename Fn>
void forBoundaryGhostsAlongAxis(Field& field,
                                int i, int j, int k,
                                int axis,
                                Fn&& fn) {
    const int ng = field.NG();
    if (!Math::isDirectionActiveIndex(axis)) return;

    if (axis == 0) {
        if (i == ng) {
            for (int b = 0; b < ng; ++b) fn(b, j, k, i, j, k);
        }
        if (i == field.NX() + ng - 1) {
            for (int b = 1; b <= ng; ++b) fn(i + b, j, k, i, j, k);
        }
    } else if (axis == 1) {
        if (j == ng) {
            for (int b = 0; b < ng; ++b) fn(i, b, k, i, j, k);
        }
        if (j == field.NY() + ng - 1) {
            for (int b = 1; b <= ng; ++b) fn(i, j + b, k, i, j, k);
        }
    } else if (axis == 2) {
        if (k == ng) {
            for (int b = 0; b < ng; ++b) fn(i, j, b, i, j, k);
        }
        if (k == field.NZ() + ng - 1) {
            for (int b = 1; b <= ng; ++b) fn(i, j, k + b, i, j, k);
        }
    }
}

/// @brief 遍历某个计算方向两端的物理面点。
template <typename Fn>
void forAxisBoundaryPoints(Field& field, int axis, Fn&& fn) {
    const int ng = field.NG();
    const int i0 = ng;
    const int i1 = field.NX() + ng - 1;
    const int j0 = ng;
    const int j1 = field.NY() + ng - 1;
    const int k0 = ng;
    const int k1 = field.NZ() + ng - 1;

    if (axis == 0) {
        for (int k = k0; k <= k1; ++k)
            for (int j = j0; j <= j1; ++j) {
                fn(i0, j, k);
                if (i1 != i0) fn(i1, j, k);
            }
    } else if (axis == 1) {
        for (int k = k0; k <= k1; ++k)
            for (int i = i0; i <= i1; ++i) {
                fn(i, j0, k);
                if (j1 != j0) fn(i, j1, k);
            }
    } else if (axis == 2) {
        for (int j = j0; j <= j1; ++j)
            for (int i = i0; i <= i1; ++i) {
                fn(i, j, k0);
                if (k1 != k0) fn(i, j, k1);
            }
    }
}

/// @brief 遍历一个BC设置引用的真实mesh set物理点。
template <typename T, typename Fn>
void forBoundarySettingPoints(Field& field,
                              const BCSetting<T>& bc,
                              Fn&& fn) {
    const auto& allSets = field.getAllSets();
    auto setIt = allSets.find(bc.name);
    if (setIt == allSets.end() || setIt->second.empty()) return;

    const int axis = (bc.type == EMPTY)
        ? Geometry::boundaryAxisForSet(field, bc.name)
        : Geometry::activeBoundaryAxisForSet(field, bc.name);

    const std::vector<int>& indices = setIt->second;
    for (int idx : indices) {
        int i = 0, j = 0, k = 0;
        field.getIJK(idx, i, j, k);
        if (!Geometry::isPhysicalPoint(field, i, j, k)) continue;
        if (bc.type != EMPTY && field.slipWallNormal(i,j,k)!=0) continue;
        fn(i, j, k, axis);
    }
}

/// @brief 按配置集合更新一个变量族的边界条件。
/// @param[in] coupledEdges 归耦合端面单独写入的交棱节点。
template <typename T>
void update(Field& field, const std::vector<BCSetting<T>>& bcSettings, int vIdx,
            FDM::ExteriorReconstruction reconstruction = {},const std::set<int>& coupledEdges = {}) {
    for (const auto& bc : bcSettings) {
        Law::Kind law;
        switch (bc.type) {
            case FIXED_VALUE: law = Law::Kind::FixedValue; break;
            case ZERO_GRADIENT: law = Law::Kind::ZeroGradient; break;
            case SYMMETRY: law = Law::Kind::Symmetry; break;
            case SLIP_WALL: law = Law::Kind::Slip; break;
            case EMPTY: law = Law::Kind::Empty; break;
            default: continue;
        }
        const T prescribed = bc.type == FIXED_VALUE ? bc.value : T{};
        forBoundarySettingPoints(field, bc, [&](int i, int j, int k, int axis) {
            if(!coupledEdges.empty() && coupledEdges.count(field.getIdx(i,j,k))) return;
            if constexpr (std::is_same_v<T, double>)
                Reconstruction::applyScalar(field,i,j,k,axis,vIdx,prescribed,law,reconstruction);
            else if constexpr (std::is_same_v<T, Vector3>)
                Reconstruction::applyVector(field,i,j,k,axis,vIdx,prescribed,law,reconstruction);
            else
                static_assert(AlwaysFalse<T>::value, "Unsupported boundary value type");
        });
    }
}

} // namespace Boundary
} // namespace SF
