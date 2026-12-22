#pragma once

/// @file SF_facePlan.h
/// @brief 为结构网格对流绑定局部面操作及可读支撑。
///
/// @par 接口约定
/// 模板宽度及固定面的处理方式由所选方法和几何决定。状态重构与分裂通量重构的输入不同；近壁面按绑定的计划取支撑。

#include "core/config/types/SF_ibmConfigTypes.h"
#include "core/mesh/SF_meshBoundaryGeometry.h"
#include "core/interfaces/SF_stencilBoundary.h"
#include "methods/numerics/structured/SF_structured.h"

#include <algorithm>
#include <array>
#include <iterator>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::Flux {

/// @brief 每面的执行操作。线性重构的额外支撑用相对偏移 -1 和 +2 表示。
enum class FaceOperation : unsigned char {
    Skip, Zero, HighOrder, ClosedStencil, Adjacent,
    FluidLinearUpstream, FluidLinearDownstream, FluidLinearBoth
};

/// @brief 固定串行面预计算。其他 IBM 布局继续按实际邻域判定。
enum class FaceClassification { Unimmersed, Inspect, Fixed };

/// @brief 二维面模板的实际读取并集。法向相对左节点，横向相对面所在网格线。
/// 整个 patch 共用一张偏移索引表。每侧只为真正使用的点存储槽号。
struct FaceSupport {
    // 三维切向按 (n+1)%3、(n+2)%3 编号。零偏移共用轴向槽。
    struct Offset { int normal, transverse, tangent; };
    int tangentCount=1;
    std::vector<Offset> points;
    int depth=0, convectionWidth=0;
    std::vector<int> lookup;

    void add(int normal,int transverse,int tangent=0) {
        if (tangent<0 || tangent>=tangentCount) throw std::invalid_argument("Invalid support tangent");
        if (std::any_of(points.begin(),points.end(),[&](Offset p) {
                return p.normal==normal && p.transverse==transverse && p.tangent==tangent;
            })) return;
        points.push_back({normal,transverse,tangent});
        // 左外面位于 -1，右外面位于最后一个物理节点。
        depth=std::max({depth,1-normal,normal,std::abs(transverse)});
    }
    void freeze() {
        lookup.assign(tangentCount*2*depth*(2*depth+1),-1);
        for (std::size_t i=0;i<points.size();++i) {
            const auto p=points[i];
            lookup[(p.tangent*2*depth+p.normal+depth-1)*(2*depth+1)+p.transverse+depth]=static_cast<int>(i);
        }
    }
    int index(int normal,int transverse,int tangent=0) const {
        if (tangent<0 || tangent>=tangentCount) throw std::invalid_argument("Invalid support tangent");
        if (normal<1-depth || normal>depth || transverse< -depth || transverse>depth)
            throw std::runtime_error("Read outside compiled face support");
        const int id=lookup.at((tangent*2*depth+normal+depth-1)*(2*depth+1)+transverse+depth);
        if (id<0) throw std::runtime_error("Unregistered face support");
        return id;
    }
};

struct StencilSide {
    std::vector<int> slots;
    bool split=false;
    /// @return 空指针表示直读 Q。非空结果由当前阶段的边界持有。
    const double* read(const FDM::IStencilBoundary& boundary,const FaceSupport& support,
                       int offset,int shift=0,int tangent=0) const {
        const int slot=slots.at(support.index(offset,shift,tangent));
        return slot<0 ? nullptr : boundary.sample(slot);
    }
};

/// @brief 固定几何下的方向面操作。只有实际跨壁的支撑分配分侧表，隔断面有连续两个表项。
struct FacePlan {
    FDM::IBMNearWallFlux strategy = FDM::IBMNearWallFlux::None;
    int ilwAccuracy = 0;
    std::optional<FDM::FluxSplitter> nearWallFlux;
    FaceClassification classification = FaceClassification::Unimmersed;
    std::array<std::vector<FaceOperation>, 3> directions;
    const FDM::IStencilBoundary* boundary=nullptr;
    std::array<std::vector<int>,3> sideIndex;
    std::vector<StencilSide> sides;
    FaceSupport support;
    const StencilSide* side(int axis,std::size_t face) const {
        if (!boundary) return nullptr;
        const int index=sideIndex[axis].at(face);
        return index<0 ? nullptr : &sides.at(index);
    }
};

template <int NStencil>
inline constexpr auto& wenoOffsets() {
    static_assert(NStencil == 4 || NStencil == 6 || NStencil == 8,
                  "Unsupported WENO stencil size");
    if constexpr (NStencil == 4) return Math::WENO3_OFFSETS;
    else if constexpr (NStencil == 6) return Math::WENO5_OFFSETS;
    else return Math::WENO7_OFFSETS;
}

/// @brief 格点式与分侧式绑定共享对流核的实际偏移。
template<class Visit>
inline void visitConvectionOffsets(FDM::ConvectionScheme scheme,const Visit& populate) {
    switch (scheme) {
    case FDM::ConvectionScheme::WENO3: populate(wenoOffsets<4>()); break;
    case FDM::ConvectionScheme::WENO5:
    case FDM::ConvectionScheme::TENO5: populate(wenoOffsets<6>()); break;
    case FDM::ConvectionScheme::WENO7: populate(wenoOffsets<8>()); break;
    case FDM::ConvectionScheme::Upwind1:
        throw std::runtime_error("Primitive upwind has no conservative IBM face stencil.");
    }
}

/// @brief 根据几何和选定模板确定面操作。固定 patch 仅在绑定时调用。
inline FaceOperation classifyFace(
        const Field& field, Math::Dir direction, int i, int j, int k,
        const int* offsets, int count, const FacePlan& plan) {
    if (!Math::shouldCalculateFaceFlux(field, direction, i, j, k))
        return FaceOperation::Skip;

    int di, dj, dk;
    Math::dirOffset(direction, di, dj, dk);
    const auto physicalFluid = [&](int offset) {
        return StructuredMesh::BoundaryGeometry::isPhysicalFluidPoint(field, i+offset*di, j+offset*dj, k+offset*dk);
    };
    const bool left = physicalFluid(0);
    const bool right = physicalFluid(1);
    if (!left && !right) return FaceOperation::Zero;

    const auto nonFluid = [&](int offset) {
        return StructuredMesh::BoundaryGeometry::isClassifiedNonFluidPoint(field, i+offset*di, j+offset*dj, k+offset*dk);
    };
    bool touchesIBM = false;
    for (int s = 0; s < count && !touchesIBM; ++s) touchesIBM = nonFluid(offsets[s]);
    if (!touchesIBM) return FaceOperation::HighOrder;

    const auto location = [&](int offset) {
        return "(" + std::to_string(i+offset*di) + "," + std::to_string(j+offset*dj)
            + "," + std::to_string(k+offset*dk) + ")";
    };
    const auto face = [&] {
        return " at face " + location(0) + ", direction=" + std::to_string(direction)
            + ", strategy=" + FDM::toString(plan.strategy);
    };
    const auto requireReadable = [&](int offset) {
        if (nonFluid(offset)
            && field.CellFlag(i+offset*di, j+offset*dj, k+offset*dk) != IBM_GHOST_CELL) {
            throw std::runtime_error(
                "IBM stencil reached SOLID_CELL at support " + location(offset) + face()
                + ", requested accuracy=" + std::to_string(plan.ilwAccuracy));
        }
    };
    switch (plan.strategy) {
    case FDM::IBMNearWallFlux::None:
        throw std::runtime_error("IBM stencil has no compiled near-wall strategy" + face());
    case FDM::IBMNearWallFlux::ClosedStencil:
        for (int s = 0; s < count; ++s) requireReadable(offsets[s]);
        return FaceOperation::ClosedStencil;
    case FDM::IBMNearWallFlux::LowOrder:
    case FDM::IBMNearWallFlux::FluidLinear:
        if (!plan.nearWallFlux)
            throw std::runtime_error("Missing compiled IBM one-sided face flux" + face());
        requireReadable(0);
        requireReadable(1);
        if (plan.strategy == FDM::IBMNearWallFlux::LowOrder || !left || !right)
            return FaceOperation::Adjacent;

        const bool upstream = physicalFluid(-1);
        const bool downstream = physicalFluid(2);
        if (upstream && downstream) return FaceOperation::FluidLinearBoth;
        if (upstream) return FaceOperation::FluidLinearUpstream;
        if (downstream) return FaceOperation::FluidLinearDownstream;
        throw std::runtime_error(
            "FluidLinear requires three consecutive physical fluid states" + face()
            + ", missing support at " + location(-1) + " and " + location(2));
    }
    throw std::runtime_error("Unknown IBM near-wall strategy" + face());
}

/// @brief 返回 forFaces 在该方向的槽数。非活动方向为零；活动方向比节点范围多一个面。
inline std::size_t directionalFaceCount(const Field& field, Math::Dir direction) {
    if (!Math::isDirectionActive(direction)) return 0;
    const std::size_t extent[] = {
        static_cast<std::size_t>(field.NX()),
        static_cast<std::size_t>(field.NY()),
        static_cast<std::size_t>(field.NZ())};
    std::size_t count = 1;
    for (int axis = 0; axis < 3; ++axis)
        count *= extent[axis] + (axis == direction);
    return count;
}

/// @brief 为已完成分类的固定 patch 按实际 WHICH 模板建立操作表。
inline FacePlan buildFacePlan(
        const Field& field, const FDM::TermRecipe& recipe,
        FDM::IBMNearWallFlux strategy, int ilwAccuracy,
        std::optional<FDM::FluxSplitter> nearWallFlux) {
    FacePlan plan{strategy, ilwAccuracy, nearWallFlux, FaceClassification::Fixed, {}};
    if (!Math::checkGhostDepth(field, recipe.haloWidth(), FDM::toString(recipe.convection())))
        throw std::runtime_error("Insufficient halo for the compiled IBM face stencil.");

    const auto populate = [&](const auto& offsets) {
        for (const auto direction : {Math::XI, Math::ETA, Math::ZETA}) {
            auto& operations = plan.directions[direction];
            operations.reserve(directionalFaceCount(field, direction));
            Math::forFaces(field, direction, [&](int i, int j, int k) {
                operations.push_back(classifyFace(
                    field, direction, i, j, k, offsets, std::size(offsets), plan));
            });
        }
    };
    visitConvectionOffsets(recipe.convection(),populate);
    return plan;
}

} // namespace SF::Flux
