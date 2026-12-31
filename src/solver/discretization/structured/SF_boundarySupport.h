#pragma once

/// @file SF_boundarySupport.h
/// @brief 按活动空间算子的实际读取并集绑定分侧模板。

#include "solver/discretization/convection/SF_facePlan.h"
#include "solver/discretization/diffusion/SF_viscousCentral6.h"
#include "core/interfaces/SF_log.h"
#include "core/mesh/SF_meshBoundaryGeometry.h"

namespace SF::Flux {

/// @brief 从已编译的空间方法生成与几何无关的面支撑。
inline FaceSupport faceSupport(FDM::ConvectionScheme convection,FDM::ViscousScheme diffusion) {
    FaceSupport support;
    support.tangentCount=Math::activeDimensionCount()-1;
    if (support.tangentCount<1) throw std::runtime_error("Wall support needs two or three active axes");
    visitConvectionOffsets(convection,[&](const auto& offsets) {
        support.convectionWidth=static_cast<int>(std::size(offsets));
        for (int offset:offsets) support.add(offset,0);
    });
    if (diffusion!=FDM::ViscousScheme::Central6)
        throw std::runtime_error("No side-specific support for the selected viscous scheme");
    Viscous::central6Support([&](int offset,int shift){
        support.add(offset,shift);
        if (shift && support.tangentCount==2) support.add(offset,shift,1);
    });
    support.freeze();
    return support;
}

/// @brief 按实际读取偏移向边界登记跨壁支撑。只在固定几何和阶段状态已经绑定后执行一次。
/// @param[in,out] boundary 持有投影权重和各阶段样本，必须比返回的面计划长寿。
/// @param[in] mu 与活动黏性离散同源的动力黏度，单位 Pa s。
inline FacePlan buildBoundarySupport(const Field& field,FDM::IStencilBoundary& boundary,double mu,
                                     FaceSupport support) {
    const int inactive=Math::singleInactiveDirectionIndex();
    if (support.tangentCount!=Math::activeDimensionCount()-1 || support.depth<=0 || field.NG()<support.depth)
        throw std::runtime_error("Side-specific supports require matching active axes and sufficient halo depth");
    FacePlan plan;
    plan.strategy=FDM::IBMNearWallFlux::ClosedStencil;
    plan.classification=FaceClassification::Fixed;
    plan.boundary=&boundary;
    plan.support=std::move(support);
    StencilSide side;
    side.slots.resize(plan.support.points.size());
    int disconnected=0;
    for (const auto dir:{Math::XI,Math::ETA,Math::ZETA}) {
        if (!Math::isDirectionActive(dir)) continue;
        const int n=static_cast<int>(dir);
        auto& operations=plan.directions[dir];
        auto& indices=plan.sideIndex[dir];
        operations.reserve(directionalFaceCount(field,dir));
        indices.reserve(directionalFaceCount(field,dir));
        Math::forFaces(field,dir,[&](int i,int j,int k) {
            indices.push_back(-1);
            if (!Math::shouldCalculateFaceFlux(field,dir,i,j,k))
                throw std::runtime_error("Side-specific wall supports require a serial patch without shared faces");
            const auto node=[&](int offset,int shift=0,int axis=0) {
                const int tangent=inactive<0 ? (n+1+axis)%3 : 3-inactive-n;
                std::array<int,3> a{i,j,k};
                a[dir]+=offset; a[tangent]+=shift;
                return a;
            };
            const auto id=[&](const auto& a){return field.getIdx(a[0],a[1],a[2]);};
            const auto fluid=[&](const auto& a){return StructuredMesh::BoundaryGeometry::isPhysicalFluidPoint(field,a[0],a[1],a[2]);};
            const bool left=fluid(node(0)),right=fluid(node(1));
            if (!left && !right) { operations.push_back(FaceOperation::Zero); return; }
            const int lo=id(node(0)),hi=id(node(1));
            const bool split=left && right && boundary.bindSample(lo,hi)>=0;
            if (split) ++disconnected;
            for (int s=0;s<(split?2:1);++s) {
                side.split=split;
                bool cut=false;
                for (std::size_t index=0;index<plan.support.points.size();++index) {
                    const auto [offset,shift,axis]=plan.support.points[index];
                    // 隔断面固定从本侧读。连通面从该半模板的相邻流体点读。
                    const int reader=split ? (s==0 ? lo : hi) : (left && (!right || offset<=0) ? lo : hi);
                    side.slots[index]=boundary.bindSample(reader,id(node(offset,shift,axis)));
                    cut|=side.slots[index]>=0;
                }
                if (split && !cut) throw std::runtime_error("Missing one side of a disconnected wall face");
                if (cut) {
                    if (s==0) indices.back()=static_cast<int>(plan.sides.size());
                    plan.sides.push_back(side);
                }
            }
            operations.push_back(indices.back()<0 ? FaceOperation::HighOrder : FaceOperation::ClosedStencil);
        });
    }
    boundary.finishBinding(mu);
    broadcast("IBM side-specific face stencils: ",plan.sides.size());
    broadcast("IBM disconnected faces: ",disconnected);
    return plan;
}

} // namespace SF::Flux
