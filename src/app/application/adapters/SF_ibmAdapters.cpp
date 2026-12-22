/// @file SF_ibmAdapters.cpp
/// @brief 转发 solver immersed ports 到现有 IB/CompositeIB 数值实现。
///
/// Data flow:
///   solver boundary/constraint request
///       -> typed IBM adapter
///       -> existing ghost、projection 或 KKT helper
///
/// 本文件只做 interface adaptation，不创建 MPI communicator 或执行循环。

#include "app/application/adapters/SF_ibmAdapters.h"

#include "SF_IBM.h"
#include "SF_MultiBlockMesh.h"
#include "SF_compositeIBM.h"

#include <stdexcept>

namespace SF::Application::Adapters {

IBBoundaryAdapter::IBBoundaryAdapter(
        IBM::IB* ibm)
    : ibm_(ibm) {}

bool IBBoundaryAdapter::commitGeometry(Field& field,double time) {
    return ibm_ && ibm_->commitGeometry(field,time);
}

FDM::IStencilBoundary* IBBoundaryAdapter::stencilBoundary() {
    return ibm_ ? ibm_->stencilBoundary() : nullptr;
}

void IBBoundaryAdapter::apply(
        Field& field, double time, double dt) {
    if (ibm_) ibm_->applyGhostCells(field, time, dt);
}

MultiPatchIBAdapter::MultiPatchIBAdapter(
        IBM::CompositeIB* ibm,
        MultiBlockMesh* mesh,
        const std::vector<int>* localPatchIds)
    : ibm_(ibm), mesh_(mesh), localPatchIds_(localPatchIds) {}

void MultiPatchIBAdapter::apply(Field&, double, double) {
    throw std::runtime_error(
        "MultiPatchIBAdapter requires the multi-patch entry.");
}

void MultiPatchIBAdapter::apply(
        const std::vector<Field*>&, double time, double dt) {
    if (ibm_ && mesh_ && localPatchIds_) {
        ibm_->applyLocalPatches(*mesh_, *localPatchIds_, time, dt);
    }
}

} // namespace SF::Application::Adapters
