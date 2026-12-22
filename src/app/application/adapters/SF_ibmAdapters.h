#pragma once

/// @file SF_ibmAdapters.h
/// @brief 将 concrete IBM implementation 暴露为 solver immersed interfaces。
///
/// Data flow:
///   IBM::IB / CompositeIB
///       -> application adapter
///       -> IImmersedBoundary
///       -> existing numerical caller
///
/// Adapter 不选择 solver runner、IBM 数学方法或 timestep lifecycle。
///
/// @par 接口约定
/// 调用方提供单 patch 或多 patch 的当前 Field、求值时刻和 dt。适配器把请求交给已绑定的 IBM Ghost 边界对象。

#include "core/interfaces/SF_boundaryPipeline.h"
#include "core/interfaces/SF_executionRuntime.h"

#include <vector>

namespace SF {
class MultiBlockMesh;
struct MeshBlockField;
namespace IBM {
class IB;
class CompositeIB;
}
namespace Application::Adapters {

class IBBoundaryAdapter final : public FDM::IImmersedBoundary {
public:
    explicit IBBoundaryAdapter(IBM::IB* ibm);
    bool commitGeometry(Field&,double) override;
    FDM::IStencilBoundary* stencilBoundary() override;
    void apply(Field& field, double time, double dt) override;
private:
    IBM::IB* ibm_ = nullptr;
};

class MultiPatchIBAdapter final
    : public FDM::IImmersedBoundary {
public:
    MultiPatchIBAdapter(
        IBM::CompositeIB* ibm,
        MultiBlockMesh* mesh,
        const std::vector<int>* localPatchIds);
    void apply(Field&, double time, double dt) override;
    void apply(const std::vector<Field*>& fields,
               double time, double dt) override;
private:
    IBM::CompositeIB* ibm_ = nullptr;
    MultiBlockMesh* mesh_ = nullptr;
    const std::vector<int>* localPatchIds_ = nullptr;
};

} // namespace Application::Adapters
} // namespace SF
