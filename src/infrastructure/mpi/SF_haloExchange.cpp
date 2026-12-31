/// @file SF_haloExchange.cpp
/// @brief 按网格交换计划准备 halo、共享面及自由度残差的通信。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#include "SF_haloExchange.h"
#include "SF_MultiBlockMesh.h"
#include "SF_canonicalFace.h"
#include "SF_lxF.h"
#include "methods/numerics/structured/SF_structured.h"
#include "core/interfaces/SF_log.h"
#include "SF_valueTypes.h"
#include "SF_utility.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <utility>

namespace SF {
namespace Parallel {

using namespace MeshCommunication;

void HaloExchange::assembleGlobalDofResiduals(
        std::vector<MeshBlockField>& blocks,
        const std::vector<Residual*>& residuals) const {
    if (!plan_) {
        throw std::runtime_error(
            "GlobalDof residual assembly requires a communication plan.");
    }
    residualAssembler_.assemble(*plan_, blocks, residuals, backend_);
}

void HaloExchange::assembleGlobalDofResiduals(
        Field& localField, Residual& residual) const {
    if (!plan_ || localBlockId_ < 0) {
        // 单块串行网格没有共享 GlobalDof，也不会构造通信计划。此时
        // AccumulateGlobalDof 的数学作用是恒等映射，空间残差继续读取
        // 已暂存的 local residual。MPI 激活后缺失计划仍必须立即报错。
        if (!mpiEnabled_) return;
        throw std::runtime_error(
            "GlobalDof residual assembly requires a configured local block.");
    }
    residualAssembler_.assemble(
        *plan_, localField, residual, localBlockId_, backend_);
}

void HaloExchange::configure(
        const HaloExchangePlan* plan,
        int localBlockId,
        const Backend::CommunicationBackend* backend) {
    residualAssembler_ = {};
    faceCopy_ = {};
    faceBatches_.clear();
    stateCopy_ = {};
    boxCopies_.clear();
    identifierCopies_.clear();
    plan_ = plan;
    localBlockId_ = localBlockId;
    backend_ = backend;
    rank_ = backend ? backend->rank() : 0;
    size_ = backend ? std::max(1, backend->size()) : 1;
    mpiRank_ = rank_;
    mpiSize_ = size_;
    mpiEnabled_ = backend && backend->active();
    communicationRanks_ = mpiEnabled_ ? buildCommunicationRanks() : std::vector<int>{};
    // 仅用每个进程都拥有的全局块信息选择面协议。不得以局部视图数量、类型或
    // 持有面数决定标签，尤其是只接收不发送的进程也必须使用同一份紧凑计划。
    soleFaceBlock_ = -1;
    if (mpiEnabled_ && plan_ && plan_->blockInfos.size() == static_cast<std::size_t>(size_)) {
        std::vector<int> byRank(size_, -1);
        for (int b = 0; b < size_; ++b) {
            const int owner = ownerRank(b);
            if (plan_->blockInfos[b].blockId != b || owner < 0 || owner >= size_
                || byRank[owner] >= 0) return;
            byRank[owner] = b;
        }
        soleFaceBlock_ = byRank[rank_];
    }
}

int HaloExchange::ownerRank(int blockId) const {
    if (blockId < 0 || size_ <= 0) return -1;
    if (plan_ && blockId < (int)plan_->blockOwnerRanks.size()) {
        return plan_->blockOwnerRanks[(size_t)blockId];
    }
    return blockId % size_;
}

const HaloBlockPlan* HaloExchange::localPlan() const {
    return blockPlan(localBlockId_);
}

const HaloBlockPlan* HaloExchange::blockPlan(int blockId) const {
    if (!plan_) return nullptr;
    for (const auto& blockPlan : plan_->blockPlans) {
        if (blockPlan.blockId == blockId) return &blockPlan;
    }
    return nullptr;
}

std::vector<int> HaloExchange::buildCommunicationRanks() const {
    std::set<int> ranks;
    if (!plan_) return {};
    auto connect = [&](int firstBlock, int secondBlock) {
        const int first = ownerRank(firstBlock);
        const int second = ownerRank(secondBlock);
        if (first < 0 || first >= size_ || second < 0 || second >= size_)
            throw std::runtime_error("Halo neighbour plan references an invalid rank.");
        if (first == rank_ && second != rank_) {
            ranks.insert(second);
        }
        if (second == rank_ && first != rank_) {
            ranks.insert(first);
        }
    };
    for (const auto& block : plan_->blockPlans) {
        for (const auto& mapping : block.cells) {
            connect(mapping.ownerBlock, mapping.donorBlock);
        }
    }
    for (const auto& group : plan_->interfaceSyncGroups) {
        for (size_t first = 0; first < group.points.size(); ++first) {
            for (size_t second = first + 1;
                 second < group.points.size(); ++second) {
                connect(group.points[first].blockId,
                        group.points[second].blockId);
            }
        }
    }
    for (const auto& group : plan_->interfaceFluxSyncGroups) {
        for (size_t first = 0; first < group.faces.size(); ++first) {
            for (size_t second = first + 1;
                 second < group.faces.size(); ++second) {
                connect(group.faces[first].blockId,
                        group.faces[second].blockId);
            }
        }
    }
    return {ranks.begin(), ranks.end()};
}

std::vector<int> HaloExchange::rankInteriorCounts(
        int components) const {
    if (!plan_ || components <= 0) {
        throw std::runtime_error(
            "Halo communication requires a positive component count and "
            "a precomputed topology plan.");
    }
    std::vector<int> counts((size_t)size_, 0);
    for (const auto& block : plan_->blockInfos) {
        const int owner = ownerRank(block.blockId);
        if (owner < 0 || owner >= size_
            || block.interiorPointCount < 0) {
            throw std::runtime_error(
                "Halo plan contains an invalid block owner/count.");
        }
        counts[(size_t)owner] +=
            block.interiorPointCount * components;
    }
    return counts;
}

void HaloExchange::exchangeNeighbourPayload(
        const std::vector<double>& send,
        const std::vector<int>& counts,
        const std::vector<int>& displacements,
        int tag,
        std::vector<double>& received) const {
    if (!backend_ || !backend_->active()) return;
    if ((int)counts.size() != size_
        || (int)displacements.size() != size_
        || counts[(size_t)rank_] != (int)send.size()) {
        throw std::runtime_error(
            "Neighbour payload layout differs from the local static plan.");
    }
    std::copy(send.begin(), send.end(),
              received.begin() + displacements[(size_t)rank_]);
    backend_->exchangeNeighbours(
        send, counts, displacements, communicationRanks_, tag, received);
}

namespace {

struct InterfacePoint3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

static InterfacePoint3 operator+(const InterfacePoint3& a,
                                 const InterfacePoint3& b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}

static InterfacePoint3 operator*(const InterfacePoint3& a, double s) {
    return {a.x * s, a.y * s, a.z * s};
}

static double interfaceNorm2(const InterfacePoint3& p) {
    return p.x * p.x + p.y * p.y + p.z * p.z;
}

static InterfacePoint3 interfaceFaceCofactorVector(
        const MeshBlockField& block,
        const HaloInterfaceFace& face,
        bool& ok) {
    ok = false;
    if (face.direction < 0 || face.direction > 2) return {};

    double metrics[4] = {0.0, 0.0, 0.0, 0.0};
    Math::faceMetrics(block.field,
                      face.i,
                      face.j,
                      face.k,
                      (Math::Dir)face.direction,
                      metrics);
    InterfacePoint3 n{metrics[0], metrics[1], metrics[2]};
    const double n2 = interfaceNorm2(n);
    ok = std::isfinite(n.x) && std::isfinite(n.y) &&
         std::isfinite(n.z) && n2 > 1.0e-300;
    return n;
}

/// @brief 仅打包Field的内部物理点（不含ghost层），与OpenCFD做法一致。
/// @return interior-only平铺buffer: [k][j][i][var]，interior索引 = (k*nx + j)*ny + i
static std::vector<double> packInteriorField(const Field& field) {
    int ng = field.NG();
    int nx = field.NX();
    int ny = field.NY();
    int nz = field.NZ();
    int nPoints = nx * ny * nz;
    std::vector<double> buffer((size_t)nPoints * (size_t)field.NVar(), 0.0);
    size_t p = 0;
    for (int k = ng; k < ng + nz; ++k) {
        for (int j = ng; j < ng + ny; ++j) {
            for (int i = ng; i < ng + nx; ++i) {
                for (int v = 0; v < field.NVar(); ++v) {
                    buffer[p++] = field(i, j, k, v);
                }
            }
        }
    }
    return buffer;
}

static void requireScalarCompatible(const Field& field,
                                    const std::vector<double>& values,
                                    const char* context) {
    if ((int)values.size() != field.TotalSize()) {
        throw std::runtime_error(std::string(context)
            + ": scalar value count does not match Field::TotalSize.");
    }
}

static std::vector<double> packInteriorScalar(
        const Field& field,
        const std::vector<double>& values) {
    requireScalarCompatible(field, values, "haloExchange scalar pack");
    int ng = field.NG();
    int nx = field.NX();
    int ny = field.NY();
    int nz = field.NZ();
    int nPoints = nx * ny * nz;
    std::vector<double> buffer((size_t)nPoints, 0.0);
    size_t p = 0;
    for (int k = ng; k < ng + nz; ++k) {
        for (int j = ng; j < ng + ny; ++j) {
            for (int i = ng; i < ng + nx; ++i) {
                const int id = field.getIdx(i, j, k);
                const double value = values[(size_t)id];
                if (!std::isfinite(value)) {
                    throw std::runtime_error(
                        "haloExchange scalar pack found non-finite value.");
                }
                buffer[p++] = value;
            }
        }
    }
    return buffer;
}

static void writeInteriorScalar(const Field& field,
                                std::vector<double>& values,
                                int interiorIndex,
                                double value) {
    requireScalarCompatible(field, values, "haloExchange scalar write");
    if (interiorIndex < 0) return;
    int ng = field.NG();
    int nx = field.NX();
    int ny = field.NY();
    int nz = field.NZ();
    int nPoints = nx * ny * nz;
    if (interiorIndex >= nPoints) return;

    int i = interiorIndex % nx + ng;
    int j = (interiorIndex / nx) % ny + ng;
    int k = interiorIndex / (nx * ny) + ng;
    if (!std::isfinite(value)) {
        broadcast("Fatal: ",
                  "haloExchange scalar write received non-finite value.");
        std::exit(1);
    }
    values[(size_t)field.getIdx(i, j, k)] = value;
}

static void writeInteriorPoint(Field& field,
                               int interiorIndex,
                               const std::vector<double>& values) {
    if (interiorIndex < 0) return;
    int ng = field.NG();
    int nx = field.NX();
    int ny = field.NY();
    int nz = field.NZ();
    int nPoints = nx * ny * nz;
    if (interiorIndex >= nPoints) return;

    int i = interiorIndex % nx + ng;
    int j = (interiorIndex / nx) % ny + ng;
    int k = interiorIndex / (nx * ny) + ng;
    if ((int)values.size() != field.NVar()) return;
    for (int v = 0; v < field.NVar(); ++v) {
        field(i, j, k, v) = values[(size_t)v];
    }
}

static bool scalarInteriorDataOffset(int interior,
                                     int rank,
                                     const std::vector<int>& displacements,
                                     const std::vector<int>& counts,
                                     const std::vector<double>& allData,
                                     size_t& offset) {
    if (rank < 0 || rank >= (int)counts.size()) return false;
    if (interior < 0) return false;
    const size_t localOffset = (size_t)interior;
    if (localOffset + 1 > (size_t)counts[(size_t)rank]) return false;
    offset = (size_t)displacements[(size_t)rank] + localOffset;
    return offset < allData.size();
}

static bool interiorDataOffset(int interior,
                               int rank,
                               int nVar,
                               const std::vector<int>& displacements,
                               const std::vector<int>& counts,
                               const std::vector<double>& allData,
                               size_t& offset) {
    if (rank < 0 || rank >= (int)counts.size()) return false;
    if (interior < 0) return false;
    const size_t localOffset = (size_t)interior * (size_t)nVar;
    if (localOffset + (size_t)nVar > (size_t)counts[(size_t)rank]) return false;
    offset = (size_t)displacements[(size_t)rank] + localOffset;
    return offset + (size_t)nVar <= allData.size();
}

static void ownerCopyScalarInterfaceSyncGroups(
        const HaloExchangePlan& plan,
        const std::function<bool(int, int, size_t&)>& pointDataOffset,
        std::vector<double>& allData,
        const std::function<void(int, int, double)>& localWriter,
        const std::function<bool(const HaloInterfaceSyncGroup&)>&
            participates = {}) {
    for (const HaloInterfaceSyncGroup& group : plan.interfaceSyncGroups) {
        if (participates && !participates(group)) continue;
        if (group.points.empty() || group.canonicalOwner < 0 ||
            group.canonicalOwner >= (int)group.points.size()) {
            throw std::runtime_error(
                "GlobalDof scalar copy has no valid canonical owner.");
        }
        const HaloInterfacePoint& owner =
            group.points[(size_t)group.canonicalOwner];
        size_t ownerOffset = 0;
        if (!pointDataOffset(owner.blockId,
                             owner.interiorIndex,
                             ownerOffset)) {
            throw std::runtime_error(
                "GlobalDof scalar owner is absent from the exchanged payload.");
        }
        const double reference = allData[ownerOffset];
        if (!std::isfinite(reference)) {
            throw std::runtime_error(
                "GlobalDof scalar owner produced a non-finite value.");
        }

        for (const HaloInterfacePoint& point : group.points) {
            size_t offset = 0;
            if (!pointDataOffset(point.blockId,
                                 point.interiorIndex,
                                 offset)) {
                throw std::runtime_error(
                    "GlobalDof scalar replica is absent from the exchanged payload.");
            }
            allData[offset] = reference;
            localWriter(point.blockId, point.interiorIndex, reference);
        }
    }
}

static bool validInterfaceFluxFace(const Field& field,
                                   const HaloInterfaceFace& face) {
    const int ng = field.NG();
    const int nx = field.NX();
    const int ny = field.NY();
    const int nz = field.NZ();
    if (face.direction == 0) {
        return face.i >= ng - 1 && face.i < ng + nx &&
               face.j >= ng && face.j < ng + ny &&
               face.k >= ng && face.k < ng + nz;
    }
    if (face.direction == 1) {
        return face.i >= ng && face.i < ng + nx &&
               face.j >= ng - 1 && face.j < ng + ny &&
               face.k >= ng && face.k < ng + nz;
    }
    if (face.direction == 2) {
        return face.i >= ng && face.i < ng + nx &&
               face.j >= ng && face.j < ng + ny &&
               face.k >= ng - 1 && face.k < ng + nz;
    }
    return false;
}

static void ownerCopyInterfaceSyncGroups(
        const HaloExchangePlan& plan,
        int nVar,
        const std::function<bool(int, int, size_t&)>& pointDataOffset,
        std::vector<double>& allData,
        const std::function<void(int, int,
                                 const std::vector<double>&)>&
            localWriter,
        const std::function<std::string(int, int)>& describePoint = {},
        const std::function<bool(const HaloInterfaceSyncGroup&)>&
            participates = {}) {
    for (const HaloInterfaceSyncGroup& group : plan.interfaceSyncGroups) {
        // 单 Field MPI 只接收拓扑邻居的数据。不能让一个不拥有本 group
        // 副本的 rank 读取 allData 中未通信的零填充；它对该 GlobalDof
        // 没有写入职责，也无需执行 owner-to-copy。
        if (participates && !participates(group)) continue;
        if (group.points.empty() || group.canonicalOwner < 0 ||
            group.canonicalOwner >= (int)group.points.size()) {
            throw std::runtime_error(
                "GlobalDof state copy has no valid canonical owner.");
        }
        const HaloInterfacePoint& owner =
            group.points[(size_t)group.canonicalOwner];
        size_t ownerOffset = 0;
        if (!pointDataOffset(owner.blockId,
                             owner.interiorIndex,
                             ownerOffset)) {
            throw std::runtime_error(
                "GlobalDof state owner is absent from the exchanged payload.");
        }
        std::vector<double> reference((size_t)nVar, 0.0);
        for (int v = 0; v < nVar; ++v) {
            reference[(size_t)v] = allData[ownerOffset + (size_t)v];
            if (!std::isfinite(reference[(size_t)v])) {
                throw std::runtime_error(
                    "GlobalDof state owner produced a non-finite value.");
            }
        }
        if (nVar == 5) {
            const std::string context = describePoint
                ? std::string("GlobalDof canonical state at ")
                    + describePoint(owner.blockId, owner.interiorIndex)
                : std::string("GlobalDof canonical state");
            Numerics::requirePhysicalState(
                context.c_str(),
                reference[(size_t)RHO], reference[(size_t)RU],
                reference[(size_t)RV], reference[(size_t)RW],
                reference[(size_t)E]);
        }

        for (const HaloInterfacePoint& point : group.points) {
            size_t offset = 0;
            if (!pointDataOffset(point.blockId,
                                 point.interiorIndex,
                                 offset)) {
                throw std::runtime_error(
                    "GlobalDof state replica is absent from the exchanged payload.");
            }

            for (int v = 0; v < nVar; ++v) {
                allData[offset + (size_t)v] = reference[(size_t)v];
            }
            localWriter(point.blockId, point.interiorIndex, reference);
        }
    }
}

static const DonorBlockInfo* findDonorBlockInfo(
        const std::vector<DonorBlockInfo>& infos,
        int blockId) {
    for (const DonorBlockInfo& info : infos) {
        if (info.blockId == blockId) return &info;
    }
    return nullptr;
}

template <typename Reader>
static bool tensorInterpolatedValue(const HaloCellMapping& mapping,
                                    const DonorBlockInfo& donorInfo,
                                    int component,
                                    Reader&& readComponent,
                                    double& value) {
    value = 0.0;
    bool hasValue = false;

    for (int axis = 0; axis < 3; ++axis) {
        const int start = mapping.donorStencilStart[(size_t)axis];
        const int size = mapping.donorStencilSize[(size_t)axis];
        const int axisSize =
            axis == 0 ? donorInfo.nx : (axis == 1 ? donorInfo.ny : donorInfo.nz);
        if (size <= 0 || size > kMaxHaloInterpolationStencil ||
            start < 0 || start + size > axisSize) {
            return false;
        }
        for (int n = 0; n < size; ++n) {
            if (!std::isfinite(
                    mapping.donorStencilWeights[(size_t)axis][(size_t)n])) {
                return false;
            }
        }
    }

    for (int kk = 0; kk < mapping.donorStencilSize[2]; ++kk) {
        const int z = mapping.donorStencilStart[2] + kk;
        const double wz =
            mapping.donorStencilWeights[2][(size_t)kk];
        for (int jj = 0; jj < mapping.donorStencilSize[1]; ++jj) {
            const int y = mapping.donorStencilStart[1] + jj;
            const double wy =
                mapping.donorStencilWeights[1][(size_t)jj];
            for (int ii = 0; ii < mapping.donorStencilSize[0]; ++ii) {
                const int x = mapping.donorStencilStart[0] + ii;
                const double wx =
                    mapping.donorStencilWeights[0][(size_t)ii];
                const int interior =
                    (z * donorInfo.ny + y) * donorInfo.nx + x;
                double donorValue = 0.0;
                if (!readComponent(interior, component, donorValue)) {
                    return false;
                }
                const double weight = wx * wy * wz;
                if (!std::isfinite(weight) || !std::isfinite(donorValue)) {
                    return false;
                }
                value += weight * donorValue;
                hasValue = true;
            }
        }
    }
    return hasValue && std::isfinite(value);
}

} // namespace

void HaloExchange::exchange(Field& field) const {
    const HaloBlockPlan* blockPlan = localPlan();
    if (!blockPlan ||
        (blockPlan->cells.empty() && plan_->interfaceSyncGroups.empty())) {
        return;
    }

#if SF_USE_MPI
    if (!mpiEnabled_) return;

    // ── Step 1: 仅打包interior数据（与OpenCFD一致）──
    std::vector<double> sendBuffer = packInteriorField(field);
    int sendCount = (int)sendBuffer.size();

    // 只和拓扑相邻 rank 交换；计数来自静态 halo plan，不在每个 stage
    // 重新 Allgather。
    std::vector<int> counts = rankInteriorCounts(field.NVar());
    if (counts[(size_t)mpiRank_] != sendCount) {
        throw std::runtime_error(
            "Single-field halo pack differs from its static rank count; "
            "use the multi-block exchange overload for multiple local patches.");
    }

    std::vector<int> displacements((size_t)mpiSize_, 0);
    int totalCount = 0;
    for (int r = 0; r < mpiSize_; ++r) {
        displacements[(size_t)r] = totalCount;
        totalCount += counts[(size_t)r];
    }

    std::vector<double> allData((size_t)totalCount, 0.0);
    exchangeNeighbourPayload(
        sendBuffer, counts, displacements, 4100, allData);

    // 重合物理点不是ghost。若plan中显式给出等价类，则先在通信快照
    // 中同步成一个共同状态，再用该快照填充ghost和同步副本。
    ownerCopyInterfaceSyncGroups(
        *plan_,
        field.NVar(),
        [&](int blockId, int interior, size_t& offset) {
            return interiorDataOffset(interior,
                                      ownerRank(blockId),
                                      field.NVar(),
                                      displacements,
                                      counts,
                                      allData,
                                      offset);
        },
        allData,
        [&](int blockId, int interior,
            const std::vector<double>& avg) {
            if (blockId == localBlockId_) {
                writeInteriorPoint(field, interior, avg);
            }
        }, {},
        [&](const HaloInterfaceSyncGroup& group) {
            return std::any_of(
                group.points.begin(), group.points.end(),
                [&](const HaloInterfacePoint& point) {
                    return point.blockId == localBlockId_;
                });
        });

    // ── Step 3: 预提取各donor rank的interior buffer ──
    // 为快速查找，直接存储每个rank的buffer起始指针和大小
    struct RankBuf {
        const double* data = nullptr;
        int count = 0;
    };
    std::vector<RankBuf> rankBufs((size_t)mpiSize_);
    for (int r = 0; r < mpiSize_; ++r) {
        rankBufs[(size_t)r].data = allData.data() + displacements[(size_t)r];
        rankBufs[(size_t)r].count = counts[(size_t)r];
    }

    // ── Step 4: 按mapping填充ghost cell并同步重合物理点 ──
    for (const HaloCellMapping& mapping : blockPlan->cells) {
        int donorRank = ownerRank(mapping.donorBlock);
        if (donorRank < 0 || donorRank >= mpiSize_) continue;

        const double* donorBuf = rankBufs[(size_t)donorRank].data;
        int donorBufCount = rankBufs[(size_t)donorRank].count;
        if (!donorBuf || donorBufCount <= 0) continue;

        int i = mapping.ownerIJK[0];
        int j = mapping.ownerIJK[1];
        int k = mapping.ownerIJK[2];

        for (int v = 0; v < field.NVar(); ++v) {
            if (mapping.kind == HaloMappingKind::DirectCopy) {
                int iIdx = mapping.donorInteriorIndex;
                if (iIdx < 0) continue;
                size_t p = (size_t)iIdx * (size_t)field.NVar() + (size_t)v;
                if (p < (size_t)donorBufCount) {
                    field(i, j, k, v) = donorBuf[p];
                }
                continue;
            }

            double value = 0.0;
            const DonorBlockInfo* donorInfo =
                findDonorBlockInfo(blockPlan->donorBlockInfos,
                                   mapping.donorBlock);
            if (!donorInfo ||
                !tensorInterpolatedValue(
                    mapping,
                    *donorInfo,
                    v,
                    [&](int interior, int component, double& out) {
                        const size_t p =
                            (size_t)interior * (size_t)field.NVar()
                            + (size_t)component;
                        if (p >= (size_t)donorBufCount) return false;
                        out = donorBuf[p];
                        return true;
                    },
                    value)) {
                broadcast("Fatal: ",
                          "haloExchange tensor interpolation failed.");
                std::exit(1);
            }
            field(i, j, k, v) = value;
        }
    }
#else
    (void)field;
#endif
}

namespace {

bool alignedConformal(const PatchInterfaceTopology& edge) {
    return edge.kind == PatchBoundaryKind::CoupledConformal
        && edge.relation == InterfaceRelation::FaceToFace
        && edge.vectorComponentsAreGlobalCartesian
        && edge.ownerSide.axis == edge.neighbourSide.axis
        && edge.indexTransform.neighbourAxisForOwner == std::array<int,3>{0,1,2}
        && edge.indexTransform.orientation == std::array<int,3>{1,1,1};
}

// 只用全局拓扑检验层号。各块的外层容量可能不同，接口端点取不含外层的结构坐标。
void requireXYPlane(const HaloExchangePlan& plan, int plane) {
    if (plane < 0 || plan.blockInfos.empty() || plan.interfaces.empty()
        || plan.interpolatedMappedGhostCells != 0)
        throw std::runtime_error("Single-plane COPY requires a conformal xy partition and a real layer.");
    const int nz = plan.blockInfos.front().nz;
    for (const auto& block : plan.blockInfos)
        if (block.nz != nz || plane >= block.nz)
            throw std::runtime_error("Single-plane COPY requires the same interior z range on all blocks.");
    for (const auto& edge : plan.interfaces)
        if (!alignedConformal(edge) || edge.ownerSide.axis < 0 || edge.ownerSide.axis > 1
            || edge.ownerSide.begin[2] != edge.neighbourSide.begin[2]
            || edge.ownerSide.end[2] != edge.neighbourSide.end[2])
            throw std::runtime_error("Single-plane COPY requires aligned xy interfaces without z offset or rotation.");
}

// 在分区前的同一整数格网求交。棱角外层也只读原持有者，不经相邻分区转发。
// 单层请求仍只扩展 xy，整块请求按三个方向各自的源区起点换算。
template<class Add>
std::size_t addBoxStateLinks(const std::vector<MeshBlockField>& blocks,
                             int rank, int width, int xyPlane, const Add& add) {
    const auto& size = blocks.front().sourceSize;
    struct Extent {
        std::array<int,3> lower, upper; // 源区下标的半开区间，包含请求的域内外层。
    };
    std::vector<Extent> targets(blocks.size());
    for (std::size_t b = 0; b < blocks.size(); ++b) {
        const auto& block = blocks[b];
        const auto& f = block.field;
        const auto& p = block.sourceStart;
        const std::array<int,3> n{f.NX(), f.NY(), f.NZ()};
        if (block.sourceSize != size || width < 0 || width > f.NG())
            throw std::runtime_error("BoxState COPY needs one source size and sufficient halo on each block.");
        auto& target = targets[b];
        for (int d = 0; d < 3; ++d) {
            // 目标按全域编号与所有供给块求交，窄块无需独自覆盖 width 层。只准取源区域内的真实点。
            if (n[d] <= 0 || n[d] > size[d] || p[d] < 0 || p[d] > size[d]-n[d])
                throw std::runtime_error("BoxState COPY needs a nonempty block inside its source extent.");
            // 先按源域边界确定可扩展宽度，避免在全局坐标上越过 int 上限。
            const int end = p[d] + n[d];
            target.lower[d] = p[d] - std::min(p[d], width);
            target.upper[d] = end + std::min(size[d]-end, width);
        }
        if (xyPlane >= 0) {
            if (p[2] != 0 || n[2] != size[2] || xyPlane >= n[2])
                throw std::runtime_error("Single-plane BoxState COPY requires unsplit z and a real xyPlane.");
            target.lower[2] = xyPlane;
            target.upper[2] = xyPlane+1;
        }
    }

    auto connect = [&](int from, int to) {
        const auto& a = blocks[from].sourceStart;
        const auto& b = blocks[to].sourceStart;
        const auto& src = blocks[from].field;
        const auto& dst = blocks[to].field;
        const std::array<int,3> n{src.NX(), src.NY(), src.NZ()};
        const auto& target = targets[to];
        std::array<int,3> lo, hi;
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::max(a[d], target.lower[d]);
            hi[d] = std::min(a[d]+n[d], target.upper[d]);
            if (lo[d] >= hi[d]) return;
        }
        const int gs = src.NG(), gd = dst.NG();
        for (int z = lo[2]; z < hi[2]; ++z)
            for (int y = lo[1]; y < hi[1]; ++y)
                for (int x = lo[0]; x < hi[0]; ++x) {
                    const int i = x-a[0]+gs, j = y-a[1]+gs, k = z-a[2]+gs;
                    if (!src.isGlobalDofOwner(i,j,k)) continue;
                    const int u = x-b[0]+gd, v = y-b[1]+gd, w = z-b[2]+gd;
                    if (u >= gd && u < gd + dst.NX() && v >= gd && v < gd + dst.NY()
                        && w >= gd && w < gd + dst.NZ()
                        && (dst.isGlobalDofOwner(u,v,w)
                            || src.globalDofId(i,j,k) != dst.globalDofId(u,v,w)))
                        throw std::runtime_error("BoxState COPY found inconsistent shared point identities.");
                    add(from, src.getIdx(i,j,k), to, dst.getIdx(u,v,w));
                }
    };
    for (int peer = 0; peer < static_cast<int>(blocks.size()); ++peer) {
        if (peer == rank) continue;
        connect(rank, peer);
        connect(peer, rank);
    }

    // 每个域内目标恰有一个来源。扣除本块自己的持有点，剩余均须由其他持有者 COPY。
    const auto& t = targets[rank];
    const auto& f = blocks[rank].field;
    std::size_t expected = 1;
    for (int d = 0; d < 3; ++d) expected *= t.upper[d]-t.lower[d];
    const int g = f.NG();
    const int begin = xyPlane < 0 ? g : g+xyPlane;
    const int end = xyPlane < 0 ? g+f.NZ() : begin+1;
    for (int k = begin; k < end; ++k)
        for (int j = g; j < g + f.NY(); ++j)
            for (int i = g; i < g + f.NX(); ++i)
                if (f.isGlobalDofOwner(i,j,k)) --expected;
    return expected;
}

} // namespace

HaloExchange::StateCopyPlan HaloExchange::makeStateCopyPlan(
        const std::vector<MeshBlockField>& blocks, State::ExchangeKind kind, int boxDepth, int xyPlane) const {
    const bool box = kind == State::ExchangeKind::BoxState;
    if (!active() || size_ <= 1 || localBlockId_ != rank_
        || blocks.size() != static_cast<std::size_t>(size_)
        || blocks.front().sourceZoneId < 0 || plan_->interfaces.empty()
        || plan_->blockPlans.size() != blocks.size()
        || plan_->interpolatedMappedGhostCells != 0) return {};
    if (xyPlane != -1) {
        requireXYPlane(*plan_,xyPlane);
    } else {
        const int axis = plan_->interfaces.front().ownerSide.axis;
        if (axis < 0 || axis > 2) return {};
        for (const auto& edge : plan_->interfaces)
            if (!alignedConformal(edge) ||
                (box ? (edge.ownerSide.axis < 0 || edge.ownerSide.axis > 2) : edge.ownerSide.axis != axis))
                return {};
    }
    for (int b = 0; b < size_; ++b) {
        if (blocks[b].sourceZoneId != blocks.front().sourceZoneId
            || blocks[b].ownerRank != b || ownerRank(b) != b
            || plan_->blockPlans[b].blockId != b) return {};
    }

    // 发送方与接收方均从全局拓扑生成同一有序对 (源完整下标, 目标完整下标)。
    using Link = std::pair<int,int>;
    struct Neighbour { std::vector<Link> outgoing, incoming; };
    std::map<int, Neighbour> peers;
    auto add = [&](int from, int source, int to, int target) {
        if (from == rank_) peers[to].outgoing.emplace_back(source, target);
        if (to == rank_) peers[from].incoming.emplace_back(source, target);
    };
    std::size_t expected = 0;
    if (box) {
        expected = addBoxStateLinks(blocks, rank_, boxDepth, xyPlane, add);
    } else {
        auto interiorCell = [&](int block, int interior) {
            const auto& field = blocks.at(block).field;
            const int nx = field.NX(), ny = field.NY(), g = field.NG();
            if (interior < 0 || interior >= nx * ny * field.NZ())
                throw std::runtime_error("State COPY references an invalid interior point.");
            return field.getIdx(interior % nx + g, (interior / nx) % ny + g,
                                interior / (nx * ny) + g);
        };
        // 原标量交换先统一共享点，再从快照取 halo。若 halo 读取共享副本，
        // 两步间存在真实依赖，不能把它们合并为一次传输。
        std::set<std::pair<int,int>> replicas;
        for (const auto& group : plan_->interfaceSyncGroups) {
            if (group.points.size() != 2) return {};
            if (group.canonicalOwner < 0 || group.canonicalOwner > 1)
                throw std::runtime_error("State COPY requires a unique shared point owner.");
            const auto& owner = group.points[group.canonicalOwner];
            const auto& replica = group.points[1 - group.canonicalOwner];
            if (owner.blockId == replica.blockId || group.ownerRank != owner.blockId) return {};
            const int source = interiorCell(owner.blockId, owner.interiorIndex);
            const int target = interiorCell(replica.blockId, replica.interiorIndex);
            replicas.emplace(replica.blockId, target);
            add(owner.blockId, source, replica.blockId, target);
        }
        for (const auto& block : plan_->blockPlans) {
            for (const auto& mapping : block.cells) {
                if (mapping.kind != HaloMappingKind::DirectCopy
                    || mapping.ownerBlock != block.blockId
                    || mapping.ownerBlock == mapping.donorBlock) return {};
                const int source = interiorCell(mapping.donorBlock, mapping.donorInteriorIndex);
                if (replicas.count({mapping.donorBlock, source})) return {};
                const auto& field = blocks[mapping.ownerBlock].field;
                const auto& ijk = mapping.ownerIJK;
                if (source != mapping.donorIndex || ijk[0] < 0 || ijk[0] >= field.MX()
                    || ijk[1] < 0 || ijk[1] >= field.MY() || ijk[2] < 0 || ijk[2] >= field.MZ()
                    || field.getIdx(ijk[0], ijk[1], ijk[2]) != mapping.ownerIndex)
                    throw std::runtime_error("State COPY has inconsistent direct point indices.");
                add(mapping.donorBlock, source, mapping.ownerBlock, mapping.ownerIndex);
            }
        }
    }
    StateCopyPlan copy;
    copy.supported = true;
    copy.boxDepth = boxDepth;
    const auto& field = blocks[rank_].field;
    copy.shape = {field.NX(), field.NY(), field.NZ(), field.NG()};
    for (auto& [peer, links] : peers) {
        std::sort(links.outgoing.begin(), links.outgoing.end());
        std::sort(links.incoming.begin(), links.incoming.end());
        copy.slices.push_back({peer, copy.producers.size(), links.outgoing.size(),
                              copy.targets.size(), links.incoming.size()});
        for (const auto& link : links.outgoing) copy.producers.push_back(link.first);
        for (const auto& link : links.incoming) copy.targets.push_back(link.second);
    }
    if (xyPlane >= 0) {
        const State::WorkspaceLayout layer(field,xyPlane);
        const auto inside = [&](int cell) { return layer.contains(cell); };
        if (!std::all_of(copy.producers.begin(),copy.producers.end(),inside)
            || !std::all_of(copy.targets.begin(),copy.targets.end(),inside))
            throw std::runtime_error("BoxState COPY references a point outside the requested xyPlane.");
    }
    if (std::set<int>(copy.targets.begin(), copy.targets.end()).size() != copy.targets.size())
        throw std::runtime_error("State COPY found multiple producers for one target.");
    if (box && copy.targets.size() != expected)
        throw std::runtime_error("BoxState COPY does not cover every in-domain replica and halo point.");
    return copy;
}

int HaloExchange::registeredDepth(const State::DistributedFieldView& field) const {
    if (!active()) return field.haloDepth;
    using Kind=State::ExchangeKind;
    if (field.exchange==Kind::BoxState) {
        // 持久盒式视图没有逐次请求范围，一次传输覆盖完整计划。局部缩短会使两端计数不同。
        const int full=plan_->halo.box;
        return full>0 && field.haloDepth>=full ? full : -1;
    }
    if (field.exchange==Kind::State || field.exchange==Kind::Identifier)
        return std::min(field.haloDepth,plan_->halo.direct());
    return 0;
}

HaloExchange::StateCopyPlan& HaloExchange::stateCopyPlan(
        const std::vector<MeshBlockField>& blocks, const State::DistributedFieldView& view) const {
    const bool box = view.exchange == State::ExchangeKind::BoxState;
    if (!box && view.xyPlane != -1)
        throw std::runtime_error("Single-plane state COPY requires BoxState geometry.");
    // 深度来自同序请求。各块的存储容量可不同，不能用本地 NG 推断另一端的消息长度。
    int depth = 0;
    if (box) {
        if (!plan_ || plan_->halo.box <= 0 || view.boxDepth < 0 || view.boxDepth > plan_->halo.box)
            throw std::runtime_error("BoxState COPY depth exceeds the configured communication plan.");
        // 旧请求未指定深度时仍用完整计划。共享副本的实际外层数为 0，独立缓存。
        if (!view.sharedOnly) depth = view.boxDepth == 0 ? plan_->halo.box : view.boxDepth;
    }
    auto& copy = box ? boxCopies_[{depth,view.xyPlane}] : stateCopy_;
    if (!copy.compiled) {
        copy = makeStateCopyPlan(blocks, view.exchange, depth, view.xyPlane);
        copy.compiled = true;
    }
    if (box && (!copy.supported || (depth > 0 && copy.slices.empty())))
        throw std::runtime_error("BoxState COPY requires one conformal source zone with aligned partitions.");
    return copy;
}

bool HaloExchange::exchangeDirectState(
        const std::vector<MeshBlockField>& blocks,
        const State::DistributedFieldView& view) const {
    const bool box = view.exchange == State::ExchangeKind::BoxState;
    auto& copy = stateCopyPlan(blocks, view);
    if (!box) {
        // 自定义写入可能推进工作版本。当前读写器可被替换，不能把其资格缓存到拓扑计划。
        // -1 为损坏的标准数组，0 为原逐分量协议，1 才允许所有进程用 4114。
        std::int64_t local = 0;
        try {
            if (view.location == State::FieldLocation::Cell && view.workspaceAccess()) local = 1;
        } catch (const std::runtime_error&) {
            local = -1;
        }
        const auto choice = copy.supported ? backend_->allReduceMin(local) : local;
        if (choice < 0)
            throw std::runtime_error("State COPY found a changed workspace layout for " + view.name);
        if (!copy.supported || choice == 0) return false;
    }
    transferState(copy, blocks.at(rank_).field, &view, 1);
    return true;
}

void HaloExchange::exchangeBoxStateBatch(
        const std::vector<MeshBlockField>& blocks,
        const std::vector<State::DistributedFieldView>& fields) const {
    if (!active() || size_ <= 1) return;
    if (fields.size() < 2 || fields.front().exchange != State::ExchangeKind::BoxState)
        throw std::runtime_error("A rectangular state batch requires multiple BoxState workspaces.");
    auto& copy = stateCopyPlan(blocks, fields.front());
    transferState(copy, blocks.at(rank_).field, fields.data(), fields.size());
}

void HaloExchange::transferState(
        StateCopyPlan& copy, const Field& field,
        const State::DistributedFieldView* fields, std::size_t count) const {
    const int g = field.NG();
    const auto kind = fields[0].exchange;
    const bool box = kind == State::ExchangeKind::BoxState;
    if ((!box && kind != State::ExchangeKind::State)
        || copy.shape != std::array<int,4>{field.NX(), field.NY(), field.NZ(), g})
        throw std::runtime_error("State COPY layout changed. Reconfigure halo exchange.");

    // 单个矩形视图可直接借用 Field。批量 COPY 仍须能核实所有数组互不重叠。
    // 读写不匹配的标准数组不能当作另一种存储布局。
    const bool callbacks = box && count == 1 && !fields->workspaceAccess();
    if (callbacks) {
        fields->validate();
        if (fields->blockId != rank_ || fields->read.target<State::WorkspaceAccess>()
            || fields->write.target<State::WorkspaceAccess>())
            throw std::runtime_error("BoxState COPY needs a local callback pair or matching workspace accessors for " + fields->name);
    }

    // 每条记录按字段顺序串接各分量。计划不保存借用地址或回调。
    std::size_t width = 0;
    for (std::size_t i = 0; i < count; ++i) {
        const auto& view = fields[i];
        if (count > 1) view.validate();
        const auto* access = view.workspaceAccess();
        if ((!access && !callbacks) || view.geometry != &field || view.exchange != kind
            || view.location != State::FieldLocation::Cell || view.components <= 0
            || (box && (view.haloDepth < copy.boxDepth || view.sharedOnly != fields[0].sharedOnly
                        || view.boxDepth != fields[0].boxDepth
                        || view.xyPlane != fields[0].xyPlane))
            || (count > 1 && view.blockId != rank_))
            throw std::runtime_error("State COPY requires compatible local cell views with the same requested extent and xyPlane and sufficient capacity.");
        for (std::size_t j = 0; j < i; ++j)
            if (fields[j].name == view.name || fields[j].workspaceAccess()->values == access->values)
                throw std::runtime_error("BoxState batch field names and storage must be distinct.");
        if (width > static_cast<std::size_t>(std::numeric_limits<int>::max() - view.components))
            throw std::runtime_error("State COPY record exceeds the backend component range.");
        width += view.components;
    }
    if (copy.producers.size() > copy.send.max_size() / width
        || copy.targets.size() > copy.received.max_size() / width)
        throw std::runtime_error("State COPY payload exceeds local storage range.");
    copy.send.resize(copy.producers.size() * width);
    copy.received.resize(copy.targets.size() * width);

    std::size_t channel = 0;
    for (std::size_t i = 0; i < count; ++i) {
        const auto& view = fields[i];
        if (callbacks) {
            // 与全块数组一样先核对真实点。共享副本和外层只在收齐快照后写入。
            const auto read = [&](int cell, int c) {
                const double value = view.read(cell,c);
                if (!std::isfinite(value))
                    throw std::runtime_error("State COPY found a non-finite value in " + view.name);
                return value;
            };
            for (int c = 0; c < view.components; ++c, ++channel) {
                for (int k = g; k < g + field.NZ(); ++k)
                    for (int j = g; j < g + field.NY(); ++j)
                        for (int x = g; x < g + field.NX(); ++x)
                            read(field.getIdx(x,j,k), c);
                for (std::size_t n = 0; n < copy.producers.size(); ++n)
                    copy.send[n * width + channel] = read(copy.producers[n], c);
            }
            continue;
        }
        const auto& access = *view.workspaceAccess();
        const int first = access.layout.firstCell();
        // 全块数组仍检查全部真实点。单层数组只存本层，未映射的 ghost 仍不参与检查。
        const int begin = access.layout.singlePlane() ? g + view.xyPlane : g;
        const int end = access.layout.singlePlane() ? begin + 1 : g + field.NZ();
        for (int c = 0; c < view.components; ++c, ++channel) {
            const double* values = access.values->data() + static_cast<std::size_t>(c)*access.layout.stride;
            for (int k = begin; k < end; ++k)
                for (int j = g; j < g + field.NY(); ++j) {
                    const double* row = values + (field.getIdx(g,j,k)-first);
                    if (!std::all_of(row, row + field.NX(), [](double v){ return std::isfinite(v); }))
                        throw std::runtime_error("State COPY found a non-finite value in " + view.name);
                }
            for (std::size_t n = 0; n < copy.producers.size(); ++n)
                copy.send[n * width + channel] = values[copy.producers[n]-first];
        }
    }
    backend_->exchangeSlices(copy.send, copy.slices, static_cast<int>(width), box ? 4115 : 4114, copy.received);
    channel = 0;
    for (std::size_t i = 0; i < count; ++i) {
        const auto& view = fields[i];
        const auto unpack = [&](const auto& write) {
            for (std::size_t n = 0; n < copy.targets.size(); ++n) {
                const double value = copy.received[n * width + channel];
                if (!std::isfinite(value))
                    throw std::runtime_error("State COPY received a non-finite value in " + view.name);
                write(copy.targets[n], value);
            }
        };
        if (callbacks) {
            for (int c = 0; c < view.components; ++c, ++channel)
                unpack([&](int cell, double value) { view.write(cell,c,value); });
            continue;
        }
        const auto& access = *view.workspaceAccess();
        const int first = access.layout.firstCell();
        for (int c = 0; c < view.components; ++c, ++channel) {
            double* values = access.values->data() + static_cast<std::size_t>(c)*access.layout.stride;
            unpack([&](int cell, double value) { values[cell-first] = value; });
        }
    }
}

void HaloExchange::exchangeScalarValues(
        const Field& field,
        std::vector<double>& values) const {
    const HaloBlockPlan* blockPlan = localPlan();
    if (!blockPlan ||
        (blockPlan->cells.empty() && plan_->interfaceSyncGroups.empty())) {
        return;
    }

    requireScalarCompatible(field, values, "haloExchange scalar");

#if SF_USE_MPI
    if (!mpiEnabled_) return;

    std::vector<double> sendBuffer = packInteriorScalar(field, values);
    int sendCount = (int)sendBuffer.size();

    std::vector<int> counts = rankInteriorCounts(1);
    if (counts[(size_t)mpiRank_] != sendCount) {
        throw std::runtime_error(
            "Single-field scalar halo pack differs from its static rank "
            "count; use the multi-block scalar exchange overload.");
    }

    std::vector<int> displacements((size_t)mpiSize_, 0);
    int totalCount = 0;
    for (int r = 0; r < mpiSize_; ++r) {
        displacements[(size_t)r] = totalCount;
        totalCount += counts[(size_t)r];
    }

    std::vector<double> allData((size_t)totalCount, 0.0);
    exchangeNeighbourPayload(
        sendBuffer, counts, displacements, 4101, allData);

    ownerCopyScalarInterfaceSyncGroups(
        *plan_,
        [&](int blockId, int interior, size_t& offset) {
            return scalarInteriorDataOffset(interior,
                                            ownerRank(blockId),
                                            displacements,
                                            counts,
                                            allData,
                                            offset);
        },
        allData,
        [&](int blockId, int interior, double avg) {
            if (blockId == localBlockId_) {
                writeInteriorScalar(field, values, interior, avg);
            }
        },
        [&](const HaloInterfaceSyncGroup& group) {
            return std::any_of(
                group.points.begin(), group.points.end(),
                [&](const HaloInterfacePoint& point) {
                    return point.blockId == localBlockId_;
                });
        });

    struct RankBuf {
        const double* data = nullptr;
        int count = 0;
    };
    std::vector<RankBuf> rankBufs((size_t)mpiSize_);
    for (int r = 0; r < mpiSize_; ++r) {
        rankBufs[(size_t)r].data = allData.data() + displacements[(size_t)r];
        rankBufs[(size_t)r].count = counts[(size_t)r];
    }

    for (const HaloCellMapping& mapping : blockPlan->cells) {
        int donorRank = ownerRank(mapping.donorBlock);
        if (donorRank < 0 || donorRank >= mpiSize_) {
            broadcast("Fatal: ", "haloExchange scalar found invalid donor rank.");
            std::exit(1);
        }

        const double* donorBuf = rankBufs[(size_t)donorRank].data;
        int donorBufCount = rankBufs[(size_t)donorRank].count;
        if (!donorBuf || donorBufCount <= 0) {
            broadcast("Fatal: ", "haloExchange scalar found empty donor buffer.");
            std::exit(1);
        }

        int i = mapping.ownerIJK[0];
        int j = mapping.ownerIJK[1];
        int k = mapping.ownerIJK[2];

        double value = 0.0;
        if (mapping.kind == HaloMappingKind::DirectCopy) {
            int iIdx = mapping.donorInteriorIndex;
            if (iIdx < 0 || iIdx >= donorBufCount) {
                broadcast("Fatal: ",
                          "haloExchange scalar direct-copy donor index is invalid.");
                std::exit(1);
            }
            value = donorBuf[(size_t)iIdx];
        } else {
            const DonorBlockInfo* donorInfo =
                findDonorBlockInfo(blockPlan->donorBlockInfos,
                                   mapping.donorBlock);
            if (!donorInfo ||
                !tensorInterpolatedValue(
                    mapping,
                    *donorInfo,
                    0,
                    [&](int interior, int, double& out) {
                        if (interior < 0 || interior >= donorBufCount) {
                            return false;
                        }
                        out = donorBuf[(size_t)interior];
                        return true;
                    },
                    value)) {
                broadcast("Fatal: ",
                          "haloExchange scalar tensor interpolation failed.");
                std::exit(1);
            }
        }
        if (!std::isfinite(value)) {
            broadcast("Fatal: ",
                      "haloExchange scalar produced non-finite halo value.");
            std::exit(1);
        }
        values[(size_t)field.getIdx(i, j, k)] = value;
    }
#else
    (void)field;
    (void)values;
#endif
}

void HaloExchange::exchange(std::vector<MeshBlockField>& blocks) const {
    if (!plan_ || blocks.empty()) return;

#if SF_USE_MPI
    if (!mpiEnabled_) return;

    const int nBlocks = (int)blocks.size();
    if (nBlocks == 0) return;
    const int nVar = blocks.front().field.NVar();
    for (const MeshBlockField& block : blocks) {
        if (block.field.NVar() != nVar) {
            broadcast("Fatal: ", "all MPI blocks must use the same FluidStateModel.");
            std::exit(1);
        }
    }

    std::vector<int> blockDataCounts((size_t)nBlocks, 0);
    for (int b = 0; b < nBlocks; ++b) {
        if (b < (int)plan_->blockInfos.size()) {
            blockDataCounts[(size_t)b] =
                plan_->blockInfos[(size_t)b].interiorDataCount;
        } else {
            const Field& f = blocks[(size_t)b].field;
            blockDataCounts[(size_t)b] = f.NX() * f.NY() * f.NZ() * nVar;
        }
    }

    std::vector<int> counts((size_t)mpiSize_, 0);
    for (int b = 0; b < nBlocks; ++b) {
        int owner = ownerRank(b);
        if (owner < 0 || owner >= mpiSize_) continue;
        counts[(size_t)owner] += blockDataCounts[(size_t)b];
    }

    std::vector<int> displacements((size_t)mpiSize_, 0);
    int totalCount = 0;
    for (int r = 0; r < mpiSize_; ++r) {
        displacements[(size_t)r] = totalCount;
        totalCount += counts[(size_t)r];
    }

    std::vector<int> blockOffsets((size_t)nBlocks, -1);
    std::vector<int> rankCursor((size_t)mpiSize_, 0);
    for (int b = 0; b < nBlocks; ++b) {
        int owner = ownerRank(b);
        if (owner < 0 || owner >= mpiSize_) continue;
        blockOffsets[(size_t)b] =
            displacements[(size_t)owner] + rankCursor[(size_t)owner];
        rankCursor[(size_t)owner] += blockDataCounts[(size_t)b];
    }

    std::vector<double> sendBuffer;
    sendBuffer.reserve((size_t)counts[(size_t)mpiRank_]);
    for (int b = 0; b < nBlocks; ++b) {
        if (ownerRank(b) != mpiRank_) continue;
        std::vector<double> packed = packInteriorField(blocks[(size_t)b].field);
        sendBuffer.insert(sendBuffer.end(), packed.begin(), packed.end());
    }
    int sendCount = (int)sendBuffer.size();
    if (sendCount != counts[(size_t)mpiRank_]) {
        broadcast("Fatal: ",
                  "haloExchange pack count mismatch for rank "
                  + std::to_string(mpiRank_));
        return;
    }

    std::vector<double> allData((size_t)totalCount, 0.0);
    exchangeNeighbourPayload(
        sendBuffer, counts, displacements, 4102, allData);

    ownerCopyInterfaceSyncGroups(
        *plan_,
        nVar,
        [&](int blockId, int interior, size_t& offset) {
            if (blockId < 0 || blockId >= nBlocks || interior < 0) {
                return false;
            }
            const int blockOffset = blockOffsets[(size_t)blockId];
            const int blockCount = blockDataCounts[(size_t)blockId];
            if (blockOffset < 0 ||
                (size_t)interior * (size_t)nVar + (size_t)nVar
                    > (size_t)blockCount) {
                return false;
            }
            offset = (size_t)blockOffset + (size_t)interior * (size_t)nVar;
            return offset + (size_t)nVar <= allData.size();
        },
        allData,
        [&](int blockId, int interior,
            const std::vector<double>& avg) {
            if (ownerRank(blockId) == mpiRank_) {
                writeInteriorPoint(blocks[(size_t)blockId].field,
                                   interior,
                                   avg);
            }
        }, {},
        [&](const HaloInterfaceSyncGroup& group) {
            return std::any_of(
                group.points.begin(), group.points.end(),
                [&](const HaloInterfacePoint& point) {
                    return ownerRank(point.blockId) == mpiRank_;
                });
        });

    auto readValue = [&](int blockId, int interiorIndex, int v,
                         double& value) {
        if (blockId < 0 || blockId >= nBlocks) return false;
        if (interiorIndex < 0 || v < 0 || v >= nVar) return false;
        int blockOffset = blockOffsets[(size_t)blockId];
        if (blockOffset < 0) return false;
        size_t p = (size_t)blockOffset
                 + (size_t)interiorIndex * (size_t)nVar
                 + (size_t)v;
        if (p >= allData.size()) return false;
        value = allData[p];
        return true;
    };

    for (int b = 0; b < nBlocks; ++b) {
        if (ownerRank(b) != mpiRank_) continue;
        const HaloBlockPlan* plan = blockPlan(b);
        if (!plan || plan->cells.empty()) continue;

        Field& field = blocks[(size_t)b].field;
        for (const HaloCellMapping& mapping : plan->cells) {
            int i = mapping.ownerIJK[0];
            int j = mapping.ownerIJK[1];
            int k = mapping.ownerIJK[2];

            for (int v = 0; v < nVar; ++v) {
                if (mapping.kind == HaloMappingKind::DirectCopy) {
                    double value = 0.0;
                    if (readValue(mapping.donorBlock,
                                  mapping.donorInteriorIndex,
                                  v,
                                  value)) {
                        field(i, j, k, v) = value;
                    }
                    continue;
                }

                double value = 0.0;
                const DonorBlockInfo* donorInfo =
                    findDonorBlockInfo(plan_->blockInfos,
                                       mapping.donorBlock);
                if (!donorInfo ||
                    !tensorInterpolatedValue(
                        mapping,
                        *donorInfo,
                        v,
                        [&](int interior, int component, double& out) {
                            return readValue(mapping.donorBlock,
                                             interior,
                                             component,
                                             out);
                        },
                        value)) {
                    broadcast("Fatal: ",
                              "haloExchange tensor interpolation lookup failed.");
                    std::exit(1);
                }
                field(i, j, k, v) = value;
            }
        }
    }
#else
    (void)blocks;
#endif
}

void HaloExchange::exchangeScalarValues(
        const std::vector<ScalarBlockValues>& views) const {
    exchangeScalarBlockValues(views, true);
}

void HaloExchange::exchangeScalarIdentifiers(
        const std::vector<ScalarBlockValues>& views) const {
    // IBM flag、ghost layer 等离散 metadata 服从 Eulerian GlobalDof
    // ownership；禁止在重复点上各自产生后再平均或保留相互矛盾的副本。
    exchangeScalarBlockValues(views, true);
}

HaloExchange::IdentifierCopyPlan HaloExchange::makeIdentifierCopyPlan(
        const Field& geometry, int xyPlane) const {
    if (xyPlane != -1) requireXYPlane(*plan_,xyPlane);
    const State::WorkspaceLayout layout(geometry,xyPlane);
    IdentifierCopyPlan copy;
    copy.shape = {geometry.NX(), geometry.NY(), geometry.NZ(), geometry.NG()};
    std::vector<int> blockOf(size_, -1);
    for (const auto& info : plan_->blockInfos) {
        const int r = ownerRank(info.blockId);
        if (r < 0 || r >= size_ || blockOf[r] >= 0 || info.interiorPointCount <= 0
            || info.nx <= 0 || info.ny <= 0 || info.nz <= 0
            || info.interiorPointCount % info.nz != 0 || info.interiorPointCount / info.nz % info.ny != 0
            || info.interiorPointCount / info.nz / info.ny != info.nx)
            throw std::runtime_error("Integer identifier COPY requires one block per rank.");
        blockOf[r] = info.blockId;
        if (r == rank_ && (info.blockId != localBlockId_
            || copy.shape != std::array<int,4>{info.nx, info.ny, info.nz, info.ng}))
            throw std::runtime_error("Integer identifier COPY found inconsistent local geometry.");
    }
    if (std::find(blockOf.begin(), blockOf.end(), -1) != blockOf.end() || !localPlan())
        throw std::runtime_error("Integer identifier COPY has an incomplete block plan.");
    const auto counts = rankInteriorCounts(1);
    const auto rankFor = [&](int block) {
        const int r = ownerRank(block);
        if (r < 0 || r >= size_ || blockOf[r] != block)
            throw std::runtime_error("Integer identifier COPY references an invalid block.");
        return r;
    };

    // 同一进程只有一块。两端按真实持有点的 interiorIndex 排序，同一值到同一进程只发一次。
    // 保留目标原有次序，区间顺序只决定读哪一个快照槽，不改变共享点或外层的写回顺序。
    using Point = std::pair<int,int>; // 块号、仅真实点的平铺下标
    // 各进程的 nx、ny 可不同。未切分的 z 范围相同，每块的一层真实点数由该块计数确定。
    const auto layerOf = [&](const Point& point) {
        const int count = counts[rankFor(point.first)];
        if (point.second < 0 || point.second >= count)
            throw std::runtime_error("Single-plane identifier COPY references an invalid interior point.");
        return point.second / (count / geometry.NZ());
    };
    struct Peer {
        std::set<int> outgoing;
        std::map<int,std::size_t> incoming;
    };
    struct Target { int cell, rank, interior; };
    std::map<int,Peer> peers;
    std::vector<Target> targets;
    auto link = [&](const Point& source, int block, int cell) {
        const int from = rankFor(source.first), to = rankFor(block);
        if (source.second < 0 || source.second >= counts[from])
            throw std::runtime_error("Integer identifier COPY has an invalid source point.");
        if (from == rank_ && to != rank_) peers[to].outgoing.insert(source.second);
        if (to != rank_) return;
        if (!layout.contains(cell))
            throw std::runtime_error("Integer identifier COPY has an invalid target point.");
        peers[from].incoming.emplace(source.second, 0);
        targets.push_back({cell, from, source.second});
    };
    std::map<Point,Point> canonical;
    const int nx = geometry.NX(), ny = geometry.NY(), g = geometry.NG();
    const auto fullIndex = [&](int p) {
        const int cell = geometry.getIdx(p % nx + g, p / nx % ny + g, p / (nx * ny) + g);
        if (!layout.contains(cell))
            throw std::runtime_error("Integer identifier COPY references a point outside the stored layer.");
        return cell;
    };
    for (const auto& group : plan_->interfaceSyncGroups) {
        if (group.canonicalOwner < 0 || group.canonicalOwner >= static_cast<int>(group.points.size()))
            throw std::runtime_error("Integer identifier COPY has no canonical owner.");
        const auto& owner = group.points[group.canonicalOwner];
        const Point source{owner.blockId, owner.interiorIndex};
        if (xyPlane >= 0) {
            const int z = layerOf(source);
            for (const auto& point : group.points)
                if (layerOf({point.blockId,point.interiorIndex}) != z)
                    throw std::runtime_error("Single-plane identifier COPY requires all replicas in the same layer.");
            if (z != xyPlane) continue;
        }
        for (const auto& point : group.points) {
            const int b = point.blockId, p = point.interiorIndex;
            if (p < 0 || p >= counts[rankFor(b)]
                || !canonical.emplace(Point{b,p}, source).second)
                throw std::runtime_error("Integer identifier COPY found an invalid or repeated shared point.");
            if (Point{b,p} == source) continue;
            const int cell = b == localBlockId_ ? fullIndex(p) : -1;
            link(source, b, cell);
        }
    }
    for (const auto& block : plan_->blockPlans) {
        for (const auto& mapping : block.cells) {
            if (mapping.kind != HaloMappingKind::DirectCopy || mapping.ownerBlock != block.blockId)
                throw std::runtime_error("Integer identifier COPY requires direct block mappings.");
            // 最外层可能落在几何供给块另一侧的共享副本上。不能从该副本的旧快照转发。
            const Point donor{mapping.donorBlock, mapping.donorInteriorIndex};
            if (xyPlane >= 0) {
                const int z = layerOf(donor);
                // 每个目标块核对自身绝对格号。双方均按供给点筛选，不能由各自本地的 NG 推测远端格号。
                if (block.blockId == localBlockId_) {
                    const auto& ijk = mapping.ownerIJK;
                    if (ijk[0] < 0 || ijk[0] >= geometry.MX() || ijk[1] < 0 || ijk[1] >= geometry.MY()
                        || ijk[2] != g+z || geometry.getIdx(ijk[0],ijk[1],ijk[2]) != mapping.ownerIndex)
                        throw std::runtime_error("Single-plane identifier COPY needs matching z and valid target indices.");
                }
                if (z != xyPlane) continue;
            }
            const auto it = canonical.find(donor);
            link(it == canonical.end() ? donor : it->second, block.blockId, mapping.ownerIndex);
        }
    }
    std::size_t received = 0;
    for (auto& [rank, peer] : peers) {
        if (rank == rank_) {
            // 同进程供给点也必须在覆写任何目标之前取值，不依赖遍历顺序或相邻映射的方向。
            for (auto& [p, record] : peer.incoming) {
                record = copy.localFrom.size();
                copy.localFrom.push_back(fullIndex(p));
            }
            continue;
        }
        copy.slices.push_back({rank, copy.sendFrom.size(), peer.outgoing.size(),
                               received, peer.incoming.size()});
        for (int p : peer.outgoing) copy.sendFrom.push_back(fullIndex(p));
        for (auto& entry : peer.incoming) entry.second = received++;
    }
    if (copy.slices.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()) / 2)
        throw std::runtime_error("Integer identifier COPY exceeds the MPI request range.");
    copy.targets.reserve(targets.size());
    for (const auto& t : targets)
        copy.targets.push_back({t.cell, peers.at(t.rank).incoming.at(t.interior), t.rank == rank_});
    copy.send.resize(copy.sendFrom.size());
    copy.received.resize(received);
    copy.local.resize(copy.localFrom.size());
    copy.compiled = true;
    return copy;
}

void HaloExchange::exchangeIdentifiers(
        const Field& geometry, int blockId,
        std::vector<std::int64_t>& values, int xyPlane) const {
    if (!plan_ || !backend_ || !backend_->active()) return;
#if SF_USE_MPI
    // 布局和缓冲可复用，编号和活动掩码随装配过程改变，每次必须在写回前取得新快照。
    IdentifierCopyPlan* selected = nullptr;
    int first = 0;
    std::string localError;
    try {
        const State::WorkspaceLayout layout(geometry,xyPlane);
        first = layout.firstCell();
        if (blockId != localBlockId_ || values.size() != static_cast<std::size_t>(layout.stride))
            throw std::runtime_error("Integer identifier COPY received inconsistent local size or block ID.");
        selected = &identifierCopies_[xyPlane];
        if (!selected->compiled) *selected = makeIdentifierCopyPlan(geometry,xyPlane);
        if (selected->shape != std::array<int,4>{geometry.NX(), geometry.NY(), geometry.NZ(), geometry.NG()})
            throw std::runtime_error("Integer identifier COPY shape changed. Reconfigure halo exchange.");
    } catch (const std::exception& error) {
        localError = error.what();
    }
    if (!backend_->allRanksAgree(localError.empty()))
        throw std::runtime_error(localError.empty()
            ? "Integer identifier COPY preparation failed on another rank." : localError);

    auto& copy = *selected;
    for (std::size_t i = 0; i < copy.sendFrom.size(); ++i) copy.send[i] = values[copy.sendFrom[i]-first];
    for (std::size_t i = 0; i < copy.localFrom.size(); ++i) copy.local[i] = values[copy.localFrom[i]-first];
    backend_->exchangeSlices(copy.send, copy.slices, 1, 4113, copy.received);
    for (const auto& target : copy.targets) {
        const auto& snapshot = target.local ? copy.local : copy.received;
        values[target.cell-first] = snapshot[target.record];
    }
#else
    (void)geometry;
    (void)blockId;
    (void)values;
    (void)xyPlane;
#endif
}

void HaloExchange::exchangeScalarBlockValues(
        const std::vector<ScalarBlockValues>& views,
        bool synchronizeSharedPoints) const {
    if (!plan_) return;

#if SF_USE_MPI
    if (!mpiEnabled_) return;

    // Every participating rank checks its own views before peer payloads are
    // exchanged. A rank-local failure must become a collective failure here.
    std::string localError;
    std::set<int> seenBlocks;
    for (const ScalarBlockValues& view:views) {
        if (view.blockId<0 || !view.field || !view.values) {
            localError="scalar block view is incomplete";
            break;
        }
        if (!seenBlocks.insert(view.blockId).second) {
            localError="scalar received duplicate block view";
            break;
        }
        if ((int)view.values->size()!=view.field->TotalSize()) {
            localError="scalar component count does not match Field::TotalSize";
            break;
        }
        if (std::any_of(view.values->begin(),view.values->end(),
                [](double value) { return !std::isfinite(value); })) {
            localError="scalar values contain a non-finite value";
            break;
        }
    }
    const bool allValid=backend_->allRanksAgree(localError.empty());
    if (!allValid) {
        throw std::runtime_error("haloExchange scalar preflight on rank "
            +std::to_string(mpiRank_)+": "
            +(localError.empty() ? "peer rank rejected its scalar view" : localError));
    }
    const bool allEmpty=backend_->allRanksAgree(views.empty());
    if (allEmpty) return;
    if (views.empty()) throw std::runtime_error(
        "haloExchange scalar preflight on rank "+std::to_string(mpiRank_)
        +": missing local scalar views while peers are exchanging");

    int nBlocks = 0;
    for (const ScalarBlockValues& view : views) {
        requireScalarCompatible(*view.field, *view.values,
                                "haloExchange scalar block");
        nBlocks = std::max(nBlocks, view.blockId + 1);
    }
    if (nBlocks == 0) return;

    std::vector<const ScalarBlockValues*> byBlock((size_t)nBlocks, nullptr);
    for (const ScalarBlockValues& view : views) {
        byBlock[(size_t)view.blockId] = &view;
    }

    std::vector<int> blockDataCounts((size_t)nBlocks, 0);
    for (int b = 0; b < nBlocks; ++b) {
        if (b < (int)plan_->blockInfos.size()) {
            blockDataCounts[(size_t)b] =
                plan_->blockInfos[(size_t)b].interiorPointCount;
        } else if (byBlock[(size_t)b]) {
            const Field& f = *byBlock[(size_t)b]->field;
            blockDataCounts[(size_t)b] = f.NX() * f.NY() * f.NZ();
        }
    }

    std::vector<int> counts((size_t)mpiSize_, 0);
    for (int b = 0; b < nBlocks; ++b) {
        int owner = ownerRank(b);
        if (owner < 0 || owner >= mpiSize_) continue;
        counts[(size_t)owner] += blockDataCounts[(size_t)b];
    }

    std::vector<int> displacements((size_t)mpiSize_, 0);
    int totalCount = 0;
    for (int r = 0; r < mpiSize_; ++r) {
        displacements[(size_t)r] = totalCount;
        totalCount += counts[(size_t)r];
    }

    std::vector<int> blockOffsets((size_t)nBlocks, -1);
    std::vector<int> rankCursor((size_t)mpiSize_, 0);
    for (int b = 0; b < nBlocks; ++b) {
        int owner = ownerRank(b);
        if (owner < 0 || owner >= mpiSize_) continue;
        blockOffsets[(size_t)b] =
            displacements[(size_t)owner] + rankCursor[(size_t)owner];
        rankCursor[(size_t)owner] += blockDataCounts[(size_t)b];
    }

    std::vector<double> sendBuffer;
    sendBuffer.reserve((size_t)counts[(size_t)mpiRank_]);
    for (int b = 0; b < nBlocks; ++b) {
        if (ownerRank(b) != mpiRank_) continue;
        const ScalarBlockValues* view = byBlock[(size_t)b];
        if (!view) throw std::runtime_error(
            "haloExchange scalar missing local owner block view on rank "
            +std::to_string(mpiRank_));
        std::vector<double> packed =
            packInteriorScalar(*view->field, *view->values);
        sendBuffer.insert(sendBuffer.end(), packed.begin(), packed.end());
    }
    int sendCount = (int)sendBuffer.size();
    if (sendCount != counts[(size_t)mpiRank_]) {
        throw std::runtime_error(
            "haloExchange scalar pack count mismatch for rank "
            +std::to_string(mpiRank_));
    }

    std::vector<double> allData((size_t)totalCount, 0.0);
    exchangeNeighbourPayload(
        sendBuffer, counts, displacements, 4103, allData);

    if (synchronizeSharedPoints) ownerCopyScalarInterfaceSyncGroups(
        *plan_,
        [&](int blockId, int interior, size_t& offset) {
            if (blockId < 0 || blockId >= nBlocks || interior < 0) {
                return false;
            }
            const int blockOffset = blockOffsets[(size_t)blockId];
            const int blockCount = blockDataCounts[(size_t)blockId];
            if (blockOffset < 0 || interior >= blockCount) return false;
            offset = (size_t)blockOffset + (size_t)interior;
            return offset < allData.size();
        },
        allData,
        [&](int blockId, int interior, double avg) {
            if (ownerRank(blockId) != mpiRank_) return;
            const ScalarBlockValues* view = byBlock[(size_t)blockId];
            if (!view) return;
            writeInteriorScalar(*view->field, *view->values, interior, avg);
        },
        [&](const HaloInterfaceSyncGroup& group) {
            return std::any_of(
                group.points.begin(), group.points.end(),
                [&](const HaloInterfacePoint& point) {
                    return ownerRank(point.blockId) == mpiRank_;
                });
        });

    auto readValue = [&](int blockId, int interiorIndex, double& value) {
        if (blockId < 0 || blockId >= nBlocks || interiorIndex < 0) {
            return false;
        }
        int blockOffset = blockOffsets[(size_t)blockId];
        int blockCount = blockDataCounts[(size_t)blockId];
        if (blockOffset < 0 || interiorIndex >= blockCount) return false;
        size_t p = (size_t)blockOffset + (size_t)interiorIndex;
        if (p >= allData.size()) return false;
        value = allData[p];
        return true;
    };

    for (int b = 0; b < nBlocks; ++b) {
        if (ownerRank(b) != mpiRank_) continue;
        const ScalarBlockValues* view = byBlock[(size_t)b];
        if (!view) continue;
        const HaloBlockPlan* plan = blockPlan(b);
        if (!plan || plan->cells.empty()) continue;

        const Field& field = *view->field;
        std::vector<double>& values = *view->values;
        for (const HaloCellMapping& mapping : plan->cells) {
            int i = mapping.ownerIJK[0];
            int j = mapping.ownerIJK[1];
            int k = mapping.ownerIJK[2];

            double value = 0.0;
            if (mapping.kind == HaloMappingKind::DirectCopy) {
                if (!readValue(mapping.donorBlock,
                               mapping.donorInteriorIndex,
                               value)) {
                    broadcast("Fatal: ",
                              "haloExchange scalar direct-copy donor lookup failed.");
                    std::exit(1);
                }
            } else {
                const DonorBlockInfo* donorInfo =
                    findDonorBlockInfo(plan_->blockInfos,
                                       mapping.donorBlock);
                if (!donorInfo ||
                    !tensorInterpolatedValue(
                        mapping,
                        *donorInfo,
                        0,
                        [&](int interior, int, double& out) {
                            return readValue(mapping.donorBlock,
                                             interior,
                                             out);
                        },
                        value)) {
                    broadcast("Fatal: ",
                              "haloExchange scalar tensor interpolation lookup failed.");
                    std::exit(1);
                }
            }
            if (!std::isfinite(value)) {
                broadcast("Fatal: ",
                          "haloExchange scalar produced non-finite multi-block value.");
                std::exit(1);
            }
            values[(size_t)field.getIdx(i, j, k)] = value;
        }
    }
#else
    (void)views;
    (void)synchronizeSharedPoints;
#endif
}

namespace {

std::size_t faceViewIndex(const std::vector<State::DistributedFieldView*>& fields, int block) {
    std::size_t index = fields.size();
    for (std::size_t n = 0; n < fields.size(); ++n) {
        if (!fields[n] || fields[n]->blockId != block) continue;
        if (index != fields.size())
            throw std::runtime_error("Duplicate canonical face workspace for block " + std::to_string(block));
        index = n;
    }
    if (index == fields.size())
        throw std::runtime_error("Missing canonical face workspace for block " + std::to_string(block));
    return index;
}

std::array<int,4> faceBlockShape(const Field& field) {
    return {field.NX(), field.NY(), field.NZ(), field.NG()};
}

} // namespace

HaloExchange::FaceCopyPlan HaloExchange::makeFaceCopyPlan(
        const std::vector<State::DistributedFieldView*>& fields) const {
    FaceCopyPlan copy;
    const auto& groups = plan_->interfaceFluxSyncGroups;
    if (rank_ < 0 || rank_ >= size_ || groups.size() > std::numeric_limits<int>::max())
        throw std::runtime_error("Canonical face layout exceeds the backend rank or payload range.");
    copy.counts.resize(size_);
    for (const auto& group : groups) {
        if (group.canonicalOwner < 0 || std::size_t(group.canonicalOwner) >= group.faces.size())
            throw std::runtime_error("Canonical face group has no valid owner.");
        for (const auto& face : group.faces) {
            const int rank = ownerRank(face.blockId);
            if (rank < 0 || rank >= size_ || face.direction < 0 || face.direction > 2
                || !std::isfinite(face.orientation) || std::abs(std::abs(face.orientation) - 1.0) > 1.0e-12)
                throw std::runtime_error("Invalid canonical face rank, direction or orientation.");
        }
        ++copy.counts[ownerRank(group.faces[group.canonicalOwner].blockId)];
    }
    int total = 0;
    for (int count : copy.counts) {
        copy.displacements.push_back(total);
        total += count;
    }
    copy.send.resize(copy.counts[rank_]);
    copy.received.resize(total);
    copy.producers.reserve(copy.send.size());

    // 每个进程都按同一组序推进偏移，但只缓存本地需要读写的面。
    auto next = copy.displacements;
    for (const auto& group : groups) {
        const auto& owner = group.faces[group.canonicalOwner];
        const int offset = next[ownerRank(owner.blockId)]++;
        for (const auto& face : group.faces) {
            if (ownerRank(face.blockId) != rank_) continue;
            std::size_t block = 0;
            while (block < copy.blocks.size() && copy.blocks[block].id != face.blockId) ++block;
            if (block == copy.blocks.size()) {
                const auto view = faceViewIndex(fields, face.blockId);
                copy.blocks.push_back({face.blockId, faceBlockShape(*fields[view]->geometry), view});
            }
            const Field& field = *fields[copy.blocks[block].view]->geometry;
            if (!validInterfaceFluxFace(field, face) || face.i < 0 || face.j < 0 || face.k < 0)
                throw std::runtime_error("Canonical face index lies outside its block.");
            if (&face == &owner) copy.producers.push_back(copy.replicas.size());
            copy.replicas.push_back({block, field.getIdx(face.i, face.j, face.k),
                                     face.direction, offset, face.orientation});
        }
    }
    if (copy.producers.size() != copy.send.size())
        throw std::runtime_error("Canonical face producer count differs from the rank payload.");
    return copy;
}

void HaloExchange::synchronizeCanonicalFaceFlux(
        const std::vector<State::DistributedFieldView*>& fields) const {
#if SF_USE_MPI
    if (!mpiEnabled_ || !plan_ || plan_->interfaceFluxSyncGroups.empty()) return;
    if (fields.empty() || !fields.front())
        throw std::runtime_error("Canonical face COPY requires a workspace.");
    const auto kind = fields.front()->exchange;
    const bool oriented = kind == State::ExchangeKind::CanonicalFaceFlux;
    if (!oriented && kind != State::ExchangeKind::CanonicalFaceCoefficient)
        throw std::runtime_error("Canonical face COPY requires flux or coefficient semantics.");
    for (const auto* view : fields) {
        if (!view || view->components != 3 || view->exchange != kind
            || view->faceAxis != fields.front()->faceAxis || view->xyPlane != fields.front()->xyPlane)
            throw std::runtime_error("Canonical face COPY needs matching three-direction workspaces, axis and xyPlane.");
        view->validate();
    }
    if (soleFaceBlock_ >= 0) {
        // 单字段可能来自单个本地视图，也可能来自一个字段的多块列表。
        // 两种表示使用相同的单列记录，只有自定义读写保留回调。
        transferFaces(fields[faceViewIndex(fields, soleFaceBlock_)], 1);
        return;
    }
    if (fields.front()->faceAxis != -1 || fields.front()->xyPlane != -1)
        throw std::runtime_error("Axis- or plane-restricted canonical face COPY requires one block per rank.");
    auto& copy = faceCopy_;
    if (copy.counts.empty()) {
        copy = makeFaceCopyPlan(fields);
    } else {
        for (auto& block : copy.blocks) {
            block.view = faceViewIndex(fields, block.id);
            if (block.shape != faceBlockShape(*fields[block.view]->geometry))
                throw std::runtime_error("Canonical face block shape changed. Reconfigure halo exchange.");
        }
    }

    // 通量先转为规范方向，写回时再转为本地方向。压差也随方向反转，故响应系数原值传送。
    for (std::size_t n = 0; n < copy.producers.size(); ++n) {
        const auto& face = copy.replicas[copy.producers[n]];
        const auto& view = *fields[copy.blocks[face.block].view];
        const double value = view.read(face.cell, face.direction);
        copy.send[n] = oriented ? Numerics::CanonicalFace::orient(value, face.orientation) : value;
        if (!std::isfinite(copy.send[n]))
            throw std::runtime_error("Canonical face owner produced a non-finite value.");
    }
    // 没有持有面的进程仍须接收邻居数据，并与其零长度接收配对。
    exchangeNeighbourPayload(copy.send, copy.counts, copy.displacements, 4104, copy.received);
    for (const auto& face : copy.replicas) {
        const double value = copy.received[face.offset];
        const double local = oriented ? Numerics::CanonicalFace::orient(value, face.orientation) : value;
        if (!std::isfinite(local))
            throw std::runtime_error("Canonical face COPY received a non-finite value.");
        fields[copy.blocks[face.block].view]->write(face.cell, face.direction, local);
    }
#else
    (void)fields;
#endif
}

HaloExchange::FaceBatchPlan HaloExchange::makeFaceBatchPlan(const Field& field, int axis, int xyPlane) const {
    if (soleFaceBlock_ < 0)
        throw std::runtime_error("Canonical face batch requires one owned block per rank.");
    if (xyPlane != -1) requireXYPlane(*plan_,xyPlane);
    FaceBatchPlan copy;
    const auto& info = plan_->blockInfos[soleFaceBlock_];
    copy.shape = {info.nx,info.ny,info.nz,info.ng};
    if (copy.shape != faceBlockShape(field))
        throw std::runtime_error("Canonical face batch geometry differs from the communication plan.");
    const auto localFace = [&](const HaloInterfaceFace& face) {
        if (face.blockId != soleFaceBlock_ || !validInterfaceFluxFace(field,face)
            || face.i < 0 || face.j < 0 || face.k < 0
            || (xyPlane >= 0 && (face.direction == 2 || face.k != field.NG()+xyPlane)))
            throw std::runtime_error("Canonical face batch references an invalid local face.");
        return FaceBatchPlan::Face{field.getIdx(face.i,face.j,face.k),face.direction,face.orientation};
    };

    struct Peer {
        std::vector<std::size_t> outgoing;
        std::vector<std::size_t> incoming;
        std::size_t records = 0;
    };
    std::map<int,Peer> peers;
    // 双方按同一个全局组序过滤出各自的 (发送进程, 接收进程) 子序列。
    // 因此不需逐步交换全局面号，四块交点也只由规范持有者向真正需要的进程发送。
    for (const auto& group : plan_->interfaceFluxSyncGroups) {
        if (group.canonicalOwner < 0 || static_cast<std::size_t>(group.canonicalOwner) >= group.faces.size())
            throw std::runtime_error("Canonical face batch has no valid owner.");
        const auto& owner = group.faces[group.canonicalOwner];
        if (axis >= 0 || xyPlane >= 0) {
            // 全局面组的成员必须同时属于所选逻辑轴。轴置换需要另行定义跨块的分向次序。
            if (owner.direction < 0 || owner.direction > 2 ||
                std::any_of(group.faces.begin(),group.faces.end(),[&](const auto& f) {
                    return f.direction != owner.direction;
                }))
                throw std::runtime_error("Restricted face COPY requires matching logical axes on all shared faces.");
            // 先按全局组核对每份副本，再决定是否保留。不能只用本块的 k 或 NG 筛选。
            if (xyPlane >= 0) {
                const auto layer = [&](const HaloInterfaceFace& f) {
                    if (f.blockId < 0 || f.blockId >= size_)
                        throw std::runtime_error("Single-plane face COPY references an invalid block.");
                    const auto& block = plan_->blockInfos[f.blockId];
                    if (f.k < block.ng - (f.direction == 2 ? 1 : 0) || f.k >= block.ng + block.nz)
                        throw std::runtime_error("Single-plane face COPY references an invalid z index.");
                    return f.k - block.ng;
                };
                const int z = layer(owner);
                for (const auto& face : group.faces)
                    if (layer(face) != z)
                        throw std::runtime_error("Single-plane face COPY requires all replicas to be in the same layer.");
                if (owner.direction == 2 || z != xyPlane) continue;
            }
            if (axis >= 0 && owner.direction != axis) continue;
        }
        const int source = ownerRank(owner.blockId);
        const auto ownerIndex = copy.owners.size();
        if (source == rank_) copy.owners.push_back(localFace(owner));
        bool receiving = false;
        for (const auto& face : group.faces) {
            if (face.blockId < 0 || face.blockId >= size_ || face.direction < 0 || face.direction > 2
                || !std::isfinite(face.orientation) || std::abs(std::abs(face.orientation)-1.) > 1.e-12)
                throw std::runtime_error("Invalid block, direction or orientation in a canonical face batch.");
            const int destination = ownerRank(face.blockId);
            if (source == rank_) {
                if (destination == rank_) {
                    copy.targets.push_back({localFace(face),ownerIndex,false});
                } else {
                    auto& outgoing = peers[destination].outgoing;
                    if (outgoing.empty() || outgoing.back() != ownerIndex) outgoing.push_back(ownerIndex);
                }
            } else if (destination == rank_) {
                auto& peer = peers[source];
                if (!receiving) { ++peer.records; receiving = true; }
                peer.incoming.push_back(copy.targets.size());
                copy.targets.push_back({localFace(face),peer.records-1,true});
            }
        }
    }
    for (const auto& [peer,links] : peers) {
        copy.slices.push_back({peer,copy.sendFrom.size(),links.outgoing.size(),
                               copy.receiveCount,links.records});
        copy.sendFrom.insert(copy.sendFrom.end(),links.outgoing.begin(),links.outgoing.end());
        for (const auto target : links.incoming)
            copy.targets[target].record += copy.receiveCount;
        copy.receiveCount += links.records;
    }
    copy.compiled = true;
    return copy;
}

void HaloExchange::synchronizeCanonicalFaceBatch(
        const std::vector<State::DistributedFieldView>& fields) const {
    if (!active() || plan_->interfaceFluxSyncGroups.empty()) return;
    if (fields.size() < 2 || fields.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("Invalid number of fields in a canonical face batch.");
    transferFaces(fields.data(),fields.size());
}

void HaloExchange::transferFaces(
        const State::DistributedFieldView* fields, std::size_t width) const {
    // 单字段原本允许任意访问器，保持读写语义和调用次序。多字段须为相互独立的
    // 标准工作数组。访问器只决定本地取值方式，不决定消息标签、邻居或记录宽度。
    struct Channel {
        double* data;
        int stride, first;
        bool oriented;
        std::size_t slot(const FaceBatchPlan::Face& face) const {
            return static_cast<std::size_t>(face.direction)*stride + (face.cell-first);
        }
    };
    Channel single{};
    std::vector<Channel> batch(width > 1 ? width : 0);
    Channel* channels = width == 1 ? &single : batch.data();
    for (std::size_t c = 0; c < width; ++c) {
        const auto& view = fields[c];
        const bool oriented = view.exchange == State::ExchangeKind::CanonicalFaceFlux;
        if (width > 1) view.validate();
        const auto* access = view.workspaceAccess();
        if (width == 1 && !access) {
            channels[c] = {nullptr,0,0,oriented};
            continue;
        }
        if (!access || view.blockId != soleFaceBlock_ || view.geometry != fields[0].geometry
            || view.components != 3 || view.location != State::FieldLocation::Face
            || view.faceAxis != fields[0].faceAxis || view.xyPlane != fields[0].xyPlane
            || (!oriented && view.exchange != State::ExchangeKind::CanonicalFaceCoefficient))
            throw std::runtime_error("Canonical face batch needs local flux or coefficient workspaces with the same axis and xyPlane.");
        double* data = access->values->data();
        for (std::size_t j = 0; j < c; ++j)
            if (fields[j].name == view.name || channels[j].data == data)
                throw std::runtime_error("Canonical face batch field names and storage must be distinct.");
        channels[c] = {data,access->layout.stride,access->layout.firstCell(),oriented};
    }
    const auto& mesh = *fields[0].geometry;
    const int axis = fields[0].faceAxis;
    const int plane = fields[0].xyPlane;
    auto& copy = faceBatches_[{axis,plane}];
    if (!copy.compiled) copy = makeFaceBatchPlan(mesh,axis,plane);
    if (copy.shape != faceBlockShape(mesh))
        throw std::runtime_error("Canonical face batch shape changed. Reconfigure halo exchange.");
    if (copy.owners.size() > copy.canonical.max_size()/width
        || copy.sendFrom.size() > copy.send.max_size()/width
        || copy.receiveCount > copy.received.max_size()/width)
        throw std::runtime_error("Canonical face batch exceeds local storage range.");
    copy.canonical.resize(copy.owners.size()*width);
    copy.send.resize(copy.sendFrom.size()*width);
    copy.received.resize(copy.receiveCount*width);
    // 先读取整批的全部持有值，再改写任何副本。每个字段只发当前面的一个数。
    for (std::size_t n = 0; n < copy.owners.size(); ++n) {
        const auto& face = copy.owners[n];
        for (std::size_t c = 0; c < width; ++c) {
            const auto& channel = channels[c];
            const double value = channel.data ? channel.data[channel.slot(face)]
                                              : fields[c].read(face.cell,face.direction);
            const double canonical = channels[c].oriented
                ? Numerics::CanonicalFace::orient(value,face.orientation) : value;
            if (!std::isfinite(canonical))
                throw std::runtime_error("Non-finite canonical face owner value in " + fields[c].name);
            copy.canonical[n*width+c] = canonical;
        }
    }
    for (std::size_t n = 0; n < copy.sendFrom.size(); ++n)
        std::copy_n(copy.canonical.data()+copy.sendFrom[n]*width,width,copy.send.data()+n*width);
    backend_->exchangeSlices(copy.send,copy.slices,static_cast<int>(width),4116,copy.received);
    for (const auto& target : copy.targets) {
        const auto& face = target.face;
        const auto& records = target.remote ? copy.received : copy.canonical;
        for (std::size_t c = 0; c < width; ++c) {
            const double value = records[target.record*width+c];
            const double local = channels[c].oriented
                ? Numerics::CanonicalFace::orient(value,face.orientation) : value;
            if (!std::isfinite(local))
                throw std::runtime_error("Non-finite canonical face copy in " + fields[c].name);
            if (channels[c].data) channels[c].data[channels[c].slot(face)] = local;
            else fields[c].write(face.cell,face.direction,local);
        }
    }
}

void HaloExchange::assembleCanonicalInterfaceFluxes(
        std::vector<MeshBlockField>& blocks,
        const std::vector<FluxField*>& fluxes,
        const std::vector<Residual*>& residuals) const {
    if (!plan_ || plan_->interfaceFluxSyncGroups.empty() || blocks.empty()) {
        return;
    }

#if SF_USE_MPI
    if (!mpiEnabled_) return;

    const int nBlocks = (int)blocks.size();
    if ((int)fluxes.size() != nBlocks || (int)residuals.size() != nBlocks) {
        throw std::runtime_error("canonical flux workspace block count mismatch.");
    }
    const int nVar = blocks.front().field.NVar();
    const int participantPackSize = nVar;
    std::string localError;
    for (const MeshBlockField& block:blocks) {
        if (block.field.NVar()!=nVar) {
            localError="canonical interface blocks use different FluidStateModels";
            break;
        }
    }
    if (localError.empty()) {
        for (const HaloInterfaceFluxSyncGroup& group:plan_->interfaceFluxSyncGroups) {
            if (group.faces.empty() || group.canonicalOwner<0
                || group.canonicalOwner>=(int)group.faces.size()) {
                localError="canonical interface flux owner is invalid";
                break;
            }
            for (const HaloInterfaceFace& face:group.faces) {
                if (face.blockId<0 || face.blockId>=nBlocks
                    || ownerRank(face.blockId)<0
                    || ownerRank(face.blockId)>=mpiSize_) {
                    localError="canonical interface face has an invalid block/owner rank";
                    break;
                }
            }
            if (!localError.empty()) break;
            const HaloInterfaceFace& face=group.faces[(size_t)group.canonicalOwner];
            if (ownerRank(face.blockId)!=mpiRank_) continue;
            const Field& field=blocks[(size_t)face.blockId].field;
            const FluxField* fluxField=fluxes[(size_t)face.blockId];
            if (!fluxField || !validInterfaceFluxFace(field,face)
                || !std::isfinite(face.orientation)
                || std::abs(std::abs(face.orientation)-1.0)>1.0e-12) {
                localError="canonical face workspace/index/orientation is invalid";
                break;
            }
            for (int v=0;v<nVar;++v) {
                const double flux=(*fluxField)(
                    (size_t)face.direction*field.TotalSize()
                    +field.getIdx(face.i,face.j,face.k),v);
                if (!std::isfinite(flux)) {
                    localError="canonical owner produced a non-finite face flux";
                    break;
                }
            }
            if (!localError.empty()) break;
        }
    }
    if (!backend_->allRanksAgree(localError.empty())) {
        throw std::runtime_error("canonical face preflight on rank "
            +std::to_string(mpiRank_)+": "
            +(localError.empty() ? "peer rank rejected its face view" : localError));
    }
    for (const MeshBlockField& block : blocks) {
        if (block.field.NVar() != nVar) {
            broadcast("Fatal: ", "canonical interface blocks use different FluidStateModels.");
            std::exit(1);
        }
    }
    std::vector<int> counts((size_t)mpiSize_, 0);
    for (const HaloInterfaceFluxSyncGroup& group :
         plan_->interfaceFluxSyncGroups) {
        if (group.faces.empty() || group.canonicalOwner < 0
            || group.canonicalOwner >= (int)group.faces.size()) {
            broadcast("Fatal: ",
                      "canonical interface flux owner is invalid.");
            std::exit(1);
        }
        for (const HaloInterfaceFace& face : group.faces) {
            if (face.blockId < 0 || face.blockId >= nBlocks) {
                broadcast("Fatal: ",
                          "interface flux sync references an invalid block.");
                std::exit(1);
            }
            const int owner = ownerRank(face.blockId);
            if (owner < 0 || owner >= mpiSize_) {
                broadcast("Fatal: ",
                          "interface flux sync references an invalid owner "
                          "rank.");
                std::exit(1);
            }
        }
        const HaloInterfaceFace& canonical =
            group.faces[(size_t)group.canonicalOwner];
        counts[(size_t)ownerRank(canonical.blockId)] += participantPackSize;
    }

    std::vector<int> displacements((size_t)mpiSize_, 0);
    int totalCount = 0;
    for (int r = 0; r < mpiSize_; ++r) {
        displacements[(size_t)r] = totalCount;
        totalCount += counts[(size_t)r];
    }

    std::vector<int> groupOffsets(
        plan_->interfaceFluxSyncGroups.size(), -1);
    std::vector<int> rankCursor((size_t)mpiSize_, 0);
    for (size_t groupId = 0;
         groupId < plan_->interfaceFluxSyncGroups.size(); ++groupId) {
        const auto& group = plan_->interfaceFluxSyncGroups[groupId];
        const auto& canonical = group.faces[(size_t)group.canonicalOwner];
        const int owner = ownerRank(canonical.blockId);
        groupOffsets[groupId] =
            displacements[(size_t)owner] + rankCursor[(size_t)owner];
        rankCursor[(size_t)owner] += participantPackSize;
    }

    std::vector<double> sendBuffer;
    sendBuffer.reserve((size_t)counts[(size_t)mpiRank_]);
    for (const HaloInterfaceFluxSyncGroup& group :
         plan_->interfaceFluxSyncGroups) {
        const HaloInterfaceFace& face =
            group.faces[(size_t)group.canonicalOwner];
        if (ownerRank(face.blockId) != mpiRank_) continue;
        Field& field = blocks[(size_t)face.blockId].field;
        FluxField* fluxField = fluxes[(size_t)face.blockId];
        if (!fluxField) throw std::runtime_error("missing canonical flux workspace.");
        if (!validInterfaceFluxFace(field, face)) {
            broadcast("Fatal: ",
                      "interface flux sync references an invalid "
                      "canonical ConvectiveFlux index.");
            std::exit(1);
        }
        if (!std::isfinite(face.orientation) ||
            std::abs(std::abs(face.orientation) - 1.0) > 1.0e-12) {
            broadcast("Fatal: ",
                      "interface flux sync has invalid canonical orientation.");
            std::exit(1);
        }
        for (int v = 0; v < nVar; ++v) {
            const double flux = (*fluxField)(
                (size_t)face.direction * field.TotalSize()
                + field.getIdx(face.i, face.j, face.k), v);
            if (!std::isfinite(flux)) {
                broadcast("Fatal: ",
                          "canonical owner produced a non-finite WENO "
                          "face flux.");
                std::exit(1);
            }
            sendBuffer.push_back(flux);
        }
    }
    const int sendCount = (int)sendBuffer.size();
    if (sendCount != counts[(size_t)mpiRank_]) {
        throw std::runtime_error(
            "shared-interface flux pack count mismatch for rank "
            +std::to_string(mpiRank_));
    }

    std::vector<double> allData((size_t)totalCount, 0.0);
    exchangeNeighbourPayload(
        sendBuffer, counts, displacements, 4105, allData);

    for (size_t groupId = 0;
         groupId < plan_->interfaceFluxSyncGroups.size(); ++groupId) {
        const HaloInterfaceFluxSyncGroup& group =
            plan_->interfaceFluxSyncGroups[groupId];
        if (group.faces.empty()) continue;
        if (group.canonicalOwner < 0 ||
            group.canonicalOwner >= (int)group.faces.size()) {
            broadcast("Fatal: ",
                      "canonical interface flux owner is invalid.");
            std::exit(1);
        }
        double canonicalMetricNorm = 0.0;
        for (double component : group.canonicalCofactor) {
            if (!std::isfinite(component)) {
                broadcast("Fatal: ",
                          "canonical interface face geometry is non-finite.");
                std::exit(1);
            }
            canonicalMetricNorm += component * component;
        }
        if (canonicalMetricNorm <= 1.0e-300) {
            broadcast("Fatal: ",
                      "canonical interface face geometry is degenerate.");
            std::exit(1);
        }

        std::vector<double> canonicalFlux((size_t)nVar, 0.0);
        const HaloInterfaceFace& canonicalFace =
            group.faces[(size_t)group.canonicalOwner];
        const size_t canonicalOffset = (size_t)groupOffsets[groupId];
        if (canonicalOffset + participantPackSize > allData.size()) {
            throw std::runtime_error(
                "canonical interface flux offset is invalid on rank "
                +std::to_string(mpiRank_));
        }
        for (int v = 0; v < nVar; ++v) {
            const double ownerFlux =
                allData[canonicalOffset + (size_t)v];
            canonicalFlux[(size_t)v] =
                Numerics::CanonicalFace::orient(
                    ownerFlux,
                    canonicalFace.orientation);
            if (!std::isfinite(canonicalFlux[(size_t)v])) {
                broadcast("Fatal: ",
                          "shared-interface canonical owner flux is "
                          "non-finite.");
                std::exit(1);
            }
        }

        for (int localFace = 0; localFace < (int)group.faces.size();
             ++localFace) {
            const HaloInterfaceFace& face = group.faces[(size_t)localFace];
            if (ownerRank(face.blockId) == mpiRank_) {
                Field& field = blocks[(size_t)face.blockId].field;
                FluxField* fluxField = fluxes[(size_t)face.blockId];
                if (!fluxField) throw std::runtime_error("missing canonical flux workspace.");
                if (!validInterfaceFluxFace(field, face)) {
                    broadcast("Fatal: ",
                              "interface flux sync references an invalid "
                              "ConvectiveFlux index.");
                    std::exit(1);
                }
                for (int v = 0; v < nVar; ++v) {
                    const double localValue =
                        Numerics::CanonicalFace::orient(
                            canonicalFlux[(size_t)v], face.orientation);
                    if (!std::isfinite(localValue)) {
                        broadcast("Fatal: ",
                                  "common interface flux synchronization produced a "
                                  "non-finite local flux.");
                        std::exit(1);
                    }
                    (*fluxField)((size_t)face.direction * field.TotalSize()
                                 + field.getIdx(face.i, face.j, face.k), v) = localValue;
                }
            }
        }
    }

    for (int b = 0; b < nBlocks; ++b) {
        if (ownerRank(b) == mpiRank_) {
            if (!fluxes[(size_t)b] || !residuals[(size_t)b]) {
                throw std::runtime_error("missing local face-flux/residual workspace.");
            }
            Math::assembleFaceFluxResidual(
                blocks[(size_t)b].field, *fluxes[(size_t)b], *residuals[(size_t)b]);
        }
    }
#else
    (void)blocks;
#endif
}

} // namespace Parallel
} // namespace SF
