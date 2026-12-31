/// @file SF_parallelCoordinator.cpp
/// @brief 根据字段的版本和交换语义调度复制、归约及共享面装配。

#include "SF_parallelCoordinator.h"

#include "SF_MultiBlockMesh.h"
#include "backend/SF_serialBackend.h"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::Parallel {
namespace {

// 登记场的深度由所有参与块的共同能力决定。只有 exchangeViews 完成后才可发布这一代。
int commonDepth(const std::vector<State::DistributedFieldView*>& fields,const HaloExchange* halo) {
    if(fields.empty())throw std::runtime_error("Missing field group for registered halo exchange.");
    int depth=fields.front()->haloDepth;
    for(const auto* field:fields)
        depth=std::min(depth,halo?halo->registeredDepth(*field):field->haloDepth);
    return depth;
}

bool highOrderTraceEnabled() {
    static const bool enabled = [] {
        const char* env = std::getenv("SF_HIGH_ORDER_TRACE");
        return env && std::string(env) == "1";
    }();
    return enabled;
}

bool highOrderTraceActiveFor(std::int64_t step) {
    if (!highOrderTraceEnabled()) return false;
    static const std::int64_t selectedStep = [] {
        const char* env = std::getenv("SF_HIGH_ORDER_TRACE_STEP");
        if (!env || *env == '\0') return std::int64_t{0};
        char* end = nullptr;
        errno = 0;
        const long long parsed = std::strtoll(env, &end, 10);
        if (errno != 0 || end == env || *end != '\0' || parsed < 0) {
            throw std::runtime_error(
                "SF_HIGH_ORDER_TRACE_STEP must be a non-negative integer.");
        }
        return static_cast<std::int64_t>(parsed);
    }();
    return step == selectedStep;
}

void traceWorkspaceMapping(
        const std::vector<MeshBlockField>& blocks,
        const std::vector<Field*>& fields,
        const std::vector<FluxField*>& fluxes,
        const std::vector<Residual*>& residuals,
        int rank,
        std::int64_t step,
        const char* barrier) {
    if (!highOrderTraceActiveFor(step)) return;
    for (std::size_t block = 0; block < blocks.size(); ++block) {
        std::size_t matchCount = 0;
        std::size_t patchIndex = 0;
        for (std::size_t patch = 0; patch < fields.size(); ++patch) {
            if (fields[patch] == &blocks[block].field) {
                ++matchCount;
                patchIndex = patch;
            }
        }
        std::cout << "[SF TRACE] step=" << step
                  << " stage=runtime-barrier " << barrier
                  << " rank=" << rank
                  << " block=" << block
                  << " owner-rank=" << blocks[block].ownerRank
                  << " matching-workspaces=" << matchCount;
        if (matchCount == 1) {
            std::cout << " patch=" << patchIndex
                      << " field=" << static_cast<const void*>(fields[patchIndex])
                      << " flux=" << static_cast<const void*>(fluxes[patchIndex])
                      << " residual=" << static_cast<const void*>(residuals[patchIndex]);
        }
        std::cout << '\n';
        if (matchCount > 1 || (blocks[block].ownerRank == rank && matchCount != 1)) {
            throw std::runtime_error(
                "high-order trace found a non-bijective local block/workspace mapping.");
        }
    }
}

} // namespace

ParallelCoordinator::ParallelCoordinator(
        HaloExchange* halo,
        std::vector<MeshBlockField>* blocks,
        const Backend::CommunicationBackend* backend,
        const ReductionService* reduction,
        const DomainDecomposition* decomposition,
        const ProcessorFlux* processorFlux,
        bool canonicalInterfaceFlux)
    : halo_(halo), blocks_(blocks), backend_(backend),
      reduction_(reduction), decomposition_(decomposition),
      processorFlux_(processorFlux),
      canonicalInterfaceFlux_(canonicalInterfaceFlux) {}

void ParallelCoordinator::attachState(State::StateBundle& state) {
    state_ = &state;
}

void ParallelCoordinator::synchronizeRegistered(
        State::HaloSyncStage stage) {
    if (!state_) {
        throw std::runtime_error(
            "ParallelCoordinator has no attached StateBundle.");
    }
    for (const auto& name : state_->distributed.names(stage)) {
        auto fields = state_->distributed.select(name, stage);
        const int depth=commonDepth(fields,halo_);
        if(fields.front()->exchange==State::ExchangeKind::BoxState) {
            const double invalid=depth<0?1.:0.;
            if((reduction_?reduction_->maximum(invalid):invalid)!=0.)
                throw std::runtime_error("Stage COPY of "+name+" needs a declared BoxState plan and sufficient capacity on all ranks.");
        }
        exchangeViews(fields);
        state_->distributed.markSynchronized(name,depth,stage);
    }
}

void ParallelCoordinator::ensureHalo(
        const std::string& name, int requiredDepth) {
    if (!state_) {
        throw std::runtime_error(
            "ParallelCoordinator::ensureHalo has no attached StateBundle.");
    }
    // Halo freshness 是 owner-local 状态，但一次 MPI halo exchange 是所有
    // 拓扑邻居必须共同参与的 collective phase。若仅有一个 rank 的 owned
    // state 被写入，它会请求交换；其余 rank 即使本地 cache 尚新鲜也不能
    // 跳过，否则发送方会在 MPI_Waitall 中等待一个不存在的配对通信。
    const bool localExchange = state_->distributed.needsExchange(
        name, requiredDepth);
    // 同一次全局判定传递三种结果。缺少支撑时所有进程同时退出，不能让一侧先进入收发。
    std::vector<State::DistributedFieldView*> fields;
    int depth=0;
    if(localExchange) {
        fields=state_->distributed.select(name,State::HaloSyncStage::None);
        depth=commonDepth(fields,halo_);
    }
    const double request=!localExchange?0.:depth>=requiredDepth?1.:2.;
    const double decision=reduction_?reduction_->maximum(request):request;
    if(decision==0.)return;
    if(decision==2.)
        throw std::runtime_error("Halo read of "+name+" needs depth "+std::to_string(requiredDepth)
            +(depth<0?"; registered BoxState needs a declared box depth with sufficient capacity":
              request==2.?"; registered COPY provides "+std::to_string(depth):"; insufficient COPY depth on another rank"));
    if(!localExchange) {
        fields=state_->distributed.select(name,State::HaloSyncStage::None);
        depth=commonDepth(fields,halo_);
    }
    exchangeViews(fields);
    state_->distributed.markSynchronized(name,depth);
}

void ParallelCoordinator::markModified(const std::string& name) {
    if (!state_) {
        throw std::runtime_error(
            "ParallelCoordinator::markModified has no attached StateBundle.");
    }
    state_->distributed.markModified(name);
}

void ParallelCoordinator::synchronizeTransient(
        const std::vector<State::DistributedFieldView>& fields) {
    // 同一块的多个矩形单元数组或面数组共享一个就绪点。原有“一字段、多块”仍交给 exchangeViews。
    if (fields.size() > 1 && halo_ && halo_->active()
        && (fields.front().exchange == State::ExchangeKind::BoxState
            || fields.front().exchange == State::ExchangeKind::CanonicalFaceFlux
            || fields.front().exchange == State::ExchangeKind::CanonicalFaceCoefficient)
        && std::all_of(fields.begin()+1, fields.end(), [&](const auto& view) {
               return view.blockId == fields.front().blockId;
           })) {
        const int block = fields.front().blockId;
        if (!blocks_ || blocks_->size() != static_cast<std::size_t>(size())
            || block < 0 || block >= size() || (*blocks_)[block].ownerRank != rank()
            || fields.front().geometry != &(*blocks_)[block].field)
            throw std::runtime_error("Transient field batch requires the sole local block on each rank.");
        if (fields.front().exchange == State::ExchangeKind::BoxState)
            halo_->exchangeBoxStateBatch(*blocks_, fields);
        else
            halo_->synchronizeCanonicalFaceBatch(fields);
        return;
    }
    std::vector<State::DistributedFieldView*> views;
    views.reserve(fields.size());
    for (const auto& field : fields) {
        // 同步过程只改写视图引用的数据，不修改视图描述本身。
        views.push_back(const_cast<State::DistributedFieldView*>(&field));
    }
    exchangeViews(views);
}

void ParallelCoordinator::synchronizeIdentifiers(
        const Field& geometry, int blockId,
        std::vector<std::int64_t>& values, int xyPlane) {
    if (halo_) halo_->exchangeIdentifiers(geometry, blockId, values, xyPlane);
}

void ParallelCoordinator::exchangeViews(
        const std::vector<State::DistributedFieldView*>& fields) {
    if (fields.empty() || !halo_ || !halo_->active()) return;

    if (fields.front()->exchange == State::ExchangeKind::CanonicalFaceFlux ||
        fields.front()->exchange == State::ExchangeKind::CanonicalFaceCoefficient) {
        halo_->synchronizeCanonicalFaceFlux(fields);
        return;
    }

    // Pressure corrector 等算法只拥有本 rank 的 patch workspace，而 halo plan
    // 仍以全局 block 列表构造固定消息段。由协调器补齐非本地 scratch，保证所有
    // rank 的 payload 形状一致；物理/方程模块无需认识全局拓扑。
    // A one-patch-per-rank topology already has a direct scalar halo path.
    // Do not allocate scratch for every remote patch on each workspace exchange.
    bool directLocal=fields.size()==1 && blocks_ && blocks_->size()==(size_t)size();
    if (directLocal) {
        for (size_t block=0;block<blocks_->size();++block)
            directLocal=directLocal && (*blocks_)[block].ownerRank==(int)block;
        directLocal=directLocal && fields.front()->geometry==&(*blocks_)[(size_t)rank()].field;
    }
    // 矩形模板显式要求角区。既有标量协议只保证轴向外层，不能代替此请求。
    if (fields.front()->exchange == State::ExchangeKind::BoxState) {
        if (!directLocal)
            throw std::runtime_error("BoxState COPY requires one local block per rank.");
        const auto& view = *fields.front();
        view.validate();
        if (size() > 1) {
            halo_->exchangeDirectState(*blocks_, view);
            // 回调可能直接覆盖守恒量的共享点和外层。独立工作数组不改变网格的热力状态。
            if (!view.workspaceAccess()) view.geometry->invalidateThermodynamicCache();
        }
        return;
    }
    if (blocks_ && !directLocal && fields.size() != blocks_->size()) {
        std::vector<std::vector<double>> scratch(blocks_->size());
        std::vector<State::DistributedFieldView> expandedViews;
        expandedViews.reserve(blocks_->size());
        std::vector<State::DistributedFieldView*> expanded;
        expanded.reserve(blocks_->size());
        const auto& prototype = *fields.front();
        for (size_t block = 0; block < blocks_->size(); ++block) {
            Field& geometry = (*blocks_)[block].field;
            State::DistributedFieldView* matched = nullptr;
            for (auto* field : fields) {
                if (field->geometry == &geometry) {
                    matched = field;
                    break;
                }
            }
            if (matched) {
                expandedViews.push_back(*matched);
                expandedViews.back().blockId = (int)block;
            } else {
                scratch[block].assign(
                    (size_t)geometry.TotalSize()
                        * (size_t)prototype.components,
                    0.0);
                expandedViews.push_back(State::workspaceView(
                    prototype.name, (int)block, geometry,
                    scratch[block], prototype.components,
                    prototype.haloDepth, prototype.stages,
                    prototype.exchange, prototype.location));
            }
        }
        for (auto& field : expandedViews) expanded.push_back(&field);
        exchangeViews(expanded);
        return;
    }
    const auto kind = fields.front()->exchange;
    const int components = fields.front()->components;
    for (const auto* field : fields) {
        field->validate();
        if (field->exchange != kind || field->components != components) {
            throw std::runtime_error(
                "A distributed field group has inconsistent exchange metadata.");
        }
    }
    if (kind == State::ExchangeKind::None) return;

    // 主守恒状态保留原有多分量 Field halo 路径，数值和共享点顺序不变。
    if (fields.front()->name == "conservative") {
        if (blocks_) halo_->exchange(*blocks_);
        else if (fields.size() == 1) halo_->exchange(*fields.front()->geometry);
        else {
            throw std::runtime_error(
                "Conservative state group requires a block container.");
        }
        for (auto* field : fields) field->geometry->invalidateThermodynamicCache();
        return;
    }

    // 单块普通状态统一进入同一次选择。不能按本地访问器决定是否参与，
    // 否则标准数组和自定义视图可能使用不同消息标签互等。
    if (directLocal && kind == State::ExchangeKind::State
        && halo_->exchangeDirectState(*blocks_, *fields.front())) return;

    // 其他布局保留逐分量的标量 block view 传输。
    for (int component = 0; component < components; ++component) {
        std::vector<std::vector<double>> buffers(fields.size());
        std::vector<ScalarBlockValues> scalarViews;
        scalarViews.reserve(fields.size());
        for (size_t n = 0; n < fields.size(); ++n) {
            auto* field = fields[n];
            auto& buffer = buffers[n];
            buffer.resize((size_t)field->geometry->TotalSize());
            for (int cell = 0; cell < field->geometry->TotalSize(); ++cell) {
                buffer[(size_t)cell] = field->read(cell, component);
            }
            scalarViews.push_back({
                field->blockId, field->geometry, &buffer, field->name});
        }
        if (fields.size() == 1
            && (kind == State::ExchangeKind::State
                || (directLocal && kind == State::ExchangeKind::Identifier))) {
            halo_->exchangeScalarValues(
                *fields.front()->geometry, buffers.front());
        } else if (kind == State::ExchangeKind::Identifier) {
            if (fields.size() == 1) {
                scalarViews.front().blockId = halo_->localBlockId();
            }
            halo_->exchangeScalarIdentifiers(scalarViews);
        } else {
            halo_->exchangeScalarValues(scalarViews);
        }
        for (size_t n = 0; n < fields.size(); ++n) {
            auto* field = fields[n];
            for (int cell = 0; cell < field->geometry->TotalSize(); ++cell) {
                field->write(cell, component, buffers[n][(size_t)cell]);
            }
        }
    }
}

void ParallelCoordinator::assembleCanonicalInterfaceFluxes(
        const std::vector<Field*>& fields,
        const std::vector<FluxField*>& fluxes,
        const std::vector<Residual*>& residuals) {
    if (canonicalInterfaceFlux_ && processorFlux_ && blocks_) {
        if (fields.size() != fluxes.size() || fields.size() != residuals.size()) {
            throw std::runtime_error("canonical workspace patch count mismatch.");
        }
        traceWorkspaceMapping(*blocks_, fields, fluxes, residuals, rank(),
                              state_ ? state_->step : -1,
                              "canonical workspace mapping");
        std::vector<FluxField*> byBlock(blocks_->size(), nullptr);
        std::vector<Residual*> residualByBlock(blocks_->size(), nullptr);
        for (size_t block = 0; block < blocks_->size(); ++block) {
            for (size_t patch = 0; patch < fields.size(); ++patch) {
                if (fields[patch] == &(*blocks_)[block].field) {
                    byBlock[block] = fluxes[patch];
                    residualByBlock[block] = residuals[patch];
                    break;
                }
            }
        }
        processorFlux_->assemble(*blocks_, byBlock, residualByBlock);
    }
}

void ParallelCoordinator::accumulateGlobalDof(
        const std::string& field, const std::vector<Field*>& fields,
        const std::vector<Residual*>& residuals) {
    if (field != "conservativeResidual") {
        throw std::runtime_error(
            "ParallelCoordinator has no GlobalDof accumulator for field '"
            + field + "'.");
    }
    if (!halo_) {
        throw std::runtime_error(
            "GlobalDof residual assembly requires a configured halo service.");
    }
    if (fields.size() != residuals.size()) {
        throw std::runtime_error("GlobalDof workspace patch count mismatch.");
    }
    if (blocks_) {
        std::vector<FluxField*> noFlux(fields.size(), nullptr);
        traceWorkspaceMapping(*blocks_, fields, noFlux, residuals, rank(),
                              state_ ? state_->step : -1,
                              "GlobalDof workspace mapping");
        std::vector<Residual*> byBlock(blocks_->size(), nullptr);
        for (size_t block = 0; block < blocks_->size(); ++block)
            for (size_t patch = 0; patch < fields.size(); ++patch)
                if (fields[patch] == &(*blocks_)[block].field) { byBlock[block] = residuals[patch]; break; }
        halo_->assembleGlobalDofResiduals(*blocks_, byBlock);
    } else if (fields.size() == 1 && residuals.front()) {
        halo_->assembleGlobalDofResiduals(*fields.front(), *residuals.front());
    } else {
        throw std::runtime_error(
            "GlobalDof residual assembly has no local Field storage.");
    }
}

double ParallelCoordinator::reduce(
        double localValue, Reduction operation) {
    if (!reduction_) return localValue;
    switch (operation) {
        case Reduction::Minimum: return reduction_->minimum(localValue);
        case Reduction::Maximum: return reduction_->maximum(localValue);
        case Reduction::Sum: return reduction_->sum(localValue);
    }
    throw std::runtime_error("Unknown parallel reduction operation.");
}

std::int64_t ParallelCoordinator::reduce(
        std::int64_t localValue, Reduction operation) {
    if (!backend_ || !backend_->active()) return localValue;
    switch (operation) {
        case Reduction::Minimum: return backend_->allReduceMin(localValue);
        case Reduction::Maximum: return backend_->allReduceMax(localValue);
        case Reduction::Sum: return backend_->allReduceSum(localValue);
    }
    throw std::runtime_error("Unknown integer parallel reduction operation.");
}

void ParallelCoordinator::reduceSum(std::vector<double>& values) {
    if (reduction_) reduction_->sum(values);
}

void ParallelCoordinator::reduceMaximum(std::vector<double>& values) {
    if (reduction_) reduction_->maximum(values);
}

void ParallelCoordinator::globalIdentifierUnion(std::vector<std::int64_t>& ids) {
    if (backend_) backend_->globalIdentifierUnion(ids);
}

void ParallelCoordinator::routeEntities(const std::vector<int>& destinationBlocks, int components,
                                         std::vector<std::int64_t>& ids, std::vector<double>& values) {
    // 移动实体可能一次跨过多个分区。解析完整块表，不把块号当成进程号或猜测相邻关系。
    std::vector<int> destinations;
    if (destinationBlocks.size() != ids.size()) components = 0;
    if (components > 0) {
        try {
            destinations.reserve(ids.size());
            const bool serial = size() == 1;
            for (int block : destinationBlocks) {
                int owner = -1;
                if (block == -1) owner = 0;
                else if (block >= 0 && blocks_ && static_cast<std::size_t>(block) < blocks_->size())
                    owner = (*blocks_)[block].ownerRank;
                else if (block >= 0 && !blocks_ && serial && state_
                    && static_cast<std::size_t>(block) < state_->patches.size() && state_->patches[block])
                    owner = 0;
                destinations.push_back(owner);
            }
        } catch (const std::exception&) {
            // 以无效宽度参加下面的共同判定，避免其他进程单独进入记录交换。
            components = 0;
        }
    }
    if (backend_) backend_->routeEntities(destinations, components, ids, values);
    else Backend::SerialBackend{}.routeEntities(destinations, components, ids, values);
}

void ParallelCoordinator::copyCanonicalEntities(
        const std::vector<std::int64_t>& entityIds,
        std::vector<double>& values,
        const std::vector<unsigned char>& ownerMask) {
    if (backend_) backend_->copyCanonical(entityIds, values, ownerMask);
}

FDM::DistributedIndexRange ParallelCoordinator::distributeIndices(
        std::int64_t localCount) {
    if (!decomposition_) return {0, localCount - 1, localCount};
    return decomposition_->distribute(localCount);
}

void ParallelCoordinator::broadcast(
        std::vector<double>& values, int root) {
    if (reduction_) reduction_->broadcast(values, root);
}

bool ParallelCoordinator::allRanksAgree(bool localValue) {
    return reduction_ ? reduction_->allRanksAgree(localValue) : localValue;
}

bool ParallelCoordinator::active() const {
    return backend_ && backend_->active();
}

int ParallelCoordinator::rank() const {
    return backend_ ? backend_->rank() : 0;
}

int ParallelCoordinator::size() const {
    return backend_ ? backend_->size() : 1;
}

void ParallelCoordinator::barrier() {
    if (reduction_) reduction_->barrier();
}

void ParallelCoordinator::configureBlocks(
        std::vector<MeshBlockField>* blocks,
        bool canonicalInterfaceFlux) {
    blocks_ = blocks;
    canonicalInterfaceFlux_ = canonicalInterfaceFlux;
}

} // namespace SF::Parallel
