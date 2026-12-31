/// @file SF_globalDofResidual.cpp
/// @brief 按共享自由度归并各块的残差贡献。

#include "SF_globalDofResidual.h"

#include "SF_MultiBlockMesh.h"
#include "backend/SF_communicationBackend.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace SF::Parallel {
namespace {

using MeshCommunication::HaloExchangePlan;

int blockOwner(const HaloExchangePlan& plan, int blockId, int size) {
    if (blockId < 0 || blockId >= (int)plan.blockInfos.size()) {
        throw std::runtime_error(
            "GlobalDof residual references an invalid block id.");
    }
    if (size>1 && blockId>=static_cast<int>(plan.blockOwnerRanks.size()))
        throw std::runtime_error("GlobalDof residual requires an explicit owner for every distributed block.");
    const int owner = blockId < static_cast<int>(plan.blockOwnerRanks.size())
        ? plan.blockOwnerRanks[blockId] : 0;
    if (owner < 0 || owner >= size) {
        throw std::runtime_error(
            "GlobalDof residual references an invalid block owner rank.");
    }
    return owner;
}

void pointIJK(const Field& field, int interior, int& i, int& j, int& k) {
    const int pointCount = field.NX() * field.NY() * field.NZ();
    if (interior < 0 || interior >= pointCount) {
        throw std::runtime_error(
            "GlobalDof residual references an invalid interior point.");
    }
    i = interior % field.NX() + field.NG();
    j = (interior / field.NX()) % field.NY() + field.NG();
    k = interior / (field.NX() * field.NY()) + field.NG();
}

std::array<int,4> shape(const Field& field) {
    return {field.NX(), field.NY(), field.NZ(), field.NG()};
}

} // namespace

void GlobalDofResidualAssembler::build(
        const HaloExchangePlan& plan,
        const std::vector<MeshBlockField>* blocks, const Field* localField) {
    blockOwners_ = plan.blockOwnerRanks;
    if (blocks) {
        shapes_.reserve(blocks->size());
        for (const auto& block : *blocks) shapes_.push_back(shape(block.field));
    } else {
        shapes_.push_back(shape(*localField));
    }
    const auto width=static_cast<std::size_t>(components_);
    std::vector<std::size_t> to(size_),from(size_);
    std::size_t localCount=0,rowCount=0;
    for(const auto& group:plan.interfaceSyncGroups) {
        const int owner=group.ownerRank;
        if(group.points.size()<2 || owner<0 || owner>=size_)
            throw std::runtime_error("GlobalDof residual requires a valid row owner and at least two replicas.");
        if(owner==rank_)++rowCount;
        for(const auto& point:group.points) {
            const int contributor=blockOwner(plan,point.blockId,size_);
            if(contributor==rank_) {
                if(owner==rank_)++localCount;
                else ++to[owner];
            } else if(owner==rank_)++from[contributor];
        }
    }

    // 每个邻居只接收双方共有的行。反向使用相同的记录次序，不在每个阶段重发体积或索引。
    std::size_t outgoing=0,incoming=0;
    for(int peer=0;peer<size_;++peer)if(to[peer] || from[peer]) {
        gather_.push_back({peer,outgoing,to[peer],incoming,from[peer]});
        scatter_.push_back({peer,incoming,from[peer],outgoing,to[peer]});
        outgoing+=to[peer];
        incoming+=from[peer];
        to[peer]=gather_.back().sendOffset;
        from[peer]=gather_.back().receiveOffset;
    }
    if(std::max({localCount,outgoing,incoming})>local_.max_size()/width)
        throw std::overflow_error("GlobalDof residual record count exceeds local storage.");
    local_.resize(localCount*width);
    outgoing_.resize(outgoing*width);
    incoming_.resize(incoming*width);
    localPoints_.reserve(localCount+outgoing);
    contributionsByRow_.reserve(localCount+incoming);
    ownedRows_.reserve(rowCount);

    // 原始全局组及组内点序限定每对邻居的记录顺序，同时限定各行实际 SUM 的顺序。
    std::size_t nextLocal=0;
    for (const auto& group : plan.interfaceSyncGroups) {
        const int owner = group.ownerRank;
        // 每行同乘二次幂而不改变商。缩放后总权重不超过 1，减少极端网格尺度导致的乘积溢出。
        int exponent=0;
        Row row{};
        if(owner==rank_) {
            double maximum=0.;
            for(const auto& point:group.points) {
                if(!std::isfinite(point.dualVolume) || point.dualVolume<=1.0e-300)
                    throw std::runtime_error("GlobalDof residual has invalid dual-volume metadata.");
                maximum=std::max(maximum,point.dualVolume);
            }
            exponent=std::ilogb(maximum)+1;
            for(auto count=group.points.size()-1;count;count>>=1)++exponent;
        }
        for (const auto& point : group.points) {
            const int block = point.blockId;
            const int contributor = blockOwner(plan, block, size_);
            if(contributor!=rank_ && owner!=rank_)continue;
            const bool local=owner==contributor;
            const auto index=local ? nextLocal++ : (owner==rank_ ? from[contributor]++ : to[owner]++);
            const Slot slot{index*width,local};
            if (owner == rank_) {
                const double weight=std::scalbn(point.dualVolume,-exponent);
                if(!std::isnormal(weight))
                    throw std::runtime_error("GlobalDof dual-volume ratios exceed the normal weight range.");
                contributionsByRow_.push_back({slot,weight});
                row.volume.addProduct(weight,1.);
            }
            if (contributor != rank_) continue;
            if (blocks ? block >= static_cast<int>(blocks->size()) : block != localBlock_)
                throw std::runtime_error("GlobalDof residual references unavailable block storage.");
            const auto& field = blocks ? (*blocks)[block].field : *localField;
            int i, j, k;
            pointIJK(field, point.interiorIndex, i, j, k);
            localPoints_.push_back({block, i, j, k, slot});
        }
        if (owner == rank_) {
            row.end=contributionsByRow_.size();
            ownedRows_.push_back(row);
        }
    }
    plan_ = &plan;
}

void GlobalDofResidualAssembler::assembleImpl(
        const HaloExchangePlan& plan,
        const std::vector<MeshBlockField>* blocks,
        const std::vector<Residual*>* residuals,
        const Field* localField, Residual* localResidual, int localBlockId,
        const Backend::CommunicationBackend* backend) {
    if (plan.interfaceSyncGroups.empty()) return;
    if (blocks && (blocks->empty() || blocks->size() != residuals->size()))
        throw std::runtime_error("GlobalDof residual assembly requires aligned block storage.");

    const int rank = backend ? backend->rank() : 0;
    const int size = backend ? backend->size() : 1;
    if (rank < 0 || rank >= size || (size > 1 && !backend->active()))
        throw std::runtime_error("GlobalDof residual assembly requires a valid active rank layout.");
    const int nVar = blocks ? blocks->front().field.NVar() : localField->NVar();
    if (nVar <= 0 || nVar == std::numeric_limits<int>::max())
        throw std::runtime_error("Invalid GlobalDof residual component count.");

    const size_t blockCount = blocks ? blocks->size() : 1;
    bool reuse = plan_ == &plan && rank_ == rank && size_ == size && components_ == nVar
        && localBlock_ == localBlockId && shapes_.size() == blockCount
        && blockOwners_ == plan.blockOwnerRanks;
    for (size_t b = 0; b < blockCount; ++b) {
        const Field& field = blocks ? (*blocks)[b].field : *localField;
        if (field.NVar() != nVar)
            throw std::runtime_error("GlobalDof residual blocks use different component counts.");
        if (reuse && shapes_[b] != shape(field)) reuse = false;
        const auto* residual = blocks ? (*residuals)[b] : localResidual;
        if (residual && !residual->isCompatibleWith(field.MX(), field.MY(), field.MZ(), nVar))
            throw std::runtime_error("GlobalDof residual workspace layout differs from its field.");
    }
    if (!reuse) {
        *this = {};
        rank_ = rank;
        size_ = size;
        components_ = nVar;
        localBlock_ = localBlockId;
        build(plan, blocks, localField);
    }

    // 仅借用当前调用的残差。几何不变不代表上次工作区地址仍可用。
    const auto residualFor = [&](int block) -> Residual& {
        Residual* residual = residuals ? (*residuals)[block] : localResidual;
        if (!residual) throw std::runtime_error("GlobalDof residual workspace is unavailable.");
        return *residual;
    };
    for (const auto& p : localPoints_) {
        const auto& residual=residualFor(p.block);
        auto* record=(p.slot.local ? local_ : outgoing_).data()+p.slot.offset;
        for (int v=0;v<nVar;++v) {
            const double value=residual.local(p.i,p.j,p.k,v);
            if(!std::isfinite(value))
                throw std::runtime_error("GlobalDof contributor produced a non-finite residual.");
            record[v]=value;
        }
    }
    if(!gather_.empty())backend->exchangeSlices(outgoing_,gather_,nVar,4111,incoming_);

    auto component=[&](Slot slot,int v)->double& {
        return (slot.local ? local_ : incoming_)[slot.offset+v];
    };
    std::size_t begin=0;
    for(const auto& row:ownedRows_) {
        for(int v=0;v<nVar;++v) {
            Math::CompensatedDot integral(0.);
            for(std::size_t k=begin;k<row.end;++k) {
                const auto& term=contributionsByRow_[k];
                integral.addProduct(term.weight,component(term.slot,v));
            }
            const double value=integral.dividedBy(row.volume);
            if(!std::isfinite(value))
                throw std::runtime_error("GlobalDof owner assembled a non-finite residual.");
            // 本行本分量已经消费完毕，其他行或分量都不读这些槽。
            for(std::size_t k=begin;k<row.end;++k)
                component(contributionsByRow_[k].slot,v)=value;
        }
        begin=row.end;
    }
    if(!scatter_.empty())backend->exchangeSlices(incoming_,scatter_,nVar,4112,outgoing_);

    for (const auto& p : localPoints_) {
        auto& residual = residualFor(p.block);
        const auto* record=(p.slot.local ? local_ : outgoing_).data()+p.slot.offset;
        for (int v = 0; v < nVar; ++v) {
            const double value = record[v];
            if (!std::isfinite(value))
                throw std::runtime_error("GlobalDof residual broadcast is non-finite.");
            residual.setGlobal(p.i, p.j, p.k, v, value);
        }
    }
}

void GlobalDofResidualAssembler::assemble(
        const HaloExchangePlan& plan,
        std::vector<MeshBlockField>& blocks,
        const std::vector<Residual*>& residuals,
        const Backend::CommunicationBackend* backend) {
    assembleImpl(plan, &blocks, &residuals, nullptr, nullptr, -1, backend);
}

void GlobalDofResidualAssembler::assemble(
        const HaloExchangePlan& plan,
        Field& localField,
        Residual& residual,
        int localBlockId,
        const Backend::CommunicationBackend* backend) {
    assembleImpl(plan, nullptr, nullptr, &localField, &residual,
                 localBlockId, backend);
}

} // namespace SF::Parallel
