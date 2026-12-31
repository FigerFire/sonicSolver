/// @file SF_pipeline.cpp
/// @brief 按边界集合调度 algebraic 或 ILW 重建闭合。

#include "SF_pipeline.h"
#include "core/system/SF_equationIR.h"

#include <stdexcept>

namespace SF::Boundary {

Pipeline::Pipeline(Services services, const std::vector<System::BoundaryClosureContract>& closures)
    : services_(services) {
    using System::BoundaryStep;
    const System::BoundaryClosureContract* selected = nullptr;
    for (const auto& closure : closures) {
        if (!closure.needsImmersedPort()) continue;
        if (selected) throw std::runtime_error("An immersed boundary port cannot bind multiple reconstruction closures.");
        selected = &closure;
    }
    if (bool(selected) != bool(services_.immersed))
        throw std::runtime_error("Boundary preparation requires matching closure and reconstruction port.");
    if (selected && selected->publishesSamples()!=bool(services_.immersed->stencilBoundary()))
        throw std::runtime_error("Boundary storage publication does not match the compiled stencil contract.");
    order_ = selected ? selected->order : std::vector<BoundaryStep>{BoundaryStep::Physical, BoundaryStep::Halo};
}

void Pipeline::bindNormalExtension(Field& field,const std::array<int,3>& offset,
                                   const std::array<int,3>& size,int depth) {
    if(!services_.physical || !services_.runtime || extendedPatch_ || services_.immersed ||
       depth<1 || depth>field.NG() || depth>services_.conservativeHaloDepth)
        throw std::invalid_argument("Normal extension requires one bound physical block with the compiled halo depth.");
    using Index=std::array<int,3>;
    const Index n{field.NX(),field.NY(),field.NZ()};
    const int g=field.NG();
    const auto& bc=services_.physical->definitions();
    // 对相交的物理面逐轴核实三条原始量边界。通信边和未激活的空方向不能充当延拓依据。
    std::vector<std::array<unsigned char,3>> mask(field.TotalSize());
    bool valid=true;
    const auto mark=[&](const auto& conditions,unsigned bit) {
        for(const auto& law:conditions) if(law.type!=EMPTY)
            forBoundarySettingPoints(field,law,[&](int i,int j,int k,int axis) {
                const int global=offset[axis]+(Index{i,j,k}[axis]-g);
                auto& tag=mask[field.getIdx(i,j,k)][axis];
                if((global!=0 && global!=size[axis]-1) || (tag&bit))valid=false;
                tag|=bit;
            });
    };
    mark(bc.density,1);mark(bc.velocity,2);mark(bc.pressure,4);
    Index pad{};
    for(int a=0;a<3;++a)if(Math::isDirectionActiveIndex(a))pad[a]=depth;
    for(int k=g-pad[2];k<g+n[2]+pad[2];++k)
        for(int j=g-pad[1];j<g+n[1]+pad[1];++j)
            for(int i=g-pad[0];i<g+n[0]+pad[0];++i) {
                const Index point{i,j,k};
                Index source=point;
                int outside=0;
                for(int d=0;d<3;++d) {
                    const int local=point[d]-g;
                    if(local<0 || local>=n[d])++outside;
                    const auto global=static_cast<std::int64_t>(offset[d])+local;
                    // 只投影出全域的轴。切向落在相邻区的坐标保留在本区 halo 中。
                    if(global<0)source[d]=g-offset[d];
                    else if(global>=size[d])source[d]=g+(size[d]-1-offset[d]);
                }
                if(!outside) {
                    const auto& tag=mask[field.getIdx(i,j,k)];
                    for(int d=0;d<3;++d)if(pad[d]) {
                        const int global=offset[d]+(point[d]-g);
                        if((global==0 || global==size[d]-1) && tag[d]!=7)valid=false;
                    }
                } else if(outside<=2 && point!=source)normalExtension_.push_back({source,point});
            }
    if(!services_.runtime->globalMinimum(std::int64_t(valid)))
        throw std::invalid_argument("Normal extension requires exactly one rho, U and p zeroGradient trace on each active real exterior face.");
    extendedPatch_=&field;
}

void Pipeline::synchronize() {
    if (!services_.runtime) {
        throw std::runtime_error(
            "BoundaryPipeline requires ExecutionRuntime for halo freshness.");
    }
    services_.runtime->prepare({
        "boundary pipeline halo",
        {Execution::readHalo(
            "conservative", services_.conservativeHaloDepth)}});
}

Pipeline::Revisions Pipeline::conservativeRevisions(State::StateBundle& state) {
    Revisions revisions;
    for (const auto* view : state.distributed.select("conservative", State::HaloSyncStage::None)) {
        revisions.emplace_back(view->blockId, state.distributed.generation("conservative", view->blockId));
    }
    return revisions;
}

void Pipeline::prepareInitial(State::StateBundle& state) {
    prepare(state.patches, state.time, 0.0);
    initialPreparation_ = InitialPreparation{&state, state.time, state.step, conservativeRevisions(state)};
}

void Pipeline::prepareStepStart(State::StateBundle& state) {
    if (initialPreparation_) {
        const auto& initial = *initialPreparation_;
        bool reusable = initial.current && initial.state == &state && initial.time == state.time
            && initial.step == state.step && initial.revisions == conservativeRevisions(state);
        initialPreparation_.reset();
        // Every rank must agree before any rank bypasses the boundary halo exchange.
        if (services_.runtime->distributed()) {
            reusable = services_.runtime->globalMinimum(std::int64_t(reusable)) != 0;
        }
        if (reusable) return;
    }
    prepare(state.patches, state.time, 0.0);
}

void Pipeline::prepare(const std::vector<Field*>& fields,
                       double time, double dt) {
    if (initialPreparation_) initialPreparation_->current = false;
    using System::BoundaryStep;
    for (const auto step : order_) {
        switch (step) {
        case BoundaryStep::Physical:
            if (services_.physical) {
                if(!services_.runtime)throw std::runtime_error("Physical boundary publication requires ExecutionRuntime");
                if (services_.physical->readsConservativeHalo()) synchronize();
                for (Field* field : fields)
                    if (field) services_.physical->apply(*field);
                // 物理边界闭合也写真实格点。先前为模板准备的 halo 不能代表写入后的状态。
                // 各区在同一位置发布，即使某区没有外壁，下一次 COPY 也要读取相邻区的边界迹。
                services_.runtime->finalize({"physical boundary state",{Execution::writeOwned("conservative")}});
            }
            break;
        case BoundaryStep::Halo:
            synchronize();
            if(extendedPatch_) {
                if(fields.size()!=1 || fields.front()!=extendedPatch_)
                    throw std::logic_error("Normal extension is bound to another partition.");
                auto& q=*fields.front();
                // 域内 COPY 已包含交线的最终值。两个物理法向都越界时只写一次共同迹。
                for(const auto& [s,t]:normalExtension_)
                    for(int v=0;v<q.NVar();++v)q(t[0],t[1],t[2],v)=q(s[0],s[1],s[2],v);
            }
            for(auto* field:fields) if(field) field->copyPeriodicState();
            break;
        case BoundaryStep::Reconstruct:
            services_.immersed->apply(fields, time, dt);
            // Readers across the seam need the freshly reconstructed Ghost state.
            for(auto* field:fields) if(field) field->copyPeriodicState();
            break;
        case BoundaryStep::Publish:
            services_.runtime->finalize({"immersed boundary state", {Execution::writeOwned("conservative")}});
            break;
        case BoundaryStep::ReplicaHalo:
            if (services_.synchronizeAfterImmersed) synchronize();
            break;
        }
    }
    for (Field* field : fields) {
        if (field) field->invalidateThermodynamicCache();
    }
}

} // namespace SF::Boundary
