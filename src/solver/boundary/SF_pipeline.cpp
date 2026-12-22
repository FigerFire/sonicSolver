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
                if (services_.physical->readsConservativeHalo()) synchronize();
                for (Field* field : fields)
                    if (field) services_.physical->apply(*field);
            }
            break;
        case BoundaryStep::Halo:
            synchronize();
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
