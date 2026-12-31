/// @file SF_systemDescription.cpp
/// @brief Explain/IR 枚举的稳定字符串（WHAT/ORDER description formatting）。
///
/// 它们只服务 explain/diagnostic，不参与任何决策。

#include "SF_resolvedSimulationSystem.h"

namespace SF::System {

const ExecutableOperation* findExecutableOperation(
        const ExecutableEquationSystem& system, OperationStage stage) {
    const auto found = std::find_if(
        system.operations.begin(),system.operations.end(),
        [stage](const ExecutableOperation& operation) {
            return operation.stage == stage;
        });
    return found == system.operations.end() ? nullptr : &*found;
}

const char* toString(OperationStage stage) {
    switch (stage) {
        case OperationStage::Prepare: return "prepare";
        case OperationStage::FixedTimeStepBegin: return "fixed-time-step-begin";
        case OperationStage::IterationBegin: return "iteration-begin";
        case OperationStage::MomentumAssemble: return "momentum-assemble";
        case OperationStage::MomentumSolve: return "momentum-solve";
        case OperationStage::PressureBoundaryPrepare:
            return "pressure-boundary-prepare";
        case OperationStage::PressureAssemble: return "pressure-assemble";
        case OperationStage::PressureSolve: return "pressure-solve";
        case OperationStage::PressureUpdatePrepare:
            return "pressure-update-prepare";
        case OperationStage::VelocityCorrect: return "velocity-correct";
        case OperationStage::FluxCorrect: return "flux-correct";
        case OperationStage::CorrectionCommit: return "correction-commit";
        case OperationStage::RelaxationApply: return "relaxation-apply";
        case OperationStage::FluxConsistencyRestore:
            return "flux-consistency-restore";
        case OperationStage::ConvergenceEvaluate: return "convergence-evaluate";
        case OperationStage::IterationEnd: return "iteration-end";
        case OperationStage::StepCommit: return "step-commit";
    }
    return "unknown-operation-stage";
}

const char* toString(OperationCapability capability) {
    switch (capability) {
        case OperationCapability::PhysicalTimeCommit:return "physical.time.commit";
        case OperationCapability::LevelSetExecution: return "interface.levelSet";
        case OperationCapability::SparseLinearSolve:return "linear.sparse";
        case OperationCapability::EulerianTurbulenceExecution:return "eulerian.turbulence";
        case OperationCapability::ParticleExplicit: return "particle.explicit";
        case OperationCapability::ParticleDragSolve: return "particle.drag.solve";
        case OperationCapability::ScalarExplicit: return "scalar.explicit";
        case OperationCapability::StatePublication: return "state.publication";
        case OperationCapability::TemporalSynchronization: return "temporal.synchronization";
        case OperationCapability::ConservativeExplicit: return "conservative.explicit";
        case OperationCapability::SingleFluidTurbulenceClosure: return "singleFluid.turbulence.algebraicClosure";
        case OperationCapability::SingleFluidTurbulenceTransport: return "singleFluid.turbulence.physicalStepExplicit";
        case OperationCapability::PressureSchedule: return "pressure.schedule";
        case OperationCapability::FixedTimeIteration: return "pressure.fixedTimeIteration";
        case OperationCapability::MomentumPredictor: return "momentum.predictor";
        case OperationCapability::PressureCorrection: return "pressure.correction";
        case OperationCapability::PressureLinearSolve: return "pressure.linearSystem";
        case OperationCapability::ElectricLinearSolve: return "electric.linearSystem";
        case OperationCapability::MagneticLinearSolve: return "magnetic.linearSystem";
        case OperationCapability::ThermalLinearSolve: return "thermal.linearSystem";
        case OperationCapability::PressureBoundary: return "pressure.boundary";
        case OperationCapability::VelocityCorrection: return "velocity.correction";
        case OperationCapability::FluxCorrection: return "flux.correction";
        case OperationCapability::EulerianPhaseExecution: return "eulerian.phaseExecution";
        case OperationCapability::ImmersedConstraint: return "immersed.constraint";
    }
    return "unknown-operation-capability";
}

const char* toString(PhysicsTemplateKind kind) {
    switch (kind) {
        case PhysicsTemplateKind::SingleFluid: return "singleFluid";
        case PhysicsTemplateKind::HomogeneousMixture:
            return "homogeneousMixture";
        case PhysicsTemplateKind::OneFluidInterface: return "oneFluidInterface";
        case PhysicsTemplateKind::EulerianEulerian: return "eulerianEulerian";
    }
    return "unknown";
}

const char* toString(VariableLocation value) {
    switch (value) {
        case VariableLocation::EulerianCell: return "EulerianCell";
        case VariableLocation::EulerianFace: return "EulerianFace";
        case VariableLocation::EulerianEdge: return "EulerianEdge";
        case VariableLocation::BodyConstraint: return "BodyConstraint";
        case VariableLocation::SurfaceConstraint: return "SurfaceConstraint";
        case VariableLocation::LagrangianParticle: return "LagrangianParticle";
        case VariableLocation::SolidGlobal: return "SolidGlobal";
    }
    return "UnknownLocation";
}

const char* toString(OwnershipKind value) {
    switch (value) {
        case OwnershipKind::EulerianGlobalDof: return "EulerianGlobalDof";
        case OwnershipKind::CanonicalFace: return "CanonicalFace";
        case OwnershipKind::CanonicalEdge: return "CanonicalEdge";
        case OwnershipKind::ConstraintGlobalDof: return "ConstraintGlobalDof";
        case OwnershipKind::HostCell: return "HostCell";
        case OwnershipKind::SolidGlobalDof: return "SolidGlobalDof";
    }
    return "UnknownOwnership";
}

const char* toString(OriginKind value) {
    switch (value) {
        case OriginKind::BuiltinDefault: return "builtin-default";
        case OriginKind::BuiltinPreset: return "builtin-preset";
        case OriginKind::Model: return "model";
        case OriginKind::User: return "user";
        case OriginKind::Generated: return "generated";
    }
    return "unknown-origin";
}

const char* toString(ModificationKind value) {
    switch (value) {
        case ModificationKind::Add: return "add";
        case ModificationKind::Extend: return "extend";
        case ModificationKind::Replace: return "replace";
        case ModificationKind::Disable: return "disable";
    }
    return "unknown-modification";
}

const char* toString(TransformationState value) {
    switch (value) {
        case TransformationState::NotRegistered: return "not-registered";
        case TransformationState::RegisteredAndActive:
            return "registered-active";
        case TransformationState::RegisteredButNotApplicable:
            return "registered-not-applicable";
        case TransformationState::RegisteredButInvalid:
            return "registered-invalid";
        case TransformationState::Applied: return "applied";
    }
    return "unknown-transformation-state";
}



const char* toString(ResourceAccessMode value) {
    switch (value) {
        case ResourceAccessMode::Read: return "read";
        case ResourceAccessMode::Write: return "write";
        case ResourceAccessMode::ReadWrite: return "read-write";
    }
    return "unknown-access";
}

const char* toString(SynchronizationRequirement value) {
    switch (value) {
        case SynchronizationRequirement::None: return "none";
        case SynchronizationRequirement::ReadHalo: return "read-halo";
        case SynchronizationRequirement::WriteOwned: return "write-owned";
    }
    return "unknown-synchronization";
}

} // namespace SF::System
