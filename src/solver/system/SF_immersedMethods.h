#pragma once
/// @file
/// @brief Immutable selected IBM mathematical/storage implementation; no runtime routing.
#include "core/interfaces/SF_immersedSystem.h"
#include "SF_methodObjects.h"
namespace SF::System {
struct CompiledImmersedContract {
    FDM::IBMForcingAlgorithm algorithm;
    FDM::IBMEnforcement enforcement;
    FDM::IBMConstraintSupport support;
    FDM::IBMSolidModel solid;
    FDM::IBMRepresentation representation;
    FDM::IBMRigidMotionMode rigidMotionMode;
    FDM::IBMSurfaceNormalization surfaceNormalization;
    TargetKind kind;
    std::string equation;
    std::string target;
    std::vector<CompiledMathRef> members;
    FDM::ImmersedFluidPort fluid;
};
/// @brief 注册已有 impulse/projection/KKT 实现，不创建第二个 timestep。
void addImmersedMethods(ProviderRegistry& registry);
/// @brief 编译期检查 forcing/约束需要的守恒动量端口。
void validateImmersedComposition(const RawEquationSystem& raw);
/// @brief 校验 bound IBM port 与已冻结数学/STATE/method 来自同一实现。
void validateImmersedBindings(const CompiledSolvePlan& plan,const FDM::IImmersedSystem* system);
}
