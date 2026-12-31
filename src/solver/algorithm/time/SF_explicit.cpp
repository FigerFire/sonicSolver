/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.07.11-----------*/

/// @file SF_explicit.cpp
/// @brief 显式时间离散的 stage 数学与临时状态管理。
///
/// Data flow:
///   State_n + dt + stageIndex -> RHS
///       -> Euler/SSPRK3/RK4 stage combination -> published stage state
///
/// Stage 顺序由调用方控制；本文件不拥有 global timestep loop 或 clock。

#include "solver/algorithm/time/SF_explicit.h"

#include "methods/numerics/structured/SF_structured.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::Time::Explicit {
using SolverAlgorithm::PatchWorkspace;
namespace {

bool usesExplicitTableau(State::UpdatePolicy policy) {
    return policy == State::UpdatePolicy::Explicit
        || policy == State::UpdatePolicy::BoundedExplicit
        || policy == State::UpdatePolicy::HamiltonJacobi;
}

void applyScalarStage(ScalarField& scalar,
                      const std::vector<double>& q0,
                      const std::vector<double>& rhs,
                      double coeff,
                      double dt) {
    if (q0.size() != scalar.values().size() || rhs.size() != q0.size()) {
        throw std::runtime_error("integrated scalar stage size mismatch.");
    }
    for (size_t n = 0; n < q0.size(); ++n) {
        scalar.values()[n] = q0[n] + coeff * dt * rhs[n];
    }
}

// 保留原来先计算 dt / divisor、再按阶段顺序加权的浮点求值顺序。
double finalIncrement(const std::array<std::vector<double>, 3>& history, size_t index, double current,
                      const std::array<double,4>& weights, double scale) {
    return scale * (weights[0] * history[0][index]
                  + weights[1] * history[1][index]
                  + weights[2] * history[2][index]
                  + weights[3] * current);
}

void validateRegistered(const State::IntegratedVariable& variable,
                        const char* stage) {
    const auto& bounds = variable.descriptor.bounds;
    for (double value : variable.value->values()) {
        if (!std::isfinite(value)) {
            throw std::runtime_error(
                "Transported variable '" + variable.descriptor.name
                + "' is non-finite after " + stage + ".");
        }
        if (bounds.enabled && (value < bounds.lower || value > bounds.upper)) {
            throw std::runtime_error(
                "Transported variable '" + variable.descriptor.name
                + "' violates bounds after " + stage
                + "; multi-block integration does not clamp it.");
        }
    }
}

void snapshotRegistered(State::VariableRegistry& registry,
                        const Field& field,
                        std::vector<ScalarRKStorage>& storage) {
    registry.validateFor(field);
    storage.resize(registry.size());
    for (size_t n = 0; n < registry.size(); ++n) {
        const auto policy =
            registry.variables()[n].descriptor.updatePolicy;
        if (usesExplicitTableau(policy)) {
            storage[n].q0 = registry.variables()[n].value->values();
        }
    }
}

void captureRegisteredRHS(const State::VariableRegistry& registry,
                          std::vector<ScalarRKStorage>& storage,
                          int stage, bool saveHistory) {
    if (storage.size() != registry.size())
        throw std::runtime_error("Transported-variable registry changed during RK4.");
    for (size_t n = 0; n < registry.size(); ++n) {
        const auto& variable = registry.variables()[n];
        if (!usesExplicitTableau(variable.descriptor.updatePolicy)) continue;
        if (!variable.rhs || variable.rhs->size() != storage[n].q0.size()
            || variable.value->values().size() != storage[n].q0.size())
            throw std::runtime_error("Registered scalar RK4 size mismatch: " + variable.descriptor.name);
        if (saveHistory) storage[n].history.at(stage) = *variable.rhs;
    }
}

void applyRegisteredRK4(State::VariableRegistry& registry,
                        const std::vector<ScalarRKStorage>& storage,
                        const System::CompiledTimeRecipe& recipe,
                        int stage, double dt, const char* label) {
    const auto weights = recipe.finalWeights();
    const double scale = dt / recipe.finalDivisor();
    for (size_t n = 0; n < registry.size(); ++n) {
        const auto& variable = registry.variables()[n];
        if (!usesExplicitTableau(variable.descriptor.updatePolicy)) continue;
        const auto& saved = storage[n];
        if (stage < recipe.historyCount()) {
            applyScalarStage(*variable.value, saved.q0, saved.history.at(stage),
                             recipe.stage(stage).incrementWeight, dt);
        } else {
            auto& values = variable.value->values();
            for (size_t i = 0; i < values.size(); ++i)
                values[i] = saved.q0[i] + finalIncrement(
                    saved.history, i, (*variable.rhs)[i], weights, scale);
        }
        validateRegistered(variable, label);
    }
}

size_t storageIndex(const Field& field, int i, int j, int k, int v) {
    return (((size_t)k * field.MY() + (size_t)j) * field.MX() + (size_t)i)
        * (size_t)field.NVar() + (size_t)v;
}

void snapshotField(const Field& field, std::vector<double>& dst) {
    dst.assign((size_t)field.MX() * field.MY() * field.MZ()
               * (size_t)field.NVar(), 0.0);
    Math::forFluidInterior(field, [&](int i, int j, int k) {
        for (int v = 0; v < field.NVar(); ++v) {
            dst[storageIndex(field, i, j, k, v)] = field(i, j, k, v);
        }
    });
}

void snapshotRHS(const Field& field, Residual& residual,
                 std::vector<double>& dst) {
    dst.assign((size_t)field.MX() * field.MY() * field.MZ()
               * (size_t)field.NVar(), 0.0);
    Math::forFluidInterior(field, [&](int i, int j, int k) {
        for (int v = 0; v < field.NVar(); ++v) {
            dst[storageIndex(field, i, j, k, v)] =
                Math::spatialResidual(field, residual, i, j, k, v);
        }
    });
    residual.finishSpatialRead();
}

void applyStage(Field& field,
                const std::vector<double>& q0,
                const std::vector<double>& kn,
                double coeff,
                double dt) {
    Math::forFluidInterior(field, [&](int i, int j, int k) {
        for (int v = 0; v < field.NVar(); ++v) {
            const size_t idx = storageIndex(field, i, j, k, v);
            field(i, j, k, v) = q0[idx] - coeff * dt * kn[idx];
        }
    });
}

void applyFinalRK4(Field& field, Residual& residual, const RKStorage& storage,
                   double dt, const System::CompiledTimeRecipe& recipe) {
    const auto weights = recipe.finalWeights();
    const double scale = dt / recipe.finalDivisor();
    Math::forFluidInterior(field, [&](int i, int j, int k) {
        for (int v = 0; v < field.NVar(); ++v) {
            const size_t idx = storageIndex(field, i, j, k, v);
            const double rhs = Math::spatialResidual(field, residual, i, j, k, v);
            field(i, j, k, v) = storage.q0[idx]
                - finalIncrement(storage.history, idx, rhs, weights, scale);
        }
    });
    residual.finishSpatialRead();
}

void applySSPStage(Field& field, Residual& residual, const std::vector<double>& q0,
                   const System::TimeStage& stage, double dt) {
    Math::forFluidInterior(field, [&](int i, int j, int k) {
        for (int v = 0; v < field.NVar(); ++v) {
            const size_t idx = storageIndex(field, i, j, k, v);
            const double rhs = Math::spatialResidual(field, residual, i, j, k, v);
            const double euler = field(i, j, k, v) - dt * rhs;
            field(i, j, k, v) = stage.baseWeight * q0[idx] + stage.incrementWeight * euler;
        }
    });
    residual.finishSpatialRead();
}

void applyRegisteredSSPStage(
        State::VariableRegistry& registry,
        const std::vector<ScalarRKStorage>& storage,
        double baseWeight,
        double eulerWeight,
        double dt,
        const char* label) {
    for (size_t n = 0; n < registry.size(); ++n) {
        const auto& variable = registry.variables()[n];
        if (!usesExplicitTableau(variable.descriptor.updatePolicy)) continue;
        auto& values = variable.value->values();
        if (!variable.rhs || storage[n].q0.size() != values.size()
            || variable.rhs->size() != values.size()) {
            throw std::runtime_error(
                "multi-block SSP-RK3 storage mismatch for '"
                + variable.descriptor.name + "'.");
        }
        for (size_t id = 0; id < values.size(); ++id) {
            const double euler = values[id] + dt * (*variable.rhs)[id];
            values[id] = baseWeight * storage[n].q0[id]
                + eulerWeight * euler;
        }
        validateRegistered(variable, label);
    }
}

State::VariableRegistry* registryFor(
        Field& field,
        const std::vector<Field*>& fields,
        State::StateBundle& state,
        FDM::IEquationSystemCoupling* equationSystem) {
    if (equationSystem) {
        if (auto* registry = equationSystem->variables(field)) return registry;
    }
    if (fields.size() == 1 && !state.transported.empty()) {
        return &state.transported;
    }
    return nullptr;
}

} // namespace

void forwardEuler(Field& field, Residual& residual, double dt) {
    Math::applyDivergence(field,residual,dt);
    field.invalidateThermodynamicCache();
}

void begin(Workspace& workspace,
           const std::vector<Field*>& fields,
           State::StateBundle& state,
           const System::CompiledTimeRecipe& recipe,
           FDM::IEquationSystemCoupling* equationSystem) {
    if (workspace.active) {
        throw std::runtime_error("Explicit workspace is already active.");
    }
    if (recipe.topology() != FDM::TimeTopology::ExplicitStages
        || recipe.stageCount() <= 0) {
        throw std::runtime_error(
            "Time::Explicit requires an ExplicitStages time recipe.");
    }
    // Provider stage count is checked before publishing any stage state.
    const int providerStages=recipe.backend()==System::ExplicitStageBackend::ForwardEuler ? 1
        : recipe.backend()==System::ExplicitStageBackend::SSPRK3 ? 3
        : recipe.backend()==System::ExplicitStageBackend::ClassicalRK4 ? 4 : 0;
    recipe.requireProviderStages(providerStages);
    workspace.recipe = recipe;
    workspace.nextStage = 0;
    workspace.rhsReady = false;
    workspace.patches.resize(fields.size());
    if (recipe.backend() != System::ExplicitStageBackend::ForwardEuler) {
        for (size_t n = 0; n < fields.size(); ++n) {
            if (!fields[n]) continue;
            snapshotField(*fields[n], workspace.patches[n].q0);
            if (auto* registry = registryFor(
                    *fields[n], fields, state, equationSystem)) {
                snapshotRegistered(
                    *registry, *fields[n], workspace.patches[n].registered);
            }
        }
    }
    workspace.active = true;
}

void evaluateRHS(Workspace& workspace,int stageIndex,const std::vector<Field*>& fields,
        std::vector<PatchWorkspace>& workspaces,State::StateBundle& state,const AssembleRHS& assemble) {
    if (!workspace.active || workspace.nextStage!=stageIndex || workspace.rhsReady)
        throw std::runtime_error("Flow RHS phase outside its active stage.");
    assemble(fields,workspaces,state.time+workspace.recipe.stage(stageIndex).abscissa*state.dt);
    workspace.rhsReady=true;
}

void executeStage(
        Workspace& workspace,
        int stageIndex,
        const std::vector<Field*>& fields,
        std::vector<PatchWorkspace>& workspaces,
        State::StateBundle& state,
        FDM::IEquationSystemCoupling* equationSystem,
        const AssembleRHS& assembleRHS,
        const Publish& publish,
        const Validate& validate) {
    const int count = workspace.recipe.stageCount();
    if (!workspace.active || stageIndex != workspace.nextStage
        || stageIndex < 0 || stageIndex >= count) {
        throw std::runtime_error(
            "Explicit stage execution is inactive, out of range, or out of order.");
    }
    auto& storage = workspace.patches;
    if (fields.size() != storage.size() || fields.size() != workspaces.size())
        throw std::runtime_error("Explicit stage patch count differs from its step snapshot.");

    const auto& recipe = workspace.recipe;
    const auto& stage = recipe.stage(stageIndex);
    if (!workspace.rhsReady)
        assembleRHS(fields, workspaces, state.time + stage.abscissa * state.dt);
    workspace.rhsReady = false;

    const char* label = nullptr;
    const char* checkpoint = nullptr;
    if (recipe.backend() == System::ExplicitStageBackend::ForwardEuler) {
        label = "Euler final";
        checkpoint = "Q after Euler update";
        for (size_t n = 0; n < fields.size(); ++n) {
            Field* field = fields[n];
            if (!field) continue;
            forwardEuler(*field, workspaces[n].residual, state.dt);
            if (auto* registry = registryFor(*field, fields, state, equationSystem)) {
                registry->validateFor(*field);
                for (const auto& variable : registry->variables()) {
                    if (!usesExplicitTableau(variable.descriptor.updatePolicy)) continue;
                    // 一阶更新只读同一分量的旧值，可直接原位更新。
                    applyScalarStage(*variable.value, variable.value->values(), *variable.rhs,
                                     stage.incrementWeight, state.dt);
                    validateRegistered(variable, label);
                }
            }
        }
    } else if (recipe.backend() == System::ExplicitStageBackend::SSPRK3) {
        static constexpr const char* labels[] = {
            "SSP-RK3 stage 1", "SSP-RK3 stage 2", "SSP-RK3 final"};
        label = checkpoint = labels[stageIndex];
        for (size_t n = 0; n < fields.size(); ++n) {
            Field* field = fields[n];
            if (!field) continue;
            applySSPStage(*field, workspaces[n].residual, storage[n].q0, stage, state.dt);
            field->invalidateThermodynamicCache();
            if (auto* registry = registryFor(*field, fields, state, equationSystem))
                applyRegisteredSSPStage(*registry, storage[n].registered, stage.baseWeight,
                                        stage.incrementWeight, state.dt, label);
        }
    } else {
        static constexpr const char* labels[] = {
            "RK4 stage 2", "RK4 stage 3", "RK4 stage 4", "RK4 final"};
        static constexpr const char* checkpoints[] = {
            "Q after RK4 stage 2 update", "Q after RK4 stage 3 update",
            "Q after RK4 stage 4 update", "Q after RK4 final update"};
        label = labels[stageIndex];
        checkpoint = checkpoints[stageIndex];
        const bool saveHistory = stageIndex < recipe.historyCount();
        // 在任何块改写 Q 前，所有块都已完成 RHS。末次组合直接读当前残差和独立的标量 RHS。
        for (size_t n = 0; n < fields.size(); ++n) {
            Field* field = fields[n];
            if (!field) continue;
            if (saveHistory)
                snapshotRHS(*field, workspaces[n].residual, storage[n].history.at(stageIndex));
            if (auto* registry = registryFor(*field, fields, state, equationSystem))
                captureRegisteredRHS(*registry, storage[n].registered, stageIndex, saveHistory);
        }
        if (stageIndex == 0) validate(fields, "RK4 stage 1");

        for (size_t n = 0; n < fields.size(); ++n) {
            Field* field = fields[n];
            if (!field) continue;
            if (saveHistory)
                applyStage(*field, storage[n].q0, storage[n].history.at(stageIndex),
                           stage.incrementWeight, state.dt);
            else
                applyFinalRK4(*field, workspaces[n].residual, storage[n], state.dt, recipe);
            field->invalidateThermodynamicCache();
            if (auto* registry = registryFor(*field, fields, state, equationSystem))
                applyRegisteredRK4(*registry, storage[n].registered, recipe, stageIndex, state.dt, label);
        }
    }

    publish(fields, checkpoint);
    validate(fields, label);
    ++workspace.nextStage;
    if (workspace.nextStage == count) workspace.active = false;
}

} // namespace SF::Time::Explicit
