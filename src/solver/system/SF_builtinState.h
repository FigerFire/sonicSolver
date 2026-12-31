#pragma once

/// @file SF_builtinState.h
/// @brief Solver-owned catalog of ordinary physical variables. Models still declare
/// their requirements; users declare only new variables, initialization and boundaries.
///
/// @par 接口约定
/// 编译结果保存已选择的状态、算子或时间系数；消费者按其身份及调用位置读取，不从模型名称重新推断运行顺序。
#include "core/system/SF_stateRegistry.h"
#include "core/system/SF_stateViews.h"
#include "core/system/SF_solveProgram.h"

namespace SF::System {
inline constexpr const char* velocityProducer="closure.thermodynamicVelocity";

/// @brief Typed entries prevent field-name heuristics in composition and cell loops.
enum class BuiltinState {
    Density, Momentum, TotalEnergy, Velocity, Pressure, Temperature,
    Enthalpy, FaceFlux, VolumeFraction, TurbulentEnergy, SpecificDissipation,
    DynamicViscosity, KinematicViscosity, ThermalConductivity
};

/// @brief A catalog declaration has no execution/solver-family identity.
StateSymbol builtinState(BuiltinState variable);

/// Known metadata is independent of the active case and has no runtime storage.
class BuiltinStateCatalog {
public:
    BuiltinStateCatalog();
    bool contains(std::string_view id) const;
    const StateSymbol& at(std::string_view id) const;
    /// Activate only a requested base symbol; explicit module metadata wins.
    void require(StateRegistry& active,std::string_view id) const;
    /// Writable solution metadata; dependency metadata remains a closure/view.
    StateSymbol solution(std::string_view id) const;
    FormulaExpr expression(std::string_view id) const {return at(id).expression();}
private:
    std::vector<StateSymbol> symbols_;
};

/// HOW requests its base target, never qualified/versioned symbols or algorithms.
void requireTargetStates(StateRegistry& active,const ExecutionScope& scope);

} // namespace SF::System
