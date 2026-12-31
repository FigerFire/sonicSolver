#pragma once

/// @file SF_equationComposition.h
/// @brief Case-level model identifiers and equation composition input.
///
/// @par 接口约定
/// 由配置物性计算热容或导热系数，所得系数供方程使用。此处不更新流场。

#include "types/SF_sutherland.h"
#include <optional>
#include <string>
#include <memory>
#include <map>
#include <limits>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace SF {

struct ThermoDynamicsSelection {
    std::string equationOfState;
    std::string thermo;
    std::string transport;
    double constantDensity = 0.0;
};

/// @brief 归一化后冻结的物理闭合；kernel 投影不是另一个可编辑物性来源。
struct ThermophysicalContract {
    ThermoDynamicsSelection selection;
    double gamma = std::numeric_limits<double>::quiet_NaN();
    double gasConstant = std::numeric_limits<double>::quiet_NaN();
    double dynamicViscosity = 0.0;
    double prandtl = 0.72;
    bool native = false;
    std::string source;
    std::map<std::string,std::string> provenance;
    std::optional<SutherlandLaw> sutherland;
    [[nodiscard]] double cv() const { return gasConstant/(gamma-1.0); }
    [[nodiscard]] double cp() const { return gamma*gasConstant/(gamma-1.0); }
    [[nodiscard]] double conductivity() const { return dynamicViscosity*cp()/prandtl; }
    void validate() const {
        if (!std::isfinite(dynamicViscosity)||dynamicViscosity<0.0||!std::isfinite(prandtl)||prandtl<=0.0)
            throw std::runtime_error(source+": const transport requires finite mu>=0 and Pr>0.");

        if (selection.equationOfState=="perfectGas") {
            if (!std::isfinite(gamma)||gamma<=1.0||!std::isfinite(gasConstant)||gasConstant<=0.0)
                throw std::runtime_error(source+": perfectGas requires finite gamma>1 and R>0.");
            if (!std::isfinite(cp())||!std::isfinite(cv())||!std::isfinite(conductivity()))
                throw std::runtime_error(source+": derived cp/cv/k must be finite.");
        } else if (selection.equationOfState=="rhoConst") {
            if (!std::isfinite(selection.constantDensity)||selection.constantDensity<=0.0)
                throw std::runtime_error(source+": rhoConst requires finite rho>0.");
        } else throw std::runtime_error(source+": unknown equationOfState '"+selection.equationOfState+"'.");
        if (!selection.thermo.empty()&&selection.thermo!="hConst")
            throw std::runtime_error(source+": Unsupported caloric provider '"+selection.thermo+"'; implemented: hConst.");
        if(selection.transport=="sutherland") {
            if(!sutherland || !(sutherland->As>0.) || !(sutherland->Ts>=0.) ||
               !std::isfinite(sutherland->Ts) || selection.equationOfState!="perfectGas" ||
               selection.thermo!="hConst" || dynamicViscosity!=sutherland->viscosity(300.))
                throw std::runtime_error(source+": Sutherland needs perfectGas, hConst, As>0 and Ts>=0");
        } else if(sutherland || (!selection.transport.empty() && selection.transport!="const"))
            throw std::runtime_error(source+": invalid transport selection '"+selection.transport+"'");
    }
};

/// HOW 在哪个载流动量版本上做一次守恒的气体表示转换。
enum class GasTransferStage { ProjectedVelocity, PredictedMomentum };

struct EquationCompositionConfig {
    /// Solution membership is independent of mathematical role and dependency activation.
    bool stateDeclared = false;
    std::vector<std::string> solutionVariables;
    std::string stateSelectionOrigin;
    std::vector<std::string> equations;
    std::string algorithm;
    /// @brief 普通速度压力预制使用的显式 WHAT 引用。
    std::string predictorEquation;
    int outerCorrectors = 1;
    int pressureCorrectors = 1;
    std::optional<GasTransferStage> gasTransferStage;
    int nonOrthogonalCorrectors = 0;

};

} // namespace SF
