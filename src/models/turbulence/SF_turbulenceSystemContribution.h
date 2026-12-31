#pragma once

/// @file SF_turbulenceSystemContribution.h
/// @brief Turbulence-owned mathematical equation contribution contract.

#include <string>
#include <optional>
#include <vector>

#include "core/system/SF_systemContribution.h"
#include "core/config/types/SF_turbulenceConfigTypes.h"

namespace SF::Turbulence {

struct SystemContributionSpec {
    std::string model;
    std::vector<std::string> phases;
    bool eulerian = false;
    /// @brief 完整 PhaseSystem 声明顺序；selected phases 可以是子集或不同顺序。
    std::vector<std::string> phaseOrder;
    bool stageConservativeTransport=false;
    /// @brief Stage 闭合使用的实际层流动力黏度；此选择必须显式传入。
    std::optional<double> laminarDynamicViscosity;
    double omegaFloor=1.0e-10;
    std::string closureDensity,closureVelocity;
    bool fixedVolumeTransport=false;
    std::string sharedVolumeFlux;
    /// @brief 控制层提供实际黏性项引用，不选择动量求解方法。
    std::optional<std::pair<std::string,std::string>> stressTarget;
    std::string viscosityOutput,viscosityEquation;
    /// 单流体亚格子闭合的无量纲模型常数和滤波宽度系数。仅在该模型贡献 WHAT 时使用。
    std::optional<double> cSmagorinsky,filterScale;
};

/// @brief 在已注册的守恒动量与总能量右端加入同一涡黏度的牵引、应力功和可选热流。
/// @param[in,out] contribution 仅添加模型常数和被替换算子的位置，不改动 HOW。
/// @param[in] registry 组成后、附加源与系数替换前的真实 WHAT，必须有一对匹配的牛顿流体散度。
/// @param[in] config 模型选择和反馈。关闭应力反馈不会移除分子应力功。
/// @param[in] cp 由热力学闭合给出的定压比热 [J/(kg K)]，只有热反馈需要。
void coupleConservative(System::SystemContribution& contribution,const System::EquationRegistry& registry,
                        const FDM::TurbulenceConfig& config,std::optional<double> cp);

void contribute(
    System::SystemContribution& system,
    const SystemContributionSpec& spec);

} // namespace SF::Turbulence
