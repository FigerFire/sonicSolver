#pragma once
/// @file SF_turbulenceConfigTypes.h
/// @brief 湍流模型选择与常数配置值对象。

#include "core/state/SF_valueTypes.h"

#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::FDM {
/// @brief 从一对守恒应力和总能量散度共同编译的涡黏度贡献。模型只借用数值，不选择输运方法。
struct EddyTransport {
    bool stress=false; ///< 牵引与应力功同时用 μ+μ_t。
    std::optional<double> heatPerViscosity; ///< 若有热反馈，为 c_p/Pr_t [J/(kg K)]。
};

/// @brief 湍流模型大类。
enum class TurbulenceFamily { None, RAS, LES, DNS };

/// @brief 具体湍流模型。
enum class TurbulenceModelKind {
    None,
    kEpsilon,
    kOmegaSST,
    Smagorinsky,
    DNS
};

/// @brief 湍流输运标量的初值和边界输入。
struct TurbulenceScalarConfig {
    std::vector<BCSetting<double>> kInitial;
    std::vector<BCSetting<double>> epsilonInitial;
    std::vector<BCSetting<double>> omegaInitial;
    std::vector<BCSetting<double>> kBoundary;
    std::vector<BCSetting<double>> epsilonBoundary;
    std::vector<BCSetting<double>> omegaBoundary;
};

/// @brief 湍流模型常数。
struct TurbulenceCoefficients {
    double cMu = 0.09;
    double c1 = 1.44;
    double c2 = 1.92;
    double sigmaK = 1.0;
    double sigmaEpsilon = 1.3;
    double betaStar = 0.09;
    double beta1 = 0.075;
    double gamma1 = 5.0 / 9.0;
    double a1 = 0.31;
    double sigmaOmega1 = 0.5;
    double cSmagorinsky = 0.17;
    double filterScale = 1.0;
    double kFloor = 1.0e-10;
    double epsilonFloor = 1.0e-10;
    double omegaFloor = 1.0e-10;
};

/// @brief 完整湍流配置值对象。
struct TurbulenceConfig {
    bool enabled = false;
    bool stageConservativeTransport = false;
    bool fixedVolumeTransport = false;
    std::string sharedVolumeFlux;
    /// @brief 受力方程和已有黏性项 occurrence，由控制层解析。
    std::string stressEquation,stressOccurrence;
    /// @brief 逻辑输出可另命名，原模型数组的存储键保持独立。
    std::string viscosityOutput,viscosityEquation;
    std::string closureDensity,closureVelocity;
    double laminarDynamicViscosity = 0.0;
    TurbulenceFamily family = TurbulenceFamily::None;
    TurbulenceModelKind model = TurbulenceModelKind::None;
    std::vector<std::string> phaseNames;
    std::vector<std::string> wallPatches;
    double turbulentPrandtl = 0.9;
    bool coupleMomentum = true;
    /// 既有守恒量方程缺省只含分子热流。分相能量和定容 SST 的既有契约缺省请求热反馈。
    std::optional<bool> coupleEnergy;
    TurbulenceScalarConfig scalars;
    TurbulenceCoefficients coefficients;
    /// @return 与方程声明和运行对象共用的模型类型。停用时返回 None，活动家族与模型不匹配时报告错误。
    TurbulenceModelKind selectedModel() const;
};
/// @brief 转换湍流大类到稳定日志字符串。
/// @param family 强类型湍流大类。
/// @return 稳定字符串。
inline const char* toString(TurbulenceFamily family) {
    switch (family) {
        case TurbulenceFamily::None: return "None";
        case TurbulenceFamily::RAS: return "RAS";
        case TurbulenceFamily::LES: return "LES";
        case TurbulenceFamily::DNS: return "DNS";
    }
    return "None";
}
/// @brief 转换具体湍流模型到稳定日志字符串。
/// @param model 强类型模型枚举。
/// @return 稳定字符串。
inline const char* toString(TurbulenceModelKind model) {
    switch (model) {
        case TurbulenceModelKind::None: return "None";
        case TurbulenceModelKind::kEpsilon: return "kEpsilon";
        case TurbulenceModelKind::kOmegaSST: return "kOmegaSST";
        case TurbulenceModelKind::Smagorinsky: return "Smagorinsky";
        case TurbulenceModelKind::DNS: return "DNS";
    }
    return "None";
}

inline TurbulenceModelKind TurbulenceConfig::selectedModel() const {
    if(!enabled)return TurbulenceModelKind::None;
    using Kind=TurbulenceModelKind;
    if(family==TurbulenceFamily::RAS && model==Kind::kEpsilon) {
        for(double sigma:{coefficients.sigmaK,coefficients.sigmaEpsilon})
            if(!(sigma>0.) || !std::isfinite(sigma) || !std::isfinite(1./sigma))
                throw std::invalid_argument("kEpsilon diffusion requires positive finite sigmaK and sigmaEpsilon with representable reciprocals.");
    }
    if((family==TurbulenceFamily::RAS && (model==Kind::kEpsilon || model==Kind::kOmegaSST)) ||
       (family==TurbulenceFamily::LES && model==Kind::Smagorinsky) ||
       (family==TurbulenceFamily::DNS && model==Kind::DNS))return model;
    throw std::invalid_argument(std::string("Turbulence ")+toString(family)+"/"+toString(model)+
        " has no matching equation and storage contract. RAS requires kEpsilon or kOmegaSST, LES requires Smagorinsky, DNS requires DNS.");
}
} // namespace SF::FDM

