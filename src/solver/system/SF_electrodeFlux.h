#pragma once
/// @file SF_electrodeFlux.h
/// @brief 逐物理侧编译电极接触、质量通量及法速等式。数值表达只读实际面电流，不管理场和时间。
#include "core/config/types/SF_immiscible.h"
#include <array>
#include <cmath>
#include <optional>

namespace SF::System {
struct ExecutableEquationSystem;
struct CompiledNumericalSystem;

/// @brief 电荷产率、可选的一阶面释放律与对角关系 rho_g u_out = -m_in 的编译结果。
/// @details 系数从最终 WHAT 的独立子式求值，符号已经包含反应方向。外向为正，
///          禁止预先形成 K/rho_g 后再乘 j，保留先质量后体积的计算顺序。
struct CompiledGasInlet {
    double signedYield; ///< 面电流密度到入域质量通量的有符号系数 [kg/C]。
    double density;     ///< 法速方程的正对角 [kg/m³]。
    std::optional<FDM::InterfacePatch::FaradaicInlet::SurfaceStorage> storage;
    /// @return j_out [A/m²] 对应的生成质量通量 [kg/(m² s)]。电荷积分 [C] 对应总生成质量 [kg]。
    double mass(double outward) const {return signedYield*outward;}
    /// @return 外向电流密度 [A/m²] 对应的生成质量通量。以 valid 累积方向、有限性和下溢检查。
    double production(double outward,bool& valid) const {
        const double g=mass(outward);
        valid=valid && std::isfinite(g) && (outward==0.?g==0.:g>0.);
        return g;
    }
    /// @return 非负质量通量 [kg/(m² s)] 所需的外向法速 [m/s]。直接入口和暂存入口共用同一密度。
    double speed(double rate,bool& valid) const {
        const double u=-rate/density;
        valid=valid && std::isfinite(u) && (rate==0.?u==0.:u<0.);
        return u;
    }
    /// @param[in] outward 直接产气的外向电流密度 [A/m²]。真零对应停产，非零必须产生可表示的正入域质量和体积。
    /// @param[in,out] valid 累积各面可用性，反向、非有限或下溢均置假。由调用层在发布前统一拒绝。
    /// @return 外向法速 [m/s]。失败时保留计算值，不作补零或取绝对值。
    double normal(double outward,bool& valid) const {
        return speed(production(outward,valid),valid);
    }
    /// @return 由当前面密度 [kg/m²] 求进入流体的释放质量通量 [kg/(m² s)]。仅暂存端子可调用。
    double release(double inventory,bool& valid) const {
        const double rate=inventory/storage.value().residenceTime;
        valid=valid && std::isfinite(rate) && (inventory==0.?rate==0.:rate>0.);
        return rate;
    }
};
using GasInletLaws=std::array<std::optional<CompiledGasInlet>,6>;

/// @brief 从最终电极方程提取接触层和产气系数。直接定流对应的法速在此求值，定势面与含暂存的入口由执行时的状态决定。
/// @param[in] system 已经合并用户项并完成变换的方程与状态表。
/// @param[in,out] numerical 写入导电边界、气口面系数以及定流时投影所读的固定速度，不修改原始输入。
void compileElectrodeFluxes(const ExecutableEquationSystem& system,CompiledNumericalSystem& numerical);
} // namespace SF::System
