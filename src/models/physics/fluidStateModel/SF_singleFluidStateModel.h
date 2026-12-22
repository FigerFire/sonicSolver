/// @file SF_singleFluidStateModel.h
/// @brief 定义单流体守恒分量布局以及从守恒态到热力学量的映射。
///
/// @par 接口约定
/// 先由活动状态模型查询密度、动量、能量的分量布局，再用相同顺序的守恒数组求热力学闭合。能量反演服务于给定压力或温度的状态构造。

#pragma once

#include "SF_fluidStateModel.h"
#include "SF_EOS.h"
#include "core/config/types/SF_sutherland.h"

#include <cmath>
#include <optional>
#include <stdexcept>

namespace SF::Physics::FluidStateModel {

class SingleFluidStateModel final : public Model {
public:
    explicit SingleFluidStateModel(
        EOS::ModelPtr eos,
        double dynamicViscosity=0.0,
        double thermalConductivity=0.0,
        std::optional<SutherlandLaw> sutherland=std::nullopt);
    bool variableTransport() const override { return sutherland_.has_value(); }

    Family family() const override { return Family::SingleFluid; }
    const State::StateLayout& layout() const override { return layout_; }
    const std::vector<Variable>& primaryVariables() const override { return variables_; }
    int densityVariableCount() const override { return 1; }
    int momentumIndex(int component) const override { return 1 + component; }
    int energyIndex() const override { return 4; }

    ThermodynamicState close(
        const double* q,
        int count) const override;

    EulerState closeEuler(const double* q, int count) const override;

    double totalEnergyFromPressure(
        const double* q,
        int count,
        double pressure) const override;

    double totalEnergyFromTemperature(
        const double* q,
        int count,
        double temperature) const override;
    /// @brief 单流体由活动 EOS 反演密度与比内能，按本模型布局把全局 U、p、T 写入完整 Q。
    void conservativeFromVelocityPT(const std::array<double,3>& velocity,
        double pressure, double temperature, double* conserved, int count) const override;
    std::optional<double> perfectGasGamma() const override;

private:
    ThermodynamicState closeSingleFluid(const double* q, int count) const;
    EOS::ModelPtr eos_;
    std::optional<SutherlandLaw> sutherland_;
    double dynamicViscosity_=0.0;
    double thermalConductivity_=0.0;
    std::vector<Variable> variables_;
    State::StateLayout layout_;

    static double totalEnergyFromThermo(
        const double* q,
        int count,
        const EOS::State& thermo);
    static void requireEnergyInput(const double* q,int count);
};

} // namespace SF::Physics::FluidStateModel
