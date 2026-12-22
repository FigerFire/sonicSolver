#pragma once

/// @file SF_fluidStateModel.h
/// @brief 可变守恒状态布局与热力学闭合的核心契约。
///
/// @par 接口约定
/// 先由活动状态模型查询密度、动量、能量的分量布局，再用相同顺序的守恒数组求热力学闭合。能量反演服务于给定压力或温度的状态构造。

#include "SF_stateLayout.h"

#include <array>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::Physics::FluidStateModel {

/// @brief 已实现与预留的方程组族；枚举存在不代表已有可运行实现。
enum class Family {
    SingleFluid,
    HomogeneousMultiphase,
    LowMachSingleFluid,
    OneFluidCLSVOF,
    CompressiblePhaseMass,
    FiveEquation,
    EulerianEulerian
};

struct Variable {
    std::string name;
    int phase = -1;
    int species = -1;
};

struct ThermodynamicState {
    double density = 0.0;
    std::array<double, 3> velocity{0.0, 0.0, 0.0};
    double internalEnergyDensity = 0.0;
    double pressure = 0.0;
    double temperature = 0.0;
    double soundSpeed = 0.0;
    double dynamicViscosity = 0.0;
    double thermalConductivity = 0.0;
    std::vector<double> phaseMass;
    std::vector<double> volumeFraction;
};

/// @brief Euler flux data, without phase arrays or transport work.
struct EulerState {
    double density, pressure, soundSpeed;
    std::array<double, 3> velocity;
};

/// @brief Equation 层向 Field 和算法层提供的方程组接口。
class Model {
public:
    virtual ~Model() = default;
    virtual Family family() const = 0;
    virtual const State::StateLayout& layout() const = 0;
    /// @brief 返回本模型的有序守恒分量描述。对 conserved 数组的取样必须使用同一顺序。
    virtual const std::vector<Variable>& primaryVariables() const = 0;
    /// @brief 给出密度类守恒分量数；单个总密度和多个分相质量不可互换。
    virtual int densityVariableCount() const = 0;
    /// @brief 将物理动量方向映射到守恒数组的分量索引。
    virtual int momentumIndex(int component) const = 0;
    /// @brief 给出总能量在本模型守恒数组中的分量位置。
    virtual int energyIndex() const = 0;
    /// @brief 读取一个节点的守恒分量并返回热力学状态，输入数组仍由调用者管理。
    virtual ThermodynamicState close(const double* conserved,
                                     int variableCount) const = 0;
    /// @brief 从一个守恒节点提取 Euler 通量所需的密度、速度、压力与声速，未实现该能力时报告错误。
    virtual EulerState closeEuler(const double*, int) const {
        throw std::runtime_error("Selected FluidStateModel does not implement Euler flux data.");
    }
    /// @brief 给定守恒量中的密度和动量及目标压力，反演总能量密度，供边界或初值组装写回。
    virtual double totalEnergyFromPressure(const double*, int, double) const {
        throw std::runtime_error(
            "This FluidStateModel/EOS does not implement fixed-density pressure inversion.");
    }
    /// @brief 对支持该反演的闭合模型，按给定温度返回与当前密度和动量相容的总能量密度。
    virtual double totalEnergyFromTemperature(const double*, int, double) const {
        throw std::runtime_error(
            "This FluidStateModel/EOS does not implement fixed-density temperature inversion.");
    }
    /// @brief 用物理量生成完整守恒态。分量位置、密度反演和附加量闭合由活动模型负责。
    /// @param[in] velocity 全局笛卡尔速度，单位 m/s。
    /// @param[in] pressure 静压，单位 Pa。
    /// @param[in] temperature 温度，单位 K。
    /// @param[out] conserved 调用者提供的 variableCount() 个槽。无法确定任一分量时抛错。
    /// @param[in] count 输出数组的分量数。
    virtual void conservativeFromVelocityPT(const std::array<double,3>& velocity,
            double pressure, double temperature, double* conserved, int count) const {
        throw std::runtime_error("FluidStateModel does not implement full U,p,T to conservative state inversion.");
    }
    /// @brief 返回现有特征高阶通量可消费的 PerfectGas gamma；其他 EOS 显式拒绝。
    /// @brief 变物性闭合要求从当前节点热力状态读取分子黏度。
    virtual bool variableTransport() const { return false; }
    virtual std::optional<double> perfectGasGamma() const { return std::nullopt; }
    int variableCount() const {
        return static_cast<int>(primaryVariables().size());
    }
};

} // namespace SF::Physics::FluidStateModel
