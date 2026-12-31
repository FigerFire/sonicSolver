#pragma once

/// @file SF_transportModel.h
/// @brief 黏性、湍流及界面物性向求解器提供的统一输运闭合接口。
///
/// @par 接口约定
/// 调用方在所需阶段读取输运系数，并在准备阶段施加输运边界。使用系数的一方不得隐式推进输运场。

#include "core/field/SF_field.h"
#include "core/state/SF_valueTypes.h"

#include "SF_scalarEquationData.h"
#include <array>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::FDM {

/// @brief 原位两标量输运的局部物理闭合；无dt、无状态写回或时间循环。
struct TransportCellClosure {
    double density=0;
    std::array<double,2> values{},source{},diffusionWeight{};
    double crossDiffusion=0;
};
/// @brief 借用原模型数组/边界定律；数值遍历、离散及dt写回属于solver。
struct OnceStepTransportData {
    std::array<std::vector<double>*,2> variables{};
    const std::vector<double>* eddyViscosity=nullptr;
    std::array<const std::vector<BCSetting<double>>*,2> boundary{};
    std::array<double,2> floors{};
    double molecularViscosity=0;
    bool molecularDiffusion=false;
    std::function<TransportCellClosure(const Field&,int,int,int)> cellClosure;
};
class ITransportModel {
public:
    virtual ~ITransportModel() = default;
    /// @brief 把模型的输运场边界准备到与给定流场相容的状态，输出在模型持有的数组中。
    virtual void applyBoundary(const Field& field) = 0;
    /// @brief 刷新代数闭合，不积分输运变量。
    virtual void refreshClosure(const Field&) {
        throw std::runtime_error("Transport model has no algebraic closure publication port.");
    }
    /// @brief optional原位两标量端口；空端口不授权数值推进。
    virtual OnceStepTransportData onceStepTransport() { return {}; }
    /// @brief 按当前节点、场及分子黏度返回黏性装配使用的动力黏度，单位 Pa·s。
    virtual double dynamicViscosity(const Field& field,
                                    int i, int j, int k,
                                    double laminarMu) const = 0;

    /// @brief 以节点分子热导率 [W/(m K)] 为基值，返回本模型贡献后的热导率。未贡献热流的模型保持原值。
    virtual double thermalConductivity(const Field&,int,int,int,double molecular) const {return molecular;}

    /// @brief 是否已连接可供守恒黏性消费者读取的阶段发布。
    virtual bool hasStageViscosityPublication() const { return false; }

    /// @brief 只提供指定 stage 的闭合，不积分输运未知量。
    virtual std::vector<std::string> stageScalarTargets() const {return {};}
    /// @brief 按目标符号取得本次标量输运所借用的端口；缺少对应实现时不能推进目标。
    virtual ScalarEquationData stageScalarData(const Field&,const std::string&) const {
        throw std::runtime_error("Transport model has no stage scalar boundary port.");
    }
    /// @brief 输运/闭合前需要新鲜 halo 的模型自管字段。
    virtual std::vector<std::string> distributedReadFields() const {
        return {};
    }
    /// @brief 输运/闭合及边界处理会写入的模型自管字段。
    virtual std::vector<std::string> distributedWriteFields() const {
        return {};
    }
    /// @brief 上述模型 stencil 的实际 halo 深度；由模型而非注册点声明。
    virtual int distributedHaloDepth() const { return 0; }
};

} // namespace SF::FDM
