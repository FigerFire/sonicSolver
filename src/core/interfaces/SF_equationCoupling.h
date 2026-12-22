#pragma once

/// @file SF_equationCoupling.h
/// @brief 附加方程、界面跳跃与主 Navier–Stokes 方程的耦合接口。
///
/// @par 接口约定
/// 分开调用步准备、RHS 装配和压力校正准备。重初始化使用自己的伪时间阶段，物理时间继续由宿主提交。

#include "core/field/SF_field.h"
#include "core/residual/SF_residual.h"
#include "SF_transportModel.h"
#include "core/state/SF_state.h"

#include <vector>

namespace SF::FDM {

/// @brief 沿结构正方向单个面的已知压力跳跃。
struct InterfacePressureJump {
    bool crossesInterface = false;
    double fractionFromLeft = 0.0;
    double targetRightMinusLeft = 0.0;
};

/// @brief 与具体压力算法无关的锐界面压力跳跃查询接口。
class IInterfaceJumpCondition {
public:
    virtual ~IInterfaceJumpCondition() = default;
    virtual InterfacePressureJump pressureJump(
        const Field& field, int i, int j, int k, int axis) const = 0;
};

/// Native interface operations own geometry and pseudo-time workspace, never a physical clock.
class ILevelSetOperations {
public:
    virtual ~ILevelSetOperations()=default;
    virtual void validateAdvection(int order,double epsilon,double power,bool csf,bool ghostFluid,double sigma,double width) const=0;
    /// @brief 开始一次界面重初始化，保存本轮伪时间计算需要的参考状态。
    virtual void beginReinitialization(int order,double pseudoDt,double epsilon,
                                     double power,double signFactor)=0;
    /// @brief 返回供重初始化使用的参考字段视图，不转移其物理存储。
    virtual State::DistributedFieldView referenceView()=0;
    /// @brief 执行一个已安排的重初始化阶段；不提交新的物理时间。
    virtual void reinitializeStage()=0;
    /// @brief 将当前界面几何提供给下游曲率或压力跳跃等消费者。
    virtual void publishGeometry(double physicalDt)=0;
};

/// @brief 附加方程系统与主 NS 方程的窄耦合生命周期。
class IEquationSystemCoupling {
public:
    virtual ~IEquationSystemCoupling() = default;
    virtual void beginStep(Field&, double) {}
    virtual void prepareRHS(Field&, double) {}
    virtual void assembleRHS(Field&, Residual&, double) {}
    virtual void preparePressureCorrection(Field&) {}
    virtual void commitStep(Field&, double) {}

    virtual void beginStep(const std::vector<Field*>& fields, double dt) {
        for (Field* field : fields) if (field) beginStep(*field, dt);
    }

    virtual void prepareRHS(const std::vector<Field*>& fields, double dt) {
        for (Field* field : fields) if (field) prepareRHS(*field, dt);
    }

    virtual void assembleRHS(const std::vector<Field*>& fields,
                             const std::vector<Residual*>& residuals,
                             double dt) {
        if (fields.size() != residuals.size()) {
            throw std::runtime_error("equation coupling patch/workspace size mismatch.");
        }
        for (size_t index = 0; index < fields.size(); ++index) {
            if (fields[index] && residuals[index]) {
                assembleRHS(*fields[index], *residuals[index], dt);
            }
        }
    }

    virtual void preparePressureCorrection(
            const std::vector<Field*>& fields) {
        for (Field* field : fields) {
            if (field) preparePressureCorrection(*field);
        }
    }

    virtual void commitStep(const std::vector<Field*>& fields, double dt) {
        for (Field* field : fields) if (field) commitStep(*field, dt);
    }

    /// @brief 借用此 patch 的附加输运变量登记表；空指针表示没有该端口。
    virtual State::VariableRegistry* variables(Field&) { return nullptr; }

    /// @brief 借用可选的输运系数及边界端口，以当前 patch 为作用域。
    virtual const ITransportModel* transportModel(const Field&) const {
        return nullptr;
    }

    /// @brief 取得供压力操作读取的界面跳跃条件；没有该模型时可为空。
    virtual const IInterfaceJumpCondition* interfaceJumpCondition(
            const Field&) const {
        return nullptr;
    }
};

} // namespace SF::FDM
