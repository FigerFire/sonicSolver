#pragma once

/// @file SF_observer.h
/// @brief 求解器结构化消息与显式末阶段面通量选择和限制系数的只读观测接口。
///
/// @par 接口约定
/// 接收宿主发出的求解消息。消息回调可记录或显示进度，不承担提交物理步的职责。

#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace SF { class Field; }

namespace SF::FDM {

/// @brief 一个节点在本次对流求值中实际相邻的物理点间面数与其中采用中心候选的面数。
/// @details 只计两端都在物理网格内的连接。三维笛卡尔节点最多有六个这样的邻面。
struct FaceSelectionCount {
    unsigned char physical=0;
    unsigned char central=0;
};

/// @brief 单块末阶段面观测。数组按 patch->getIdx 索引，数值仍由求解工作区持有。
/// @details 只允许在 outputStep 已提交且下一步尚未开始时同步读取。stageIndex 从零起，
/// rhsTime 为该次右端求值时刻 [s]，与该步物理输出时刻可以不同。初始帧没有观测。
/// 启用保正时两个无量纲标量分别是相邻面的通量与状态限制系数最小值，无约束时为 1。
/// 启用中心候选时记录选面计数，独立于保正限制。仅发布已启用的数组。
struct LastStageConvectionView {
    const Field* patch = nullptr;
    int outputStep = 0;
    int stageIndex = -1;
    double rhsTime = 0.;
    std::weak_ptr<const std::vector<double>> fluxTheta;
    std::weak_ptr<const std::vector<double>> stateTheta;
    std::weak_ptr<const std::vector<FaceSelectionCount>> selection;
};

/// @brief 求解器结构化消息类别。
enum class SolverMessageKind {
    Setup,
    StateClosure,
    TimeStep,
    Warning,
    Fatal
};

/// @brief 求解器向终端、GUI 或测试发送的值对象消息。
struct SolverMessage {
    SolverMessageKind kind = SolverMessageKind::Setup;
    std::string topic;
    std::string detail;
    int step = 0;
    double time = 0.0;
    double dt = 0.0;
};

/// @brief 求解器消息观察者接口。
class ISolverObserver {
public:
    virtual ~ISolverObserver() = default;
    virtual void onSolverMessage(const SolverMessage& message) = 0;
};

/// @brief 用可调用对象实现的观察者适配器。
class FunctionObserver final : public ISolverObserver {
public:
    explicit FunctionObserver(std::function<void(const SolverMessage&)> sink)
        : sink_(std::move(sink)) {}

    void onSolverMessage(const SolverMessage& message) override {
        if (sink_) sink_(message);
    }

private:
    std::function<void(const SolverMessage&)> sink_;
};

} // namespace SF::FDM
