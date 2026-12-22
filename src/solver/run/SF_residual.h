#pragma once

/// @file SF_residual.h
/// @brief 已冻结残差的采样、范数、归一化和停止判据；不更新物理量。
///
/// @par 接口约定
/// 计划解释器按树执行已绑定操作，循环停止由残差或信号决定。执行位置和采样可用性不同，应按本轮真实发布的残差判断。
#include "SF_planExecutor.h"
#include <map>

namespace SF::Run {
/// @brief 每个Loop调用自己的评价历史；Pending不是零残差或收敛。
class ResidualEvaluation {
public:
    using Revisions=std::map<System::OpId,std::size_t>;
    ResidualEvaluation(const System::SolvePlanNode&,const OpRegistry&,const ExecutionContext&);
    /// @brief 返回是否进入循环。允许入口判断时，尚未产生的样本或缺少前后两次的增量需要先执行循环体。
    bool enter(const Revisions&);
    /// @brief 比较循环前后的产生者代次并评价本轮残差；返回 true 表示还需迭代，过期或缺失样本报错。
    bool continueIteration(const Revisions& before,const Revisions& after,int iteration);
    /// @brief 记录退出原因，达到上限但未收敛时按该循环的 failOnMaximum 设置处理。
    void finish(int iterations,bool converged) const;
private:
    struct Metric {
        std::vector<double> previous;
        double initial=0;
        bool initialized=false;
    };
    const System::SolvePlanNode& loop_;
    const OpRegistry& operations_;
    const ExecutionContext& execution_;
    std::vector<Metric> metrics_;
    bool evaluate(std::size_t,int);
    bool sampleValid(std::size_t,const Revisions&) const;
};
}
