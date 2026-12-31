#pragma once

/// @file SF_iteration.h
/// @brief Physical-time transient base and solution-relaxation arithmetic.
///
/// @par 接口约定
/// 旧物理时间层与上一轮迭代值分别使用。固定时间求解中只能从同一步基值构造候选值；松弛使用上一迭代值。

#include "core/state/SF_distributedField.h"
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 借用实际视图保存数值快照；无时钟、发布或数学刷新。
inline void snapshotValues(const State::DistributedFieldView& view,std::vector<double>& values) {
    values.resize((size_t)view.geometry->TotalSize()*view.components);
    for(int cell=0;cell<view.geometry->TotalSize();++cell)
        for(int c=0;c<view.components;++c)values[(size_t)c*view.geometry->TotalSize()+cell]=view.read(cell,c);
}


/// @brief 将本轮算出的时间增量加到同一个物理步基值上，避免把每轮迭代当成新时间步。
inline double fixedTimeCandidate(double physicalPrevious,
                                 double temporalIncrementAtIterate) {
    return physicalPrevious+temporalIncrementAtIterate;
}

/// @brief 在上一迭代值和候选值之间作线性松弛，factor 为一时返回候选值。
inline double relaxSolution(double previousIterate,double candidate,
                            double factor) {
    if (factor==1.0) return candidate;
    return previousIterate+factor*(candidate-previousIterate);
}

} // namespace SF::SolverAlgorithm
