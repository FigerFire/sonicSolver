#pragma once
/// @file SF_captureSupport.h
/// @brief 在 PLIC 来源组之间传播正占位排液的共同否决，平面与空间各保留原始来源号。
#include "core/interfaces/SF_executionRuntime.h"
#include <algorithm>
#include <cstdint>
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 先取含未选气体的正气量连通片，再只报告其中仍在候选集的来源组。
/// @param[in] runtime 全体分区以相同次序进入两次整数并集。第一次为空时一致返回。
/// @param[in] owned 本区规范格，每个真实格恰好由一个分区读取。
/// @param[in] positive 已传播的正气量片最小格号加一，纯液为零。
/// @param[in] candidate 只读查询。返回本轮仍可捕获的来源号（最小格号加一），不在候选集返回零。
/// @return 全局有序、无重复的额外否决来源号。来源组是正气量片的子集，故一次传播已闭合。
/// @details 本约束仅防止拆走同一排液片的一部分，不合并不同来源的体积、尺寸或点记录。
template<class Candidate>
std::vector<std::int64_t> jointlyBlocked(FDM::IExecutionRuntime& runtime,const std::vector<int>& owned,
                                         const std::vector<std::int64_t>& positive,Candidate candidate) {
    using Id=std::int64_t;
    const auto gather=[&](std::vector<Id>& ids) {
        std::sort(ids.begin(),ids.end());
        ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
        runtime.globalIdentifierUnion(ids);
    };
    std::vector<Id> excluded;
    for(int c:owned)if(positive[c] && !candidate(c))excluded.push_back(positive[c]);
    gather(excluded);
    if(excluded.empty())return {};
    std::vector<Id> veto;
    for(int c:owned)if(positive[c] && std::binary_search(excluded.begin(),excluded.end(),positive[c]))
        if(const Id label=candidate(c))veto.push_back(label);
    gather(veto);
    return veto;
}

} // namespace SF::SolverAlgorithm
