#pragma once
/// @file SF_interfaceSamples.h
/// @brief 逐规范格或规范面采样的归集与自然号排序。二维、三维的同一记录服务。
#include "core/interfaces/SF_executionRuntime.h"
#include "core/interfaces/SF_log.h"
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <vector>

namespace SF::SolverAlgorithm {
/// @brief 将已接受区间的定长样本送至日志进程。各区必须同序调用，含本区无采样面的情形。
/// @param[in,out] keys,samples 本区唯一实体键及每键 columns 个实数，分布式归集后就地更换为接收记录。
/// @return 日志进程按键升序访问的行下标，其余进程返回空序列。不修改场或按面合并值。
inline std::vector<std::size_t> sampleOrder(FDM::IExecutionRuntime& runtime,std::vector<std::int64_t>& keys,
                                     std::vector<double>& samples,int columns) {
    if(runtime.distributed())runtime.routeEntities(std::vector<int>(keys.size(),-1),columns,keys,samples);
    if(!SF::logFromThisProcess())return {};
    std::vector<std::size_t> order(keys.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto a,auto b){return keys[a]<keys[b];});
    return order;
}
} // namespace SF::SolverAlgorithm
