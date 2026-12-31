/// @file SF_distributedRowMap.cpp
/// @brief GlobalDofId 到 owner 与分布式线性行号的独立映射。

#include "SF_distributedRowMap.h"

#include <algorithm>
#include <optional>
#include <stdexcept>

namespace SF::LinearAlgebra {
namespace {

// 失败返回空值，两个调用者分别在本次编号已有的全域 MIN 上共同拒绝，不在某个进程上单独抛出。
std::optional<State::WorkspaceLayout> rowLayout(const Field& field,int xyPlane) {
    try {return State::WorkspaceLayout(field,xyPlane);}
    catch(const std::runtime_error&) {return std::nullopt;}
}

} // namespace

FDM::DistributedIndexRange numberOwnedCells(
        const Field& field,int blockId,FDM::IExecutionRuntime& runtime,
        const std::vector<int>& cells,std::vector<std::int64_t>& global,int xyPlane) {
    const auto layout=rowLayout(field,xyPlane);
    const bool valid=layout && !cells.empty() &&
        std::all_of(cells.begin(),cells.end(),[&](int c){return c>=0 && c<layout->stride;});
    if(runtime.globalMinimum(valid?1.:0.)<.5)
        throw std::runtime_error("Distributed matrix numbering needs owned rows on every partition and valid slots in the selected block or xy plane.");
    const auto range=runtime.allocateDistributedIndices(static_cast<std::int64_t>(cells.size()));
    global.assign(layout->stride,-1);
    for(std::size_t i=0;i<cells.size();++i)
        global[cells[i]]=range.first+static_cast<std::int64_t>(i);
    runtime.synchronizeIdentifiers(field,blockId,global,xyPlane);
    return range;
}

std::int64_t referenceEntity(const Field& field,FDM::IExecutionRuntime& runtime,
        const std::vector<int>& cells,std::int64_t total,std::int64_t ordinal,int xyPlane) {
    const auto layout=rowLayout(field,xyPlane);
    const bool valid=layout && ordinal>=0 && ordinal<total && !cells.empty();
    constexpr auto invalid="Reference selection needs an active global ordinal and valid owned slots in the selected block or xy plane.";
    // 排序和定标使用原始网格的实体身份。仅在访问网格时恢复物理层偏移。
    if(!runtime.distributed()) {
        if(!valid || static_cast<std::size_t>(ordinal)>=cells.size())throw std::runtime_error(invalid);
        const int c=cells[static_cast<std::size_t>(ordinal)];
        if(c<0 || c>=layout->stride)throw std::runtime_error(invalid);
        return c+layout->firstCell();
    }

    // 各分区只排序自己的网格身份。按实体号二分，计数只包含规范持有者。
    std::vector<std::int64_t> entities;
    entities.reserve(cells.size());
    if(valid)for(int cell:cells) {
        if(cell<0 || cell>=layout->stride) {entities.clear();break;}
        int i,j,k;field.getIJK(cell+layout->firstCell(),i,j,k);
        entities.push_back(field.globalDofId(i,j,k));
    }
    if(!std::is_sorted(entities.begin(),entities.end()))std::sort(entities.begin(),entities.end());
    // 实体号非负。用原下界归约传播无效布局，所有分区在取上界和二分之前一致停止。
    auto left=runtime.globalMinimum(entities.empty()?std::int64_t{-1}:entities.front());
    if(left<0)throw std::runtime_error(invalid);
    auto right=runtime.globalMaximum(entities.back());
    while(left<right) {
        const auto mid=left+(right-left)/2;
        const std::int64_t count=std::upper_bound(entities.begin(),entities.end(),mid)-entities.begin();
        if(runtime.globalSum(count)>ordinal)right=mid;
        else left=mid+1;
    }
    return left;
}

} // namespace SF::LinearAlgebra
