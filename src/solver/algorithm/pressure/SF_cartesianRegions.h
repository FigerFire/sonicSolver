#pragma once
/// @file SF_cartesianRegions.h
/// @brief 同向直角网格上无向面邻接的局部合并和跨块整数标签传播。整块用六邻域，单平面用四邻域。
#include "core/interfaces/SF_executionRuntime.h"
#include "core/state/SF_distributedField.h"
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace SF::SolverAlgorithm {
/// @brief 一次几何或材料版本的连通片，借用网格、规范格列表和执行服务。不登记物理场。
/// @details 判据仅在构造期间读取。入图点或边变化后须重新构造，不得把标签当成持久实体号。
struct CartesianRegions {
    std::vector<int> parent; ///< 规范格到本区根的映射，非本区规范格或未入图为 −1。
    std::vector<std::int64_t> labels; ///< 未入图为零。传播前只保证各本地根持有本片最小正标签。
    std::vector<std::pair<int,int>> shared; ///< 第一个格属于本区，第二个格是相接的异地副本。

    /// @param[in] mesh,block,runtime,owned 固定同向非周期块、块号、运行服务和持有格，生命周期覆盖本图。
    /// @param[in] xyPlane −1 表示整块槽号，非负值表示真实 xy 层及 MX*MY 紧凑槽号。轴向至少一层外区。
    /// @param[in] globalCell 返回非负唯一全域格号，格号加一可用 int64 表示。只在本区持有格调用。
    /// @param[in] present 判断规范格是否入图。
    /// @param[in] connected 以 (c,t,axis,sign) 判定无向边，须排除域外及未入图邻点 t。
    /// @details 判据所读状态和标记已按同一时刻 COPY。只合并本地持有者，跨块边等到 propagate 时处理。
    template<class GlobalCell,class Present,class Connected>
    CartesianRegions(const Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                     const std::vector<int>& owned,int xyPlane,GlobalCell globalCell,Present present,Connected connected)
        :parent(State::WorkspaceLayout(mesh,xyPlane).stride,-1),labels(parent.size()),
         mesh_(mesh),block_(block),runtime_(runtime),owned_(owned),xyPlane_(xyPlane) {
        for(int c:owned_)if(present(c)) {
            parent[c]=c;
            labels[c]=std::int64_t(globalCell(c))+1;
        }
        const auto root=[&](int c) {
            while(c!=parent[c]) {
                parent[c]=parent[parent[c]];
                c=parent[c];
            }
            return c;
        };
        const int stride[]{1,mesh.MX(),mesh.MX()*mesh.MY()};
        const int axes=xyPlane<0?3:2;
        for(int c:owned_)if(parent[c]>=0) {
            for(int axis=0;axis<axes;++axis)for(int sign:{-1,1}) {
                const int t=c+sign*stride[axis];
                // 本地无向边仅在正侧合并一次。跨区边的两侧都需保留，才能双向传播最小标签。
                if((sign<0 && parent[t]>=0) || !connected(c,t,axis,sign))continue;
                if(parent[t]<0)shared.emplace_back(c,t);
                else {
                    int p=root(c),q=root(t);
                    if(labels[q]<labels[p])std::swap(p,q);
                    parent[q]=p;
                }
            }
        }
        for(int c:owned_)if(parent[c]>=0)parent[c]=root(c);
    }

    /// @brief 将本区各根的最小正标签传播到全片，写回 labels。全体分区同序调用。
    /// @details 默认标签为格号加一。传播前可按数学判据调整各根的正标签。收到非正标签则共同拒绝。
    void propagate() {
        if(runtime_.distributed()) {
            double status;
            do {
                for(int c:owned_)if(parent[c]>=0)labels[c]=labels[parent[c]];
                runtime_.synchronizeIdentifiers(mesh_,block_,labels,xyPlane_);
                bool changed=false,invalid=false;
                for(const auto& edge:shared) {
                    auto& value=labels[parent[edge.first]];
                    const auto adjacent=labels[edge.second];
                    if(adjacent<=0)invalid=true;
                    else if(adjacent<value) {value=adjacent;changed=true;}
                }
                // 在域内没有本地贡献的进程也需同步退出，不能只看本区标签是否稳定。
                status=runtime_.globalMaximum(invalid?2.:changed?1.:0.);
                if(status==2.)throw std::runtime_error("Missing positive region label on a shared connected face");
            } while(status>0.);
        } else if(!shared.empty()) {
            throw std::runtime_error("Serial connected face has an endpoint outside the local region graph");
        }
        // 并行末轮已发布各根的最终值。串行也将根标签展开到每个规范格。
        for(int c:owned_)if(parent[c]>=0)labels[c]=labels[parent[c]];
    }
private:
    const Field& mesh_;
    int block_;
    FDM::IExecutionRuntime& runtime_;
    const std::vector<int>& owned_;
    int xyPlane_;
};
} // namespace SF::SolverAlgorithm
