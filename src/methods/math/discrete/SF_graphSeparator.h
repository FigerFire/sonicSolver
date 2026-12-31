#pragma once
/// @file SF_graphSeparator.h
/// @brief 从对称稀疏图的有序顶点构造与执行设备无关的内部块和公共分隔点。

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace SF::Math {

/// @brief 原行号到“内部块依次排列、分隔点最后排列”的双射。
/// @details 每块内部按稳定标识升序。offset 有块数加二项，最后一个区间是分隔点集。
struct GraphSeparator {
    std::vector<int> number,offset;

    /// @param[in] keys 每个原始行唯一的非负实体标识，原始行的排列可以随并行布局改变。
    /// @param[in] lengths,columns 完整行的非零项数及按行串接的零基原始列号。必须双边对称、显式含对角。
    /// @param[in] parts 固定内部块数。若切割将产生空块则报告实际缺少的内部自由度。
    /// @return 不同内部块间没有直接边的分割。零系数也按给定的结构边参加分割。
    static GraphSeparator cut(const std::vector<std::int64_t>& keys,const std::vector<int>& lengths,
                              const std::vector<std::int64_t>& columns,int parts) {
        constexpr int limit=std::numeric_limits<int>::max();
        if (keys.empty() || keys.size()>limit || columns.size()>limit || lengths.size()!=keys.size() ||
            parts<2 || static_cast<std::size_t>(parts)>keys.size() || parts>limit-2)
            throw std::invalid_argument("Graph split requires at least two parts and at least one row per part.");
        const int n=static_cast<int>(keys.size());
        std::vector<int> order(n),first(keys.size()+1),adjacent(columns.size());
        std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int a,int b){return keys[a]<keys[b];});
        for(int i=0; i<n; ++i) {
            if(keys[order[i]]<0 || (i && keys[order[i-1]]==keys[order[i]]))
                throw std::invalid_argument("Missing or duplicate stable graph vertex.");
            if(lengths[i]<1 || lengths[i]>static_cast<int>(columns.size())-first[i])
                throw std::invalid_argument("Invalid lengths of sparse graph rows.");
            first[i+1]=first[i]+lengths[i];
            for(int k=first[i]; k<first[i+1]; ++k) {
                if(columns[k]<0 || columns[k]>=n)throw std::invalid_argument("Vertex index outside graph.");
                adjacent[k]=static_cast<int>(columns[k]);
            }
            const auto a=adjacent.begin()+first[i], b=adjacent.begin()+first[i+1];
            std::sort(a,b);
            if(std::adjacent_find(a,b)!=b || !std::binary_search(a,b,i))
                throw std::invalid_argument("Duplicate sparse column or missing explicit diagonal.");
        }
        if(static_cast<std::size_t>(first.back())!=columns.size())
            throw std::invalid_argument("Wrong nonzero count for sparse graph.");
        for(int i=0; i<n; ++i)for(int k=first[i];k<first[i+1];++k) {
            const int j=adjacent[k];
            if(!std::binary_search(adjacent.begin()+first[j],adjacent.begin()+first[j+1],i))
                throw std::invalid_argument("Schur elimination requires a structurally symmetric sparse matrix.");
        }

        // 每个连通分量先从最小键找远端，再从该端点分层。层内同距按键，消除输入列顺序的影响。
        std::vector<int> distance(n,-1),component,block(n,-1);
        const auto label=[&](int seed) {
            component.clear();
            component.push_back(seed);
            distance[seed]=0;
            int far=seed;
            for(std::size_t i=0;i<component.size();++i) {
                const int v=component[i];
                if(distance[v]>distance[far] || (distance[v]==distance[far] && keys[v]<keys[far]))far=v;
                for(int k=first[v];k<first[v+1];++k)if(distance[adjacent[k]]<0) {
                    distance[adjacent[k]]=distance[v]+1;
                    component.push_back(adjacent[k]);
                }
            }
            return far;
        };
        std::int64_t ordinal=0;
        for(const int start:order)if(block[start]<0) {
            const int end=label(start);
            for(const int v:component)distance[v]=-1;
            label(end);
            std::sort(component.begin(),component.end(),[&](int a,int b){
                return distance[a]!=distance[b]?distance[a]<distance[b]:keys[a]<keys[b];
            });
            for(const int v:component)block[v]=static_cast<int>((ordinal++)*parts/n);
        }
        // 把每条跨块边中初始块号较大的一端放入分隔集，第二次遍历前不改动原分组。
        GraphSeparator result;
        result.number.resize(n);
        result.offset.assign(parts+2,0);
        for(const int i:order) {
            int group=block[i];
            for(int k=first[i];k<first[i+1];++k)if(block[adjacent[k]]<block[i])group=parts;
            result.number[i]=group;
            ++result.offset[group+1];
        }
        for(int group=0;group<parts;++group)if(result.offset[group+1]==0)
            throw std::invalid_argument("schurPartitions produces an empty interior after graph separation.");
        std::partial_sum(result.offset.begin(),result.offset.end(),result.offset.begin());
        auto position=result.offset;
        for(const int i:order)result.number[i]=position[result.number[i]]++;
        return result;
    }
};
} // namespace SF::Math
