#pragma once
/// @file SF_symmetricPairing.h
/// @brief 方格上两组正份额的短距离优先配对。对正方形的八个对称操作等权，消除等距边的坐标优先级。
#include "SF_compensatedDot.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <queue>
#include <utility>
#include <vector>

namespace SF::Math {

/// @brief 无量纲非负格坐标与在本侧归一化的正份额。同侧坐标须唯一。
struct LatticeShare {
    std::int64_t x,y;
    double share;
};

/// @brief 同一条非零配对边在两种条件分布中的权。下标对应输入次序。
struct PairQuota {
    std::size_t source,target;
    double fromSource,fromTarget; ///< 行归一与列归一。分别按正、反方向分发给体的全部载量。
};

/// @brief 按格距平方从短到长分配尚未满足的份额，在八个等距次序上平均配额。
/// @param[in] source,target 两组正份额，各自总和为 1，单轴最大格差不超过 INT32_MAX。
/// @return 稀疏双向条件权，均按原始下标排列。无合法配额或无法保持各边际量则返回空可选值。
/// @details 每个源只将当前最近候选送入最小堆。候选失效时才重查该源。每个次序最多
/// 产生 m+n-1 条正边，不构造 m×n 距离矩阵。短距优先不保证最小总运输代价。
inline std::optional<std::vector<PairQuota>> symmetricNearestPairs(
        const std::vector<LatticeShare>& source,const std::vector<LatticeShare>& target) {
    using Id=std::int64_t;
    using Index=std::size_t;
    using Edge=std::pair<Index,Index>;
    constexpr double tol=128.*std::numeric_limits<double>::epsilon();
    Id xmin=std::numeric_limits<Id>::max(),xmax=0,ymin=xmin,ymax=0;
    for(const auto* sites:{&source,&target}) {
        CompensatedDot total(0.);
        for(const auto& p:*sites) {
            if(p.x<0 || p.y<0 || !(p.share>0. && p.share<=1.))return {};
            xmin=std::min(xmin,p.x);xmax=std::max(xmax,p.x);
            ymin=std::min(ymin,p.y);ymax=std::max(ymax,p.y);
            total.addProduct(p.share,1.);
        }
        if(!(std::abs(total.value()-1.)<=tol))return {};
    }
    // 两个不超过 (2^31-1)^2 的非负整数之和可精确放入 int64。
    if(std::max(xmax-xmin,ymax-ymin)>std::numeric_limits<std::int32_t>::max())return {};
    struct Candidate {Index i,j; Id cost;};
    std::map<Edge,CompensatedDot> weights;
    std::vector<double> left(source.size()),right(target.size());
    for(unsigned order=0;order<8;++order) {
        const auto key=[order](const LatticeShare& site) {
            Id u=site.x,v=site.y;
            if(order&4)std::swap(u,v);
            return std::pair<Id,Id>{order&1?-u:u,order&2?-v:v};
        };
        // priority_queue 将“较晚”的候选放在堆顶之后。代价相同才读有向坐标。
        const auto later=[&](const Candidate& a,const Candidate& b) {
            if(a.cost!=b.cost)return a.cost>b.cost;
            if(a.i!=b.i)return key(source[a.i])>key(source[b.i]);
            return key(target[a.j])>key(target[b.j]);
        };
        std::priority_queue<Candidate,std::vector<Candidate>,decltype(later)> queue(later);
        for(Index j=0;j<right.size();++j)right[j]=target[j].share;
        const auto offer=[&](Index i) {
            std::optional<Candidate> best;
            for(Index j=0;j<right.size();++j)if(right[j]>0.) {
                const Id dx=source[i].x-target[j].x,dy=source[i].y-target[j].y;
                const Candidate item{i,j,dx*dx+dy*dy};
                if(!best || later(*best,item))best=item;
            }
            if(best)queue.push(*best);
        };
        for(Index i=0;i<left.size();++i) {
            left[i]=source[i].share;
            offer(i);
        }
        while(!queue.empty()) {
            const auto edge=queue.top();
            queue.pop();
            const auto i=edge.i,j=edge.j;
            // 其他源可能先满足了此列。此时该源的新最短距离只可能增大或相等。
            if(right[j]>0.) {
                const double amount=std::min(left[i],right[j]);
                weights.try_emplace({i,j},0.).first->second.addProduct(amount,1.);
                left[i]-=amount;right[j]-=amount;
            }
            if(left[i]>0.)offer(i);
        }
    }

    // 公因子 1/8 在条件权中相消。先确认原始八份配额满足双边约束，再按给体分别归一。
    std::vector<CompensatedDot> rows(source.size(),CompensatedDot(0.)),cols(target.size(),CompensatedDot(0.));
    for(const auto& [ij,sum]:weights) {
        rows[ij.first].addProduct(sum.value(),1.);
        cols[ij.second].addProduct(sum.value(),1.);
    }
    const auto valid=[&](const auto& sites,const auto& sums) {
        for(Index i=0;i<sites.size();++i) {
            const double x=sums[i].value();
            if(!(x>0. && std::abs(x-8.*sites[i].share)<=8.*tol))return false;
        }
        return true;
    };
    if(!valid(source,rows) || !valid(target,cols))return {};
    std::vector<PairQuota> result;
    result.reserve(weights.size());
    for(const auto& [ij,sum]:weights) {
        const double a=sum.value()/rows[ij.first].value(),b=sum.value()/cols[ij.second].value();
        if(!(a>0. && a<=1. && b>0. && b<=1.))return {};
        result.push_back({ij.first,ij.second,a,b});
    }
    return result;
}

} // namespace SF::Math
