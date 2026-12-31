#pragma once
/// @file SF_discreteBudget.h
/// @brief 以二进制浮点的最小正单位分配次正规库存。只处理同向、非负、总量受限的面请求。
#include "SF_compensatedDot.h"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace SF::Math {

/// @brief 净库存分配的小相余数法。在每个面独立舍入会让一份库存永远无法分给多个面。
/// @details 流出体积 q 相对给体体积，trial 是期望的小相面积份额。非流出面给 q=0。
///          连续增量先共享已兑现的减量，再把总流出量舍入一次。在整数守恒约束下
///          最小化各面支付与连续额度之间的平方差，完全相同的边际代价按数组顺序。
template<std::size_t N>
struct DiscreteBudget {
    struct Side {double q,trial;};
    std::array<Side,N> sides{};

    /// @param[in] z 给体的次正规旧库存。调用方保证总流出体积不超过半格。
    /// @param[out] payment 逐面的无符号小相扫量，同 z 的单位。只能在返回 true 时发布。
    /// @return 库存、面上下界、整数额度或最后余额不可表示时为 false，不产生近似替代解。
    bool allocate(double z,std::array<double,N>& payment) const {
        using Float=std::numeric_limits<double>;
        static_assert(Float::is_iec559 && Float::radix==2 && Float::digits==53);
        constexpr int bits=Float::digits-1,scale=1-Float::min_exponent,ticks=scale+bits;
        using Count=std::int64_t;
        if(!(z>0. && z<Float::min()))return false;
        const double inventory=std::ldexp(z,ticks);
        const auto limit=static_cast<Count>(inventory);
        if(limit<=0 || double(limit)!=inventory)return false;
        std::array<double,N> quota{},increment{};
        std::array<Count,N> assigned{},capacity{};
        CompensatedDot balance(inventory),demand(0.);
        for(std::size_t i=0;i<N;++i) {
            const auto [q,t]=sides[i];
            if(!(q>=0. && q<=.5 && t>=0. && t<=1.))return false;
            // 小于 z 的面直接兑现。增量先放大 2^1022，既保留最小正请求，又允许满面请求。
            const double b=std::ldexp(t<z?t:z,ticks);
            quota[i]=q*b;
            balance.addProduct(-q,b);
            capacity[i]=q<z?static_cast<Count>(std::ldexp(q,ticks)):limit;
            if(t>z) {
                const double high=std::ldexp(t-z,scale);
                increment[i]=q*high;
                demand.addProduct(q,high);
            }
        }
        const double room=balance.value(),sum=demand.value();
        if(!(room>=0. && room<=inventory && sum>=0. && std::isfinite(sum)))return false;
        const bool full=sum>=std::ldexp(room,-bits);
        const double gain=full?room/sum:std::ldexp(1.,bits);
        const auto total=full?limit:static_cast<Count>(std::nearbyint(inventory-room+std::ldexp(sum,bits)));
        if(total<0 || total>limit)return false;
        Count left=total;
        for(std::size_t i=0;i<N;++i) {
            quota[i]=std::fma(gain,increment[i],quota[i]);
            if(!(quota[i]>=0. && quota[i]<=inventory+1.))return false;
            assigned[i]=static_cast<Count>(std::nearbyint(quota[i]));
            left-=assigned[i];
        }
        // 对整数凸二次目标，每次在剩余容量内分配代价最小的一单位。无需用阈值判断小相是否存在。
        while(left!=0) {
            const Count sign=left>0?1:-1;
            double best=0.;
            std::size_t selected=N;
            for(std::size_t i=0;i<N;++i) {
                const auto next=assigned[i]+sign;
                if(next<0 || next>capacity[i] || sides[i].trial==0.)continue;
                const double cost=double(sign)*(double(assigned[i])-quota[i]);
                if(selected==N || cost<best) {best=cost;selected=i;}
            }
            if(selected==N)return false;
            assigned[selected]+=sign;
            left-=sign;
        }
        for(std::size_t i=0;i<N;++i) {
            if(assigned[i]<0 || assigned[i]>capacity[i])return false;
            payment[i]=std::ldexp(double(assigned[i]),-ticks);
        }
        return true;
    }
};

} // namespace SF::Math
