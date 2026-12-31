#pragma once
/// @file SF_counterSweep.h
/// @brief 两相等体积反向输运的给体库存约束。在已接受的基础扫量上分配增量，只读每格有向面列。
#include "SF_donorBudget.h"
#include <algorithm>
#include <cmath>

namespace SF::Math {

/// @brief 同一给体、同一组分的基础流出和待分配反向交换。正向为流出，允许基础量与增量异号。
/// @details N 为面数。基础量、修正量和库存均以本格体积为单位。只把增加流出的修正计入需求，
///          相邻面可能从另一端受限，不能提前花掉尚未兑现的减量。
template<int N>
struct CounterSweep {
    struct Side {double base,change;};
    Side sides[N];

    /// @return 可同时应用到本组分所有增加流出面上的系数。非有限输入、基础超支或负库存返回负数。
    /// @param[in] volume 本格面积或体积相对参考格的比例。fraction 为该组分步首份额。
    double allocation(double fraction,double volume=1.) const {
        double base=0.,request=0.;
        for(auto q:sides) {
            if(!std::isfinite(q.base) || !std::isfinite(q.change))return -1.;
            if(q.base>0.)base+=q.base;
            if(q.change>0.)request+=q.change;
        }
        const double room=std::fma(fraction,volume,-base);
        if(!(room>=0. && std::isfinite(room) && std::isfinite(request)))return -1.;
        const double proposed=request>room?room/request:1.;
        // 与共享面写回采用同一次舍入。若 q.base<0，只在真正跨过零时才消耗给体库存。
        const auto payable=[&](double factor) {
            double cost=0.;
            for(auto q:sides) {
                const double amount=q.change>0.?std::fma(factor,q.change,q.base):q.base;
                if(amount>0.)cost+=amount;
            }
            return std::fma(fraction,volume,-cost)>=0.;
        };
        return DonorBudget::representable(proposed,payable);
    }

    /// @brief 将给体系数再限制于本地极值内。按本格少数相计算，边界和面量都使用同一参考面积。
    /// @param[in] loss 真表示只扣减少库存的修正，假表示只计增加库存的修正。两种最坏情形都须满足。
    /// @return 同一方向可用比例。检查基础量本身可行后才利用舍入单调性。
    double restrictTo(double fraction,double volume,bool loss,double bound,double proposed) const {
        const auto admissible=[&](double factor) {
            double outgoing=0.,incoming=0.;
            for(auto q:sides) {
                const double amount=(q.change>0.)==loss?std::fma(factor,q.change,q.base):q.base;
                if(amount>0.)outgoing+=amount;
                else incoming-=amount;
            }
            const double total=std::fma(fraction,volume,-outgoing)+incoming;
            return loss?total>=bound:total<=bound;
        };
        if(!(proposed>=0. && admissible(0.)))return -1.;
        return DonorBudget::representable(proposed,admissible);
    }

    /// @return 两端交换权的调和均值。任一端纯相就没有双侧交换支撑。
    /// @param[in] paired 单边输运用方差 p=α(1−α)。与转置力配对时取 2s+2s²=p 的非负解。
    static double weight(double left,double right,bool paired) {
        const auto share=[&](double a) {
            const double p=a*(1.-a);
            return paired?p/(1.+std::sqrt(1.+2.*p)):p;
        };
        const double x=share(left),y=share(right);
        if(x==0. || y==0.)return 0.;
        return (2.*std::min(x,y))*(std::max(x,y)/(x+y));
    }
};

} // namespace SF::Math
