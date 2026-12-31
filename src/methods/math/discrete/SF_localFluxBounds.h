#pragma once
/// @file SF_localFluxBounds.h
/// @brief 以有向扫量和相邻格极值为约束，求本轮高低阶剩余通量可以接受的增益和损失比例。
#include "SF_donorBudget.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace SF::Math {

/// @brief 双侧通量限制的可行参考份额。两值都表示随载流给体流出的少数相，已按载流方向定向。
/// @param[in] upwind 给体少数相占比，范围 [0,1/2]。外部来流直接使用规定的组成。
/// @param[in] request 规范面请求，压缩可导致少数相逆流。输入应已核验，不修改此请求。
/// @return 有向区间 [0,upwind] 与从 0 到 request 的重叠长度。基准少数相支出不大于迎风，
/// 另一相有至少半格库存，足以支付至多半格的总出流。完整修正仍以 request 为目标。
inline double limitedDonorReference(double upwind,double request) {
    return request>0.?std::min(upwind,request):0.;
}

/// @brief 一条有向面上的份额变动。把差分写在较小端，避免接近零的目标在完整分配时丢失。
/// @param[in] start,end 以体积流向给体的少数相表示的面通量比。独立压缩允许目标反号或超过 1。
/// @param[in] t 本轮同意的剩余修正比例。返回份额对 t 单调，两个端点按原值给出。
inline double fractionalStep(double start,double end,double t) {
    if(t==0. || start==end)return start;
    if(t==1.)return end;
    // 异号时保持两项均单调。同为负数时反射到正半轴，保留极小剩余量的端点精度。
    if((start<0.)!=(end<0.))return std::fma(t,end,(1.-t)*start);
    if(start<0.)return -fractionalStep(-start,-end,t);
    const bool rising=end>start;
    const double ratio=rising?t:1.-t;
    if(ratio==1.)return start;
    return std::fma(ratio,std::abs(end-start),rising?start:end);
}

/// @brief 沿给体少数相修正线段取一个端点的许可。只消减已有入流的部分无需支付旧库存。
/// @param[in] start,end 本轮初值和候选，均按同一个载流给体的少数相表示。
/// @param[in] certified 同组库存与极值都已核准的比例。envelope 只受极值约束，且不小于 certified。
/// @param[in] donor 当前控制体是否为载流给体。载流接收格也可能因逆流成为某一相的给体。
/// @return 同一组其他面即便只接受各自的部分修正，本面也不增加已核准的任何正部开支。
inline double outflowFraction(double start,double end,double certified,double envelope,bool donor) {
    const double paid=fractionalStep(start,end,certified);
    if(envelope<=certified || start==end)return paid;
    // 份额增加时，给体多送少数相，接收格少收另一相。两端需要支付的正部从 0 和 1 开始。
    // 份额降低时两者对调。直接使用份额拐点，避免倒算一个接近 1 的比例再插值得到错误符号。
    const bool increasing=end>start;
    const double turn=donor==increasing?0.:1.;
    if(increasing?paid>=turn:paid<=turn)return paid;
    const double freeEnd=fractionalStep(start,end,envelope);
    return increasing?std::min(turn,freeEnd):std::max(turn,freeEnd);
}

/// @brief 一个控制体中固定组分的 N 个外向面通量。各扫量按同一正参考面积或体积归一。
/// 当前及目标份额始终基于各自给体的少数相，故既能保留很薄的相，也可在下风格写互补相。
template<int N>
struct LocalFluxBounds {
    struct Side {
        double flow;           ///< 从本格向外为正，含本子步时间和面长。
        double old,accepted,target;
        bool direct;           ///< 给体少数相与本格检查的组分相同。
        double amount(double fraction,bool opposite=false) const {
            const double small=std::fma(flow,fraction,0.);
            return direct!=opposite?small:flow-small;
        }
    };
    std::array<Side,N> sides;
    struct Limits {
        double loss,gain;
        bool valid;
        double lower=0.,upper=0.; ///< 最终分配时，包含低阶解的少数相面积区间。递减试算阶段无效。
        double lossEnvelope=0.,gainEnvelope=0.; ///< 可选逐面核准的极值单独许可。单位是修正比例，并非相体积。
    };
    /// @brief 同一舍入次序供低阶基准、试分配和最终已发布通量使用。满额分配可能只剩一个末位。
    /// @return 先以步首库存支付出流，再加入真实入流，避免让本步流入的质量携带本格旧速度流出。
    static double balance(double z,double volume,double incoming,double outgoing) {
        return std::fma(z,volume,-outgoing)+incoming;
    }
    /// @brief 显式 MULES 一格一个子段的固定预算。只含本段给体、低阶余量及原请求，不含任何迭代结果。
    struct TrialBudget {
        std::array<double,N> old,orientation;
        std::array<signed char,N> direction; ///< 按舍入后的原请求取符号，零请求不参与反向抵扣。
        double loss,gain,lowerSpace,upperSpace;

        /// @return 相对原始高低阶差的两种许可比例。只限制修正，负裕量不要求迎风解达到邻格极值。
        Limits ratios(double allowedLoss,double allowedGain) const {
            const auto permitted=[](double request,double available) {
                if(request==0. || request<=available)return 1.;
                return available<=0.?0.:available/request;
            };
            const double debit=permitted(loss,lowerSpace+allowedGain);
            const double credit=permitted(gain,upperSpace+allowedLoss);
            return {debit,credit,std::isfinite(debit) && std::isfinite(credit)};
        }

        /// @param[in] accepted 上一轮按坐标轴先负后正发布的试算份额。面定义与首轮相同。
        /// @return 只重算随试量改变的反向抵扣。不得将此结果直接用于物理通量。
        Limits next(const std::array<double,N>& accepted) const {
            double allowedLoss=0.,allowedGain=0.;
            for(int i=0;i<N;++i) {
                const double current=orientation[i]*(accepted[i]-old[i]);
                if(direction[i]>0)allowedLoss+=current;
                else if(direction[i]<0)allowedGain-=current;
            }
            return ratios(allowedLoss,allowedGain);
        }
    };
    /// @brief 试量从完整原请求开始。基准量、邻格极值、请求分组在本段各轮之间均不变。
    /// @param[in] fraction,volume 本格步首少数相分数和面积。lower,upper 是选定邻域的极值。
    /// @param[out] budget 本格固定预算，初次检查通过后才可用于后续试算，末轮另用 limit 核准库存。
    Limits firstTrial(double fraction,double volume,double lower,double upper,TrialBudget& budget) const {
        double incoming=0.,outgoing=0.,loss=0.,gain=0.;
        for(int i=0;i<N;++i) {
            const auto& face=sides[i];
            const double low=face.amount(face.old);
            if(face.flow>0.)outgoing+=low;
            else incoming-=low;
            // 修正量直接由给体少数组分差形成。相邻格即使按另一相计，修正也恰好反号。
            const double orientation=face.direct?face.flow:-face.flow;
            const double request=orientation*(face.target-face.old);
            budget.old[i]=face.old;
            budget.orientation[i]=orientation;
            budget.direction[i]=(request>0.)-(request<0.);
            if(request>0.)loss+=request;
            else if(request<0.)gain-=request;
        }
        const double low=balance(fraction,volume,incoming,outgoing);
        budget.loss=loss;
        budget.gain=gain;
        budget.lowerSpace=std::fma(-volume,lower,low);
        budget.upperSpace=std::fma(volume,upper,-low);
        // 首轮 accepted == target，反向抵扣与原请求按相同顺序累加，直接使用同一份和。
        auto result=budget.ratios(loss,gain);
        result.valid=result.valid && low>=0. && low<=volume && std::isfinite(loss) && std::isfinite(gain);
        return result;
    }
    /// @return 可同时用于本格所有净损失面和净增益面的两种比例。在规范面还需与另一端取交。
    /// @param[in] fraction 本格步首组分面积分数。
    /// @param[in] volume 本格面积。
    /// @param[in] lower,upper 所选模板的步首分数极值。边界只纳入真实入流。空模板传 1 和 0，低阶解总参与包络。
    /// @param[in] counterflow 独立压缩可能导致两相方向相反，此时增加一项多数相流出约束。
    /// @details 对从流入转为流出的组分，先减少入流再消耗旧库存。逐面用实际舍入的正部之和核准，
    ///          不能用两端正部连线代替。返回比例约束本格同组所有请求，最终共享面与邻格取交。
    /// @param[in] faceOutflow 额外计算每组只受极值限制的比例，允许规范面分别减少入流。
    Limits limit(double fraction,double volume,double lower,double upper,bool counterflow,bool faceOutflow=false) const {
        double in=0.,out=0.,supply=0.,demand=0.,outflowDemand=0.,oppositeDemand=0.;
        bool crossesLoss=false,crossesGain=false;
        std::array<double,N> now;
        std::array<bool,N> loss;
        for(int i=0;i<N;++i) {
            const auto& face=sides[i];
            const double p=face.amount(face.old);
            if(face.flow>0.)out+=p;
            else in-=p;
            now[i]=face.amount(face.accepted);
            const double wanted=face.amount(face.target),change=wanted-now[i];
            // 对应面双侧按同一个修正方向分类。小于多数相末位的变化仍可能改变另一相。
            loss[i]=((face.target>face.accepted)==face.direct)==(face.flow>0.);
            if(change>0.) {
                demand+=change;
                if(counterflow) {
                    outflowDemand+=std::max(0.,wanted)-std::max(0.,now[i]);
                    crossesLoss|=now[i]<0. && wanted>0.;
                } else if(face.flow>0.)outflowDemand+=change;
            } else supply-=change;
            if(counterflow && !loss[i]) {
                const double other=face.amount(face.accepted,true),next=face.amount(face.target,true);
                oppositeDemand+=std::max(0.,next)-std::max(0.,other);
                crossesGain|=other<0. && next>0.;
            }
        }
        const double low=balance(fraction,volume,in,out);
        // 压力投影的残差可能使常量的低阶更新偏离局部极值。凸包同时包含真正的低阶守恒解。
        const double floor=std::min(low,volume*lower),ceiling=std::max(low,volume*upper);
        if(!(low>=0. && low<=volume))return {0.,0.,false};
        struct Inventory { double total,retained,other; };
        const auto inventory=[&](double scale,bool reduce) {
            double plus=0.,minus=0.,opposite=0.;
            for(int i=0;i<N;++i) {
                const auto& f=sides[i];
                const bool apply=loss[i]==reduce;
                const double q=apply?fractionalStep(f.accepted,f.target,scale):f.accepted;
                const double amount=apply?f.amount(q):now[i];
                if(amount>0.)minus+=amount;
                else plus-=amount;
                if(counterflow)opposite+=std::max(0.,f.amount(q,true));
            }
            const double retained=std::fma(fraction,volume,-minus);
            return Inventory{retained+plus,retained,counterflow?std::fma(1.-fraction,volume,-opposite):0.};
        };
        const auto current=inventory(0.,true);
        if(!(floor<=current.total && current.total<=ceiling && current.retained>=0. && current.other>=0.))
            return {0.,0.,false};
        const auto ratio=[&](bool reduce,double requested,double headroom) {
            const double withdraw=reduce?outflowDemand:oppositeDemand;
            const double capacity=reduce?current.retained:current.other;
            if(requested==0. && withdraw==0.)return 1.;
            // 先按连续问题分配。若多面独立舍入会越过约束，在同一可行区间内求可表示的端点。
            const auto feasible=[&](double t) {
                const auto z=inventory(t,reduce);
                return reduce?(z.total>=floor && z.retained>=0.):(z.total<=ceiling && z.other>=0.);
            };
            double t=requested<=headroom?1.:headroom/requested;
            // 流入减少和流出增加均占用极值裕量，只有实际增加的流出才消耗给体库存。
            if(withdraw>capacity) {
                if(reduce?crossesLoss:crossesGain) {
                    // 正部在换向处折转。空库存也允许把入流减到零，不能把整段修正乘以零。
                    // 舍入造成的换向常只需检查相邻比例。其余情况在同一单调可行集上二分。
                    if(feasible(t))return t;
                    const double previous=std::nextafter(t,0.);
                    if(feasible(previous))return previous;
                    t=previous;
                } else t=std::min(t,capacity/withdraw);
            }
            return DonorBudget::representable(t,feasible);
        };
        const double lowerRoom=current.total-floor,upperRoom=ceiling-current.total;
        Limits result{ratio(true,demand,lowerRoom),ratio(false,supply,upperRoom),true,floor,ceiling};
        if(faceOutflow) {
            // 对整组只检查相量包络，仍以实际有向面乘法和同一加法顺序核准。
            const auto allowance=[&](bool reduce,double request,double room,double certified) {
                const double proposed=request<=room?1.:room/request;
                if(proposed<=certified)return certified;
                return DonorBudget::representable(proposed,[&](double t) {
                    const double amount=inventory(t,reduce).total;
                    return reduce?amount>=floor:amount<=ceiling;
                });
            };
            result.lossEnvelope=allowance(true,demand,lowerRoom,result.loss);
            result.gainEnvelope=allowance(false,supply,upperRoom,result.gain);
            result.valid=result.lossEnvelope>=result.loss && result.gainEnvelope>=result.gain;
        }
        return result;
    }
};
} // namespace SF::Math
