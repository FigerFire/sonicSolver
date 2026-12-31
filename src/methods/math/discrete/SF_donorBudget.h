#pragma once
/// @file SF_donorBudget.h
/// @brief 以给体旧库存限制多面同一标量的额外流出。所有面积采用相同单位。

#include "SF_compensatedDot.h"
#include <cmath>
#include <limits>

namespace SF::Math {

/// @brief 线性迎风基值之上的通量修正。每个控制体每个区间独立，从全部流出面确定一个增加系数。
/// @details z 是步首受限组分的体积分数，q 为非负流出面积，trial 是期望面份额。
/// 来流不填补本步图形外流。同向面上低于迎风的请求全额兑现，净库存模式把其差额用于支付其他面。
struct DonorBudget {
    /// @param[in] net 同向基础通量可兑现全部减量时，允许其它流出面共用这部分库存。
    explicit DonorBudget(bool net=false):net_(net) {}
private:
    bool net_;
    CompensatedDot debits_{0.}; ///< −Σ q·trial，以同一小相累积。保留与库存相消时的低位。
public:
    double outgoing=0.; ///< 流出总面积。
    double demand=0.; ///< 相比迎风增加的该组分面积。
    double refund=0.; ///< 相比迎风减少的该组分面积。

    /// @brief 累积一个出流面的面积及高低阶差。调用方保证 0 <= z, trial <= 1。
    void add(double q,double z,double trial) {
        if(net_)debits_.addProduct(-q,trial);
        outgoing+=q;
        const double change=q*(trial-z);
        if(change>0.)demand+=change;
        else refund-=change;
    }

    struct Allocation {
        double factor; ///< 增量实际采用的比例。仅作用于 trial > z 的方向。
        double retained; ///< 计入全部出流后尚在本格的面积，未计入来流。
    };

    /// @return 总出流面积不大于格面积 area 时的有界分配。
    Allocation allocate(double area,double z) const {
        const double available=(area-outgoing)*z;
        if(net_) {
            // 先按几何总请求判断是否耗尽。用原始乘积判别，避免把 z − Σ q t
            // 拆为若干近数后误判。给体要在发布规范面前核对已舍入的支付能力。
            auto remaining=debits_;
            remaining.addProduct(area,z);
            const double r=remaining.value();
            if(r>=0.)return {1.,r};
            const double room=available+refund;
            return {demand>room?room/demand:1.,0.};
        }
        // 活跃约束精确用完低阶余量，避免先乘回已舍入的比例再相消。
        if(demand>available)return {available/demand,refund};
        return {1.,(available-demand)+refund};
    }

    /// @brief 同向净分配的解析留量必须与实际面支付在短行舍入量级一致。此判据只报错，不修改相量。
    /// @param[in] inventory,retained,paid 分别为旧库存、解析留量和至多六面同一小相的已发布流出量。
    static bool reconciled(double inventory,double retained,double paid) {
        constexpr double eps=std::numeric_limits<double>::epsilon(),unit=std::numeric_limits<double>::denorm_min();
        return paid<=inventory && retained>=0. &&
            std::abs((inventory-paid)-retained)<=64.*eps*inventory+16.*unit;
    }

    /// @return 在规范面应用给体比例后的组分份额，两侧只消费同一个数值通量。
    static double corrected(double z,double trial,double factor) {
        return trial<=z || factor==1.?trial:z+factor*(trial-z);
    }

    /// @brief 求满足已舍入面流出总和约束的最大浮点系数。仅用于以最小表示单位计数的库存。
    /// @param[in] requested 连续分配给出的系数，限定搜索区间 [0,requested]。
    /// @param[in] admissible 对试系数的非增布尔判据，由给体按规范面相同的乘加顺序求值。
    /// @details 前置条件为零增量可行。二分直到两端为相邻浮点数，不用人为容差替换可行性。
    template<class Predicate>
    static double representable(double requested,Predicate admissible) {
        if(admissible(requested))return requested;
        double lower=0.,upper=requested;
        while(std::nextafter(lower,upper)<upper) {
            const double trial=lower+.5*(upper-lower);
            if(admissible(trial))lower=trial;
            else upper=trial;
        }
        return lower;
    }
};
} // namespace SF::Math
