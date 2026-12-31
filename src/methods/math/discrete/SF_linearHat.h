#pragma once
/// @file SF_linearHat.h
/// @brief 线性格心帽函数在一维区间上的权重、跨面累计差及同一权重的端点导数。
#include <array>

namespace SF::Math {

/// @brief 输入为低端格心序号 i 和到该格心距离除以相邻格心距 q，0 ≤ q ≤ 1。
/// @details 插值矩形可以在格心结束。将 (i,1) 与 (i+1,0) 归到同一帽函数节点，使排液导数只由运动方向决定。
/// @details 完整的跨面体积由调用方乘横向权重及代表体积。非均匀网格另按实际面长和格心距换算。
struct LinearHat {
    int first;
    std::array<double,2> weights;
    LinearHat(int i,double q):first(i),weights{1.-q,q} {
        if(q==1.) {++first;weights={1.,0.};}
    }
    /// @return 格心编号大于面低端格编号 i 的权重和。
    double right(int i) const {return i<first?1.:i>first?0.:weights[1];}
    /// @return 从本位置到 end 的跨面权重，有符号，向高端为正。
    double swept(const LinearHat& end,int i) const {return end.right(i)-right(i);}

    /// @brief 按面低端号及正权重调用 emit。v 为有向端点速度，决定位于折点时的时间右导数。
    /// @details 折点静止时通量为零，开度对两个方向的单侧导数等权。非折点只有一面非零。
    template<class Emit>
    void derivative(double v,const Emit& emit) const {
        if(weights[1]!=0. || v>0.)emit(first,1.);
        else if(v<0.)emit(first-1,1.);
        else {emit(first-1,.5);emit(first,.5);}
    }
};
} // namespace SF::Math
