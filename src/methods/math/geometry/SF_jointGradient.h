#pragma once
/// @file SF_jointGradient.h
/// @brief 立方格内体积指示量与距离的联合最小二乘方向。沿三条坐标线独立装配，最后只做一次共同缩放。
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace SF::Math::Geometry {

/// @param[in] c,stride 目标格及向三个高坐标邻点的偏移。每条射线只读取连续有效的部分。
/// @param[in] a,active 无量纲指示量与活动格掩码，均需三层。指示量从 1 到 0 的方向为正。
/// @param[in] slope 可为空。若提供，三个分量为各轴预测距离的高侧减低侧再除以格宽。缺侧取中心。
/// @param[in] prior,weight 可选的本段保留及流入相量方向与其凸权重。缺少历史的初始化只拟合空间数据。
/// @return 与联合方向平行的向量。零向量表示两个信息源不能定向，调用方必须在构造切面前拒绝。
inline std::array<double,3> jointGradient(int c,const std::array<int,3>& stride,const double* a,
        const unsigned char* active,const std::array<double,3>* slope,
        const std::array<double,3>* prior,double weight) {
    std::array<double,3> rhs{},measure{};
    for(int d=0;d<3;++d) {
        const int s=stride[d];
        const bool lower=active[c-s],upper=active[c+s];
        if(!(lower || upper))throw std::domain_error("jointGradient needs at least one active neighbour along each axis");
        bool lo=true,hi=true;
        int offset=s,radius=1;
        // 正规方程的权重 w_r r 取 16、4、1。两端都存在时直接相减，保留极小非对称性。
        for(double factor:{16.,4.,1.}) {
            lo=lo && active[c-offset];
            hi=hi && active[c+offset];
            if(!(lo || hi))break;
            rhs[d]+=factor*(a[lo?c-offset:c]-a[hi?c+offset:c]);
            measure[d]+=factor*radius*(int(lo)+int(hi));
            offset+=s;
            ++radius;
        }
        // 两个梯度各自按实际样本二阶矩归一，等权拟合同一方向。公共的 1/2 不影响单位法向。
        if(slope)rhs[d]=std::fma((*slope)[d],measure[d]/(int(lower)+int(upper)),rhs[d]);
        // 有距离时两个空间梯度各占一半。向量按同一正因子缩放不影响其方向。
        if(prior)rhs[d]=std::fma((slope?2.:1.)*measure[d]*weight,(*prior)[d],(1.-weight)*rhs[d]);
    }
    const double scale=std::max({std::abs(rhs[0]),std::abs(rhs[1]),std::abs(rhs[2])});
    // 先按三个分量中的最大值归一，再除以模板权重，避免次正规体积差被权重直接舍入成零。
    if(scale>0.)for(int d=0;d<3;++d)rhs[d]=(rhs[d]/scale)/measure[d];
    return rhs;
}

} // namespace SF::Math::Geometry
