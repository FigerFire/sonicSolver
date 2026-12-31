#pragma once
/// @file SF_knotGradient.h
/// @brief 直角张量积插值在格心折点处的梯度迹。对完整可微邻域取局部球平均，不处理场同步或单位化。
#include <array>
#include <cstddef>
#include <optional>

namespace SF::Math {

/// @brief 对包含目标点的有效双线性矩形或三线性长方体，取物理梯度的等立体角平均。
/// @param[in] lower,weight 任一含点单元的低角槽、各轴高端权重。在 knots 指定轴上权重须恰为 0 或 1。
/// @param[in] stride,knots 各轴槽增量与精确折点的轴位掩码。每个折点轴的正负一层都必须可判定。
/// @param[in] inside 判定槽是否为有效角点，须同时考虑物理边界和数据的定义域。
/// @param[in] value,length 读取有效槽值和从给定低端槽出发沿第 d 轴的正边长，须已按物理尺度准备。
/// @return 没有完整支撑时无值。结果不持有样本，零向量是合法梯度但不能给出单位法向。
template<std::size_t D,class Inside,class Value,class Length>
std::optional<std::array<double,D>> knotGradient(int lower,std::array<double,D> weight,
        const std::array<int,D>& stride,unsigned knots,Inside inside,Value value,Length length) {
    static_assert(D==2 || D==3);
    constexpr unsigned size=1u<<D;
    // 以折点本身为原点，非折点轴仍以低端为原点。每个候选占据同样的无穷小球体积。
    for(unsigned d=0;d<D;++d)if(knots&(1u<<d)) {
        if(weight[d]==1.)lower+=stride[d];
        weight[d]=0.;
    }
    std::array<int,size> offset{};
    for(unsigned mask=1;mask<size;++mask)for(unsigned d=0;d<D;++d)
        if(mask&(1u<<d))offset[mask]+=stride[d];
    std::array<unsigned,D> negative{};
    unsigned count=0;
    for(unsigned side=0;side<size;++side)if((side&knots)==side) {
        const int base=lower-offset[side];
        bool full=true;
        for(int shift:offset)if(!inside(base+shift))full=false;
        if(!full)continue;
        ++count;
        for(unsigned d=0;d<D;++d)if(side&(1u<<d))++negative[d];
    }
    if(!count)return std::nullopt;

    // 在另一个折点轴上，横向插值只有折点本身的权重为 1。
    // 同侧的所有有效单元因此给出同一偏导，分别计数可消除遍历顺序对求和的影响。
    std::array<double,D> gradient{};
    for(unsigned d=0;d<D;++d) {
        const auto derivative=[&](int first) {
            double sum=0.;
            for(unsigned mask=0;mask<size;++mask)if(!(mask&(knots|(1u<<d)))) {
                double w=1.;
                for(unsigned e=0;e<D;++e)if(e!=d && !(knots&(1u<<e)))
                    w*=mask&(1u<<e)?weight[e]:1.-weight[e];
                const int i=first+offset[mask];
                sum+=w*(value(i+stride[d])-value(i));
            }
            return sum/length(first,d);
        };
        const unsigned n=negative[d];
        if(!n)gradient[d]=derivative(lower);
        else if(n==count)gradient[d]=derivative(lower-stride[d]);
        else gradient[d]=(n*derivative(lower-stride[d])+(count-n)*derivative(lower))/count;
    }
    return gradient;
}
}
