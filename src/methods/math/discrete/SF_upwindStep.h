#pragma once
/// @file SF_upwindStep.h
/// @brief 由真实入流系数限制非守恒一阶迎风标量步长，不假定输运速度无散。
#include <algorithm>
#include <cmath>

namespace SF::Math {

/// @param[in] faceRate 按单元每侧给出外向法速除以该轴格宽 [1/s]，正向为流出。外部保证各面已就绪。
/// @param[in] cfl 允许的入流权重和。保证迎风中心权非负还需要该和不超过一。
/// @param[in] upper 其他算子已给出的正时间上限 [s]。
/// @return 同步前本格的联合上限 [s]。遇到非有限系数返回无效步长零，由调用层统一拒绝。
template<int Dimension,class FaceRate>
inline double upwindStep(FaceRate faceRate,double cfl,double upper) {
    double rate=0.;
    for(int d=0;d<Dimension;++d)for(int side:{-1,1}) {
        const double outward=faceRate(d,side);
        if(!std::isfinite(outward))return 0.;
        if(outward<0.)rate-=outward;
    }
    return rate==0.?upper:std::min(upper,std::min(1.,cfl)/rate);
}

} // namespace SF::Math
