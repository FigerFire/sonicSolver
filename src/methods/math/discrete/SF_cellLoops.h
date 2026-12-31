#pragma once
/// @file SF_cellLoops.h
/// @brief 正交网格内四格回路的有向求和、格心平均及其转置。只读两方向的低端格面列和就绪的邻区。
namespace SF::Math {

/// @brief 给定有向坐标对 (u,v) 在一维数组中的两个正向格步长。缺一个活动格就没有这条回路。
/// @details 回路从左下格 c 沿 +u、+v、−u、−v 绕行。Active 判断本格或邻区是否为真实活动格。
///          所有值与输入边差同单位。度量、系数、边界及跨块同步由调用方处理。
struct CellLoops {
    int u,v;

    /// @brief 将统一的 1/12 回路系数换为 4α(1−α)，α 为本格实际气相分数。
    /// @details 平面穿格时，两侧面分摊的份额为 α 和 1−α。按二者乘积补偿投影的一阶展宽误差。
    static double subcellWeight(double a) {return 48.*a*(1.-a);}

    /// @return 格 c 的四个相邻回路的等权平均 PCf，不完整回路不构成一行，也不重新归一。
    /// @param[in] x,y 按低端格索引的两列有向面差，已备一层含角邻区。
    template<class Active>
    double mean(int c,const double* x,const double* y,Active active) const {
        const auto around=[&](int k) {
            if(!complete(k,active))return 0.;
            return (x[k]-x[k+v])+(y[k+u]-y[k]);
        };
        return .25*((around(c-u-v)+around(c-v))+(around(c-u)+around(c)));
    }

    /// @return 以 c 为低端的正 u 或正 v 面上的 CᵀPᵀm。只对真实内面求值。
    /// @param[in] m 格心回路平均（可带格度量），含相邻两个回路涉及的全部格。
    template<class Active>
    double transpose(int c,bool alongU,const double* m,Active active) const {
        const auto dual=[&](int k) {
            if(!complete(k,active))return 0.;
            return .25*((m[k]+m[k+u])+(m[k+v]+m[k+u+v]));
        };
        return alongU?dual(c)-dual(c-v):dual(c-u)-dual(c);
    }

private:
    template<class Active>
    bool complete(int c,Active active) const {
        return active(c) && active(c+u) && active(c+v) && active(c+u+v);
    }
};
} // namespace SF::Math
