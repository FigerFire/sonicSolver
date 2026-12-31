#pragma once
/// @file SF_particleCoalescence.h
/// @brief 同步弦与首次入射共用的事件工作区。由二维或三维点集合持有，不拥有粒子或时钟。
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>

namespace SF::SolverAlgorithm {

/// @return 等代表数下由初级球倍数恢复单个物理球的直径 [m]。只对存活记录取值。
inline double aggregateDiameter(double seed,int units) {
    return units==1?seed:seed*std::cbrt(double(units));
}

/// @brief D 只表示轨迹坐标的维数。两种情况下都按实体球体积求质量比，平面收支按单位跨距计。
template<std::size_t D>
struct ParticleContacts {
    using Position=std::array<double,D>;
    struct Entry {
        double time; ///< 在稳定提议内隔离的首次入射增量 [s]。
        Position left,right; ///< 按实际漂移公式存成双精度的两个入射位置 [m]。
    };
    double entry=0.; ///< 全域首次入射增量 [s]，本次提议未发生时为正的最大浮点数。
    std::map<std::pair<std::int64_t,std::int64_t>,Entry> times; ///< 只有小 ID 的旧持有者保存候选。
    std::size_t count=0; ///< 全域获准的事件数，统一提交时从点记录总数扣除。
    std::vector<std::int64_t> ids; ///< 每个事件两条整数 ID，按小到大。日志只在接受后路由。
    std::vector<double> samples; ///< 对应的运动、旧宿主和碰撞收支，不参与排液。
};
} // namespace SF::SolverAlgorithm
