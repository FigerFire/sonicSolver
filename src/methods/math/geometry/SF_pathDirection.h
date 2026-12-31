#pragma once
/// @file SF_pathDirection.h
/// @brief 由点到有限界面的候选最短路判定带符号距离的方向与可分辨性。
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace SF::Math::Geometry {

/// 距离标量即使可用，其在折点或中轴上的导数也可能不唯一。
enum class DirectionStatus { Unique, Ambiguous, Surface, Resolution, Band };

/// @return 可供采样记录使用的方向状态。只有 unique 伴随有效分量。
inline const char* directionName(DirectionStatus s) {
    switch(s) {
        case DirectionStatus::Unique:return "unique";
        case DirectionStatus::Ambiguous:return "ambiguous";
        case DirectionStatus::Surface:return "surface";
        case DirectionStatus::Resolution:return "resolution";
        case DirectionStatus::Band:return "band";
    }
    throw std::invalid_argument("Unknown path direction status");
}

/// @brief 计算一次二维或三维查询的最短路方向。所有候选长度与首段位移均以同一 h 归一。
/// @details 保存当前最短值加分辨宽度以内的候选。查询结束时按最终最短值再筛一遍。
///          分辨宽度只用于判断方向，既不改写距离，也不参与判侧、相量或交接。
template<std::size_t D>
class PathDirection {
    static_assert(D==2 || D==3);
    using Vec=std::array<double,D>;
    struct Path {double length; Vec first;};
    double resolution_;
    std::vector<Path> paths_;
    static double norm(const Vec& v) {
        if constexpr(D==2)return std::hypot(v[0],v[1]);
        else return std::hypot(v[0],v[1],v[2]);
    }
public:
    /// 分量只在 status 为 Unique 时有效。其他状态的固定宽度通信槽没有物理含义。
    struct Result {DirectionStatus status; Vec unit{};};

    /// @param[in] resolutionCells 显式指定的测距分辨宽度，以 h 为单位，须为正。
    explicit PathDirection(double resolutionCells):resolution_(resolutionCells) {
        if(!(resolution_>0. && std::isfinite(resolution_)))
            throw std::invalid_argument("Path direction needs a finite positive resolution");
    }

    /// @return 候选下界能否落在当前最小值的分辨区间内。相等的路径不能被剪枝。
    bool competes(double bound,double best) const {return bound-best<=resolution_;}

    /// @brief 增加一个有限曲面片的候选。first 从第一转折点指向查询点，直线路径取垂足至查询点。
    void add(double length,const Vec& first) {
        if(!(length>=0. && std::isfinite(length) && std::isfinite(norm(first))))
            throw std::invalid_argument("Path direction needs finite lengths and first legs");
        paths_.push_back({length,first});
    }

    /// @param[in] signedLength 同一次查询的最短带符号距离，气侧为负。
    /// @param[in] band 有证明的搜索半径。候选可能延伸至搜索区外时不能宣称方向唯一。
    /// @return 气相侧向液相侧的距离梯度。不同候选在最短半径处的方向端点须在一条分辨宽度内。
    Result finish(double signedLength,double band) const {
        const double best=std::abs(signedLength);
        if(!std::isfinite(best) || !(band>resolution_ && std::isfinite(band)))
            throw std::invalid_argument("Path direction needs a finite distance and a resolved search band");
        if(best==0.)return {DirectionStatus::Surface};
        if(best<=resolution_)return {DirectionStatus::Resolution};
        if(band-best<=resolution_)return {DirectionStatus::Band};
        const auto first=std::min_element(paths_.begin(),paths_.end(),
            [](const Path& a,const Path& b){return a.length<b.length;});
        if(first==paths_.end())
            throw std::invalid_argument("Nearest path missing from the distance query");
        const auto direction=[&](const Vec& offset,double len) {
            Vec u{};
            for(std::size_t i=0;i<D;++i)u[i]=offset[i]/std::copysign(len,signedLength);
            return u;
        };
        const double length=norm(first->first);
        if(length<=resolution_)return {DirectionStatus::Resolution};
        const Vec u=direction(first->first,length);
        for(const auto& path:paths_)if(competes(path.length,first->length)) {
            const double n=norm(path.first);
            if(n<=resolution_)return {DirectionStatus::Resolution};
            auto other=direction(path.first,n);
            for(std::size_t i=0;i<D;++i)other[i]-=u[i];
            if(best*norm(other)>resolution_)return {DirectionStatus::Ambiguous};
        }
        return {DirectionStatus::Unique,u};
    }
};
} // namespace SF::Math::Geometry
