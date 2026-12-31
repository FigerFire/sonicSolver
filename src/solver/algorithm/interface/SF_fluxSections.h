#pragma once
/// @file SF_fluxSections.h
/// @brief 由规范内面绑定截面，在整步扫掠结束时按每张面的净方向拆分相量。不构造第二种通量。
#include "core/config/types/SF_immiscible.h"
#include "core/interfaces/SF_executionRuntime.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 一个已选规范面的整步累积量。气液量除以参考面积或体积，质量同除，均沿正轴。
/// @details 由体积区间持有。平面借用扫掠末段的全步累计值，三维按真实子段新值累加。
struct SectionFace {
    std::size_t slot;
    double gas=0.,liquid=0.,mass=0.;
};

/// @brief 将给定物理截面绑定到当前块的规范内面。每一截面只按完整格面求和。
/// @param[in] model 已解析的截面及可选平面非等距面坐标。origin 是各轴最低格心，h 是参考格宽 [m]。
/// @param[in] faces 规范面表。index 返回上侧格的零起始全域下标，等于该面沿法向的全域面号。
/// @param[in] runtime 仅在有截面时，所有分区一起 SUM 一次面数。覆盖有空缺时共同拒绝。
/// @return 按输入顺序排列的规范面列表，允许某个分区无本地面。列表的槽号仅在本次网格绑定期间有效。
template<class Face,class CellIndex>
std::vector<std::vector<SectionFace>> bindFluxSections(const FDM::ImmiscibleInput& model,
        const std::array<double,3>& origin,double h,const std::vector<Face>& faces,
        const CellIndex& index,FDM::IExecutionRuntime& runtime) {
    std::vector<std::vector<SectionFace>> result;
    if(model.fluxSections.empty())return result;
    const int dim=model.spatial()?3:2;
    constexpr double tol=256.*std::numeric_limits<double>::epsilon();
    std::vector<double> count;
    std::vector<std::int64_t> expected;
    for(const auto& section:model.fluxSections) {
        const auto location=[&](double position,int d)->std::int64_t {
            if(model.planarFaces) {
                const auto& a=(*model.planarFaces)[d];
                auto it=std::lower_bound(a.begin(),a.end(),position);
                if(it==a.end() || (it!=a.begin() && position-*(it-1)<*it-position))--it;
                const double delta=tol*(h+std::abs(*it)+std::abs(position));
                if(delta>=.5*h || std::abs(position-*it)>delta)
                    throw std::invalid_argument("Flux section "+section.name+" requires a registered planar face and two aligned endpoints");
                return it-a.begin();
            }
            const double lower=origin[d]-.5*h;
            const double value=(position-lower)/h;
            const double tolerance=tol*(h+std::abs(lower)+std::abs(position))/h;
            if(!std::isfinite(value) || std::abs(value)>=0x1p53 || tolerance>=.5 ||
               std::abs(value-std::round(value))>tolerance)
                throw std::invalid_argument("Flux section "+section.name+" needs grid-aligned position and transverse endpoints");
            return std::llround(value);
        };
        std::array<std::int64_t,3> lo{},hi{};
        const int axis=section.axis;
        if(axis<0 || axis>=dim)throw std::invalid_argument("Flux section "+section.name+" needs a physical axis");
        const auto at=location(section.position,axis);
        if(at<=0)throw std::invalid_argument("Flux section "+section.name+" does not cover an interior face");
        std::int64_t total=1;
        for(int d=0,j=0;d<dim;++d)if(d!=axis) {
            const auto& span=section.span[j++];
            lo[d]=location(span[0],d);
            hi[d]=location(span[1],d);
            // 物理边界不允许切割单元。全局归约中的整数面数也必须能由 double 精确表示。
            if(lo[d]<0 || hi[d]<=lo[d] || hi[d]-lo[d]>(std::int64_t{1}<<53)/total)
                throw std::invalid_argument("Flux section "+section.name+" needs a representable positive number of full faces");
            total*=hi[d]-lo[d];
        }
        auto& selected=result.emplace_back();
        for(const auto& f:faces)if(!f.exterior && f.axis==axis) {
            const auto cell=index(f.upper);
            if(cell[axis]!=at)continue;
            bool inside=true;
            for(int d=0;d<dim;++d)if(d!=axis && (cell[d]<lo[d] || cell[d]>=hi[d]))inside=false;
            if(inside)selected.push_back({std::size_t(f.slot)});
        }
        count.push_back(double(selected.size()));
        expected.push_back(total);
    }
    runtime.globalSum(count);
    for(std::size_t j=0;j<count.size();++j)if(count[j]!=double(expected[j]))
        throw std::invalid_argument("Flux section "+model.fluxSections[j].name+
            " crosses an exterior, inactive or missing face; every face must have two active neighbours");
    return result;
}
} // namespace SF::SolverAlgorithm
