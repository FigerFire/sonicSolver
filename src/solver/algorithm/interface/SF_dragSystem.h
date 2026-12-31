#pragma once
/// @file SF_dragSystem.h
/// @brief 组装规范格对点的稀疏权重，以同一组点冲量完成插值转置及隐式质量内积求解。
#include "SF_dragRows.h"
#include "core/config/types/SF_particles.h"
#include "core/interfaces/SF_executionRuntime.h"
#include "methods/math/discrete/SF_massCG.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include <algorithm>
#include <tuple>
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 根据已过滤的规范持有者权重表生成唯一行。有效性由外层集中检查，先清空旧行。
/// @param[in,out] work points 的顺序不变。links 按格和整数 ID 排序，rows 仅含非空支撑。
/// @param[in] cellMass 从步首载流体与度量读取规范格的正质量。
/// @return 假表示重复贡献或质量无效，不得求解。
template<class Work,class Mass>
bool assembleDragRows(Work& work,Mass cellMass) {
    auto& links=work.links;
    const auto& points=work.points;
    work.rows.clear();
    std::sort(links.begin(),links.end(),[&](const auto& a,const auto& b) {
        return std::tie(a.cell,points[a.point].id)<std::tie(b.cell,points[b.point].id);
    });
    for(std::size_t k=0;k<links.size();) {
        const auto begin=k;
        const int c=links[k].cell;
        do {
            if(k>begin && points[links[k].point].id==points[links[k-1].point].id)return false;
            ++k;
        } while(k<links.size() && links[k].cell==c);
        const double mass=cellMass(c);
        if(!(mass>0. && std::isfinite(mass)))return false;
        work.rows.push_back({c,begin,k,mass});
    }
    return true;
}

/// @brief 以 ID 顺序作 -W I。乘积和加法同时补偿，对等权反向的贡献不引入最后一个乘积的尾数。
/// @param[in,out] work 读取本次所有点冲量及 links，覆盖规范行的 impulse，不修改点或公共场。
template<class Work>
void transposeDrag(Work& work) {
    for(auto& row:work.rows)for(std::size_t d=0;d<row.impulse.size();++d) {
        Math::CompensatedDot dot(0.);
        for(std::size_t k=row.begin;k<row.end;++k) {
            const auto& link=work.links[k];
            dot.addProduct(-link.weight,work.points[link.point].impulse[d]);
        }
        row.impulse[d]=dot.value();
    }
}

/// @brief 用固定旧支撑在 M 内积下求 (I + M⁻¹ W K Wᵀ)x = -M⁻¹ W K s。
/// @param[in,out] work 每个接收块保留本区涉及的点系数、模板和权重。终检后保留 K(s+Wᵀx) 及其负转置。
/// @param[in] each 以原始插值顺序遍历 at 上 (cell,weight)，包括具有非零贡献的副本。
/// @param[in] copy 若有跨区支撑，按模板所需宽度 COPY 搜索方向或速度增量。每列跨度为 n 个格槽。
/// @param[out] iterations,residual 所有分区相同的真实终检结果。
template<int D,class Work,class Each,class Copy>
void solveDragSystem(Work& work,int n,Each each,Copy copy,FDM::IExecutionRuntime& runtime,
                     const FDM::ParticleInput& input,int& iterations,double& residual) {
    const auto apply=[&](Math::MassAction action) {
        const bool checking=action!=Math::MassAction::Product;
        // 初始猜测在所有规范行均为零，Wᵀ 0 已知，省去一次邻域发布。
        if(action!=Math::MassAction::Initial) {
            for(const auto& row:work.rows) {
                const auto& vector=checking?row.x:row.direction;
                for(int d=0;d<D;++d)work.increment[d*n+row.cell]=vector[d];
            }
            copy(work.increment);
        }
        for(auto& p:work.points) {
            std::array<double,D> sampled{};
            if(action!=Math::MassAction::Initial)each(p.at,[&](int c,double w) {
                for(int d=0;d<D;++d)sampled[d]+=w*work.increment[d*n+c];
            });
            for(int d=0;d<D;++d)p.impulse[d]=p.factor*(checking?p.slip[d]+sampled[d]:sampled[d]);
        }
        transposeDrag(work);
        for(auto& row:work.rows) {
            const auto& vector=checking?row.x:row.direction;
            for(int d=0;d<D;++d)row.image[d]=vector[d]-row.impulse[d]/row.mass;
        }
    };
    // 位段为精确整数，归约时不汇集点表或行表，分块不改变 CG 的标量系数。
    std::vector<double> bins;
    const auto reduce=[&](const Math::Binary64Sum& terms) {
        terms.encode(bins);
        runtime.globalSum(bins);
        return Math::Binary64Sum::decode(bins);
    };
    const auto check=[&](bool ok,const char* why) {
        if(runtime.globalMinimum(ok?1.:0.)<.5)throw std::runtime_error(why);
    };
    Math::massCG(work.rows,apply,reduce,check,input.dragTolerance,input.dragIterations,iterations,residual);
}

} // namespace SF::SolverAlgorithm
