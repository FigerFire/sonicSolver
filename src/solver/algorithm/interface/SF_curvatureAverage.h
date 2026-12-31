#pragma once
/// @file SF_curvatureAverage.h
/// @brief 在同一时刻的切线或切面上安排测度守恒平均。与面张力、体积推进及压力求解独立。
#include "methods/math/discrete/SF_surfaceTransfer.h"
#include <exception>
#include <string>
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 从当前已闭合的格曲率求 Pκ 或 (2P−P²)κ。只写持有的混合格，物理量仍由区间末端发布。
/// @param[in] stride,owned 各轴一格增量和本区规范格，含一层棱角的 alpha、几何和活动标记须可读。
/// @param[in] sample 仅在活动混合格调用，按实际 PLIC 返回以公共 h 为尺度的截面几何。
/// @param[in] publish 把一个值及可选的测度份额 COPY 一层，空界面分区也要参加。
/// @param[in] require 由现有网格运行接口统一检查测度、几何和结果。
/// @param[in,out] curvature 当前曲率 [1/m]，返回时外层失效，由原几何操作按面力模板重新发布。
template<std::size_t D,class Cells,class Active,class Sample,class Publish,class Require>
void averageCurvature(const std::array<int,D>& stride,const Cells& owned,const std::vector<double>& alpha,
                      std::vector<double>& curvature,bool corrected,Active active,Sample sample,
                      Publish publish,Require require) {
    static_assert(D==2 || D==3);
    const auto mixed=[&](int c){return alpha[c]>0. && alpha[c]<1.;};
    Math::SurfaceTransfer transfer;
    std::vector<double> share(curvature.size());
    bool valid=true;
    std::string message="Curvature averaging needs positive finite measures and valid cut centroids";
    try {
        // 切面量只依赖冻结气量和法向。仅缓存实际读到的混合格，不建全网格稠密几何表。
        std::vector<int> lookup(curvature.size(),-1);
        std::vector<Math::SurfaceSample<D>> cuts;
        const auto point=[&](int c)->const Math::SurfaceSample<D>& {
            if(lookup[c]<0) {
                lookup[c]=static_cast<int>(cuts.size());
                cuts.push_back(sample(c));
            }
            return cuts[lookup[c]];
        };
        for(int c:owned)if(mixed(c)) {
            const auto origin=point(c); // 后续增容可能改变缓存地址。
            constexpr int depth=D==3?1:0;
            for(int k=-depth;k<=depth;++k)for(int j=-1;j<=1;++j)for(int i=-1;i<=1;++i) {
                if(!(i || j || k))continue;
                int t=c+i*stride[0]+j*stride[1];
                std::array<int,D> shift{i,j};
                if constexpr(D==3) {
                    t+=k*stride[2];
                    shift[2]=k;
                } else {
                    // 两个格只隔着凹角相触时没有流体内的两步面邻接路径。
                    if(i && j && !active(c+i*stride[0]) && !active(c+j*stride[1]))continue;
                }
                if(!active(t) || !mixed(t))continue;
                const auto& other=point(t);
                const double w=origin.kernel(other,shift);
                if(w!=0.)transfer.add(t,w,other.area);
            }
            if(!transfer.finish(c,origin.area,share))valid=false;
        }
    } catch(const std::exception& e) {valid=false;message+=". ";message+=e.what();}
    require(valid,message.c_str());
    publish("volume.curvatureInput",curvature,&share);
    require(transfer.normalize(share),"Curvature averaging needs positive total assigned measure per surface patch");
    // 归一化后份额不再有消费者。两轮都使用同一份冻结权重，回传前只读已发布的面片均值。
    auto& error=share;
    std::vector<double> patch(curvature.size());
    transfer.gather(curvature,patch);
    publish("volume.curvaturePatch",patch,nullptr);
    transfer.defect(curvature,patch,error);
    if(corrected) {
        publish("volume.curvatureDefect",error,nullptr);
        transfer.gather(error,patch);
        publish("volume.curvatureDefectPatch",patch,nullptr);
        transfer.defect(error,patch,error);
    }
    for(int c:owned)if(mixed(c)) {
        curvature[c]-=error[c];
        valid=valid && std::isfinite(curvature[c]);
    }
    require(valid,"Curvature averaging produced a non-finite inverse length");
}

} // namespace SF::SolverAlgorithm
