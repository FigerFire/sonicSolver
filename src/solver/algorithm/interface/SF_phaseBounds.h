#pragma once
/// @file SF_phaseBounds.h
/// @brief 二维、三维非分向相通量的双侧极值与旧库存约束。按同一组规范行与面迭代，通信由绑定者提供。
#include "core/config/types/SF_immiscible.h"
#include "methods/math/discrete/SF_localFluxBounds.h"
#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 单个相扫掠区间的双侧可行性问题。D 个活动方向，输入输出都借用输运工作区。
/// @details target 与 accepted 用体积给体的少数相表示。约束行始终按气相损失、增益顺序发布，
///          所以相邻格即便采用不同的少数相，也能在唯一规范面取同一个交集。
template<int D>
struct PhaseBounds {
    using Array=std::vector<double>;
    using Row=Math::LocalFluxBounds<2*D>;
    const FDM::ImmiscibleInput& model;
    const Array& alpha;
    const Array& target;
    Array& accepted; ///< 递增法以选定基准开始，递减法以完整请求开始。仅最后一轮规范面值可生成物理通量。
    double *loss,*gain; ///< 两列各有 alpha.size() 项。持有行写，发布后由规范面读取。
    Array* envelope; ///< 可选上下界，按少数相和参考体积存放，留给后续的切向交换。
    std::vector<typename Row::TrialBudget>& budgets; ///< 递减试算独有，按规范格顺序紧排。
    Array& freeLimits; ///< 逐面库存核准独占。规范行写气相损失和增益的极值许可，COPY 后规范面取交。

    /// @return 原始请求与给体少数相确定的共同起点。格预算和规范面必须读同一基准，不能随试量改变。
    static double reference(const FDM::ImmiscibleInput& choice,double upwind,double request) {
        return choice.fctReference==FDM::ImmiscibleInput::FCTReference::LimitedDonor?
               Math::limitedDonorReference(upwind,request):upwind;
    }

    /// @param[in] grid,faces 规范格、轴步幅及规范面表。外侧面的 exterior 为外法向符号。
    /// @param[in] smallGas 判定给体气相是否采用直接乘积，含恰好一半时的约定。必须与最终发量一致。
    /// @param[in] measure 返回格体积比及入流、出流各自的上限。sweep 返回正轴方向的无量纲载流扫量。
    /// @param[in] boundary 接收格、轴、侧，内面返回空指针。只有实际物理流入参与边界极值。
    /// @param[in] check,publishRows,publishFaces 全域核验和两次不同方向的 COPY，所有分区按相同轮数进入。
    /// @details 首轮前，相邻格组成、总扫量和目标均须就绪。递增法还需基准份额的邻面副本。
    ///          最后一轮只写规范面，随后由物理气、液、质量通量的 COPY 一起发布。
    template<class Grid,class Faces,class SmallGas,class Measure,class Sweep,class Boundary,
             class Check,class PublishRows,class PublishFaces>
    void limit(const Grid& grid,const Faces& faces,SmallGas smallGas,Measure measure,Sweep sweep,
               Boundary boundary,Check check,PublishRows publishRows,PublishFaces publishFaces) {
        const int n=static_cast<int>(alpha.size());
        const auto minority=[&](double value){return smallGas(value)?value:1.-value;};
        const bool includeCell=model.fctStencil==FDM::ImmiscibleInput::FCTStencil::CellAndFaces;
        const bool descending=model.mulesFCT();
        // 递减试算尚未满足邻端全体约束。最后一轮从共同起点分配试算量，不能直接使用试算面。
        const int last=model.limiterPasses-int(!descending);
        bool valid=true;
        for(int pass=0;;++pass) {
            const bool trial=descending && pass!=last;
            const bool independent=!trial && !freeLimits.empty();
            const bool settle=descending && pass==last;
            const bool repeat=trial && pass>0;
            for(std::size_t i=0;i<grid.owned.size();++i) {
                const int c=grid.owned[i];
                const bool gas=smallGas(alpha[c]);
                const auto store=[&](typename Row::Limits row) {
                    loss[c]=gas?row.loss:row.gain;
                    gain[c]=gas?row.gain:row.loss;
                    if(independent) {
                        freeLimits[c]=gas?row.lossEnvelope:row.gainEnvelope;
                        freeLimits[n+c]=gas?row.gainEnvelope:row.lossEnvelope;
                    }
                    if(pass==last && envelope) {
                        (*envelope)[c]=row.lower;
                        (*envelope)[n+c]=row.upper;
                    }
                    valid=valid && row.valid;
                };
                if(repeat) {
                    std::array<double,2*D> next;
                    for(int d=0;d<D;++d) {
                        next[2*d]=accepted[d*n+c-grid.stride[d]];
                        next[2*d+1]=accepted[d*n+c];
                    }
                    store(budgets[i].next(next));
                    continue;
                }
                const auto [volume,capacity]=measure(c);
                const double z=minority(alpha[c]);
                // 空邻域只允许低阶基准。真实流入和活动邻格按同一个组分计入包络。
                double lo=includeCell?z:1.,hi=includeCell?z:0.,in=0.,out=0.;
                Row bounds;
                for(int d=0;d<D;++d)for(int sign:{-1,1}) {
                    const int t=c+sign*grid.stride[d],f=d*n+(sign>0?c:t);
                    const double q=sign*sweep(f);
                    const auto* patch=boundary(c,d,sign);
                    const double other=!patch?alpha[t]:q<0.?patch->gasFraction:alpha[c];
                    if(!patch || q<0.) {
                        const double adjacent=gas?other:1.-other;
                        lo=std::min(lo,adjacent);
                        hi=std::max(hi,adjacent);
                    }
                    const double donor=q<0.?other:alpha[c];
                    const double start=reference(model,minority(donor),target[f]);
                    const double previous=trial?target[f]:settle?start:accepted[f];
                    bounds.sides[2*d+(sign>0)]={q,start,previous,settle?accepted[f]:target[f],gas==smallGas(donor)};
                    if(q>0.)out+=q;
                    else in-=q;
                }
                store(trial?bounds.firstTrial(z,volume,lo,hi,budgets[i]):bounds.limit(z,volume,lo,hi,model.counterflow(),independent));
                valid=valid && in<=capacity && out<=capacity;
            }
            // 重复轮只会收缩已验证的请求，有限性随最后的库存核准一并判错。
            if(!repeat)
                check(valid,"Two-sided phase limiting needs a feasible low-order state, consistent face requests and in/out Courant sums <= 1/2");
            publishRows(independent);
            for(const auto& face:faces) {
                const int f=face.slot,l=face.lower,r=face.upper;
                const double q=sweep(f);
                if(q==0. || face.exterior*q<0.)continue;
                const int donor=face.exterior?face.interior():q>0.?l:r;
                const double old=descending?reference(model,minority(alpha[donor]),target[f]):accepted[f];
                const double end=settle?accepted[f]:target[f];
                if(end==old)continue;
                const bool positive=((end>old)==smallGas(alpha[donor]))==(q>0.);
                const double left=face.exterior<0?1.:positive?loss[l]:gain[l];
                const double right=face.exterior>0?1.:positive?gain[r]:loss[r];
                double candidate;
                if(independent) {
                    // 两端都在同一个给体份额坐标中取交。外部不设库存，下游可能发生单相逆流。
                    const double a=face.exterior<0?end:
                        Math::outflowFraction(old,end,left,freeLimits[(positive?0:n)+l],q>0.);
                    const double b=face.exterior>0?end:
                        Math::outflowFraction(old,end,right,freeLimits[(positive?n:0)+r],q<0.);
                    candidate=end>old?std::min(a,b):std::max(a,b);
                } else candidate=Math::fractionalStep(old,end,std::min(left,right));
                // 递减的是原始修正的比例。负修正要取较大份额才更接近基准。
                if(trial)accepted[f]=end>old?std::min(accepted[f],candidate):std::max(accepted[f],candidate);
                else accepted[f]=candidate;
            }
            if(pass==last)break;
            publishFaces();
        }
    }
};

} // namespace SF::SolverAlgorithm
