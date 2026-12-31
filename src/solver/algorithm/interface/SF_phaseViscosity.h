#pragma once
/// @file SF_phaseViscosity.h
/// @brief 由格心剪切率更新各相的正则幂律黏度。几何维度只决定调用者如何求速度梯度。
#include "core/config/types/SF_immiscible.h"
#include <cmath>
#include <cstddef>
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 对规范持有格先求液相，再求气相。无流变和 n=1 的相保留绑定时填入的材料黏度。
/// @param[in] model 由物性输入给出正的零剪切黏度、过渡剪切率及指数。
/// @param[in] owned 本区唯一持有的格号。
/// @param[in] shearRate 同一端点的 √(2D:D) [s⁻¹]，一列含邻区，跨度 N。
/// @param[in,out] phaseMu 调用者持有的液、气两列 [Pa·s]，跨度各 N。只改写变黏度相的持有格。
/// @return 新求的黏度是否均有限且严格为正。调用者合并剪切率检查，全区通过后再 COPY。
inline bool updatePhaseViscosities(const FDM::ImmiscibleInput& model,const std::vector<int>& owned,
                                   const std::vector<double>& shearRate,std::vector<double>& phaseMu) {
    bool valid=true;
    const auto evaluate=[&](const FDM::ImmiscibleInput::Material& phase,std::size_t offset) {
        if(!phase.variable())return;
        const double scale=phase.rheology->transitionRate;
        const double power=phase.rheology->index-1.;
        const double logMu=std::log(phase.mu);
        for(int c:owned) {
            const double rate=shearRate[c];
            double mu=phase.mu;
            if(rate>0.) {
                // 不形成大比值或其平方。小比值端用 log1p，极端幂指数连同量纲系数一起求指数。
                const double r=rate<=scale?rate/scale:scale/rate;
                const double logFactor=.5*std::log1p(r*r)+(rate<=scale?0.:std::log(rate)-std::log(scale));
                mu=std::exp(std::fma(power,logFactor,logMu));
            }
            phaseMu[offset+c]=mu;
            valid=valid && std::isfinite(mu) && mu>0.;
        }
    };
    evaluate(model.liquid,0);
    evaluate(model.gas,shearRate.size());
    return valid;
}

} // namespace SF::SolverAlgorithm
