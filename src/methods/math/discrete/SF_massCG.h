#pragma once
/// @file SF_massCG.h
/// @brief 逐行正质量内积的共轭梯度迭代，分区无关的逐项求和与真实残差终检。
#include "SF_binary64Sum.h"
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace SF::Math {

/// @brief 首次从 x=0 得到 -b，迭代计算 A p，终检必须实际计算 A x-b。
enum class MassAction {Initial,Product,TrueResidual};

/// @brief 求 M 内积下对称正定的 A x=b。空本地行也要参与同样的操作。
/// @param[in,out] rows 规范行含正数 mass 和同长分量数组 x、residual、direction、image，初解须为零。
/// @param[in] apply 按 MassAction 写 image。求解成功时，调用方可读取末次真实残差作用留下的附加物理量。
/// @param[in] reduce 接收未在本地舍入的位段累加器，返回所有规范项精确加和后舍入的 binary64。
/// @param[in] require 所有分区同序检查本地条件；任一区失败必须全体退出。
/// @param[out] iterations,relative 实际迭代数和真实相对残差。零右端经全域非零性核验后两者均为零。
template<class Rows,class Apply,class Reduce,class Require>
void massCG(Rows& rows,Apply apply,Reduce reduce,Require require,double tolerance,int limit,
            int& iterations,double& relative) {
    iterations=0;
    relative=0.;
    const auto normSquared=[&](bool checking) {
        Binary64Sum terms;
        bool nonzero=false;
        for(const auto& row:rows) {
            const auto& v=checking?row.image:row.residual;
            for(double component:v) {
                nonzero=nonzero || component!=0.;
                terms.add((row.mass*component)*component);
            }
        }
        const double sum=reduce(terms);
        if(!(sum>=0. && std::isfinite(sum)))throw std::runtime_error("Unrepresentable massCG residual norm");
        if(sum==0.)require(!nonzero,"Underflow of a nonzero global massCG residual norm");
        return sum;
    };
    apply(MassAction::Initial);
    for(auto& row:rows)for(std::size_t d=0;d<row.x.size();++d)row.direction[d]=row.residual[d]=-row.image[d];
    double rr=normSquared(false);
    const double initial=std::sqrt(rr);
    // 恰为零的右端直接保留初次真实作用，不能把未求值的空行当成零残差。
    if(initial>0.)for(;;) {
        apply(MassAction::Product);
        Binary64Sum terms;
        for(const auto& row:rows)for(std::size_t d=0;d<row.x.size();++d)terms.add((row.mass*row.direction[d])*row.image[d]);
        const double product=reduce(terms);
        if(!(product>0. && std::isfinite(product)))
            throw std::runtime_error("Non-positive or non-finite CG direction product in massCG");
        const double step=rr/product;
        for(auto& row:rows)for(std::size_t d=0;d<row.x.size();++d) {
            row.x[d]+=step*row.direction[d];
            row.residual[d]-=step*row.image[d];
        }
        ++iterations;
        const double next=normSquared(false);
        if(std::sqrt(next)/initial<=tolerance || iterations==limit) {
            apply(MassAction::TrueResidual);
            relative=std::sqrt(normSquared(true))/initial;
            if(relative<=tolerance)break;
            if(next==0. || iterations==limit) {
                std::ostringstream error;
                error<<"massCG true relative residual "<<relative<<" exceeds "
                     <<tolerance<<" after "<<iterations<<" CG iterations";
                throw std::runtime_error(error.str());
            }
        }
        for(auto& row:rows)for(std::size_t d=0;d<row.x.size();++d)row.direction[d]=row.residual[d]+(next/rr)*row.direction[d];
        rr=next;
    }
}
} // namespace SF::Math
