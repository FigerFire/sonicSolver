#pragma once
/// @file SF_repeatedProjection.h
/// @brief 分量共用同一采样矩阵时，用一次正交变换压缩带耦合约束的最小二乘问题。
#include "SF_constrainedProjection.h"

namespace SF::Math::Polynomial {
/// @brief A = Q [R;0]。对每个分量只保留 R，最小二乘目标仅少一个与解无关的常数。
/// 单分量 A 可以缺秩，只有施加全部硬约束后才能判定解是否唯一。
class RepeatedProjection {
    using Row=std::vector<double>;
    Rows rows_,reflectors_;
    std::size_t count_,width_;

    void reflect(std::size_t j,Row& x) const {
        const auto& v=reflectors_[j];
        const double s=2.*std::inner_product(v.begin()+j,v.end(),x.begin()+j,0.);
        for(std::size_t i=j;i<count_;++i) x[i]-=s*v[i];
    }
public:
    /// @param[in] columns 按列给出的加权标量矩阵 A。compress=false 保留原行顺序及舍入路径。
    explicit RepeatedProjection(Rows columns,bool compress=true):
        count_(columns.empty()?0:columns.front().size()),width_(columns.size()) {
        if(!count_) throw std::invalid_argument("Empty sampling matrix");
        for(const auto& col:columns) if(col.size()!=count_)
            throw std::invalid_argument("Inconsistent sample count");
        if(compress && count_>width_) {
            for(std::size_t j=0;j<width_;++j) {
                auto& v=reflectors_.emplace_back(columns[j]);
                const double sq=std::inner_product(v.begin()+j,v.end(),v.begin()+j,0.);
                if(!std::isfinite(sq)) throw std::runtime_error("Invalid sample column");
                if(sq==0.) {
                    if(std::any_of(v.begin()+j,v.end(),[](double x){return x!=0.;}))
                        throw std::runtime_error("Sample column norm underflow");
                    continue; // An exactly zero tail is already triangular. Q_j = I.
                }
                v[j]+=std::copysign(std::sqrt(sq),v[j]);
                const double s=std::sqrt(std::inner_product(v.begin()+j,v.end(),v.begin()+j,0.));
                if(!(s>0.) || !std::isfinite(s)) throw std::runtime_error("Invalid Householder norm");
                for(std::size_t i=j;i<count_;++i) v[i]/=s;
                for(std::size_t k=j;k<width_;++k) reflect(j,columns[k]);
            }
        }
        rows_.assign(reflectors_.empty()?count_:width_,Row(width_));
        for(std::size_t i=0;i<rows_.size();++i)
            for(std::size_t j=0;j<width_;++j) rows_[i][j]=columns[j][i];
    }

    /// @brief 分量按连续列块排列。返回的求值权重按原采样点排列，每点内分量连续。
    /// @param[in] targets 每个分量在同一目标上的标量求值行。
    ConstrainedProjection project(std::size_t components,const Rows& constraints,
                                  const Row& targets,const Row& rhs={}) const {
        return projectMany(components,constraints,Rows{targets},rhs);
    }

    /// @brief 共用设计矩阵和硬约束，一次分解求多个目标的线性权重及仿射偏移。
    /// @param[in] targets 按目标顺序给出标量求值行，各分量用相同的基函数。
    /// @return 第 i 个目标的第 v 个分量对应 weights 和 offset 的 i*components+v 行。
    /// 约束和再现误差报告整组目标的最大值。
    ConstrainedProjection projectMany(std::size_t components,const Rows& constraints,
                                      const Rows& targets,const Row& rhs={}) const {
        if(!components || targets.empty()) throw std::invalid_argument("Empty projection target");
        Rows system(rows_.size()*components,Row(width_*components));
        for(std::size_t v=0;v<components;++v)
            for(std::size_t i=0;i<rows_.size();++i)
                std::copy(rows_[i].begin(),rows_[i].end(),system[i*components+v].begin()+v*width_);
        Rows values;
        values.reserve(components*targets.size());
        for(const auto& target:targets) {
            if(target.size()!=width_) throw std::invalid_argument("Invalid component target");
            for(std::size_t v=0;v<components;++v) {
                auto& row=values.emplace_back(width_*components,0.);
                std::copy(target.begin(),target.end(),row.begin()+v*width_);
            }
        }
        auto out=constrainedProjection(system,constraints,values,rhs);
        if(reflectors_.empty()) return out;
        out.maxRowSum=0.;
        for(auto& row:out.weights) {
            row.resize(count_*components);
            double sum=0.;
            for(std::size_t v=0;v<components;++v) {
                Row w(count_);
                for(std::size_t i=0;i<rows_.size();++i) w[i]=row[i*components+v];
                for(std::size_t j=reflectors_.size();j>0;--j) reflect(j-1,w);
                for(std::size_t i=0;i<count_;++i) {
                    row[i*components+v]=w[i];
                    sum+=std::abs(w[i]);
                }
            }
            if(!std::isfinite(sum)) throw std::runtime_error("Invalid expanded projection weights");
            out.maxRowSum=std::max(out.maxRowSum,sum);
        }
        return out;
    }
};
} // namespace SF::Math::Polynomial
