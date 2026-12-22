#pragma once
/// @file SF_oneSidedTaylor.h
/// @brief 等距单侧样本的向量 Taylor 导数表。两个同次 QR 拟合按光滑性非线性组合。

#include "SF_constrainedProjection.h"
#include "SF_projectionScale.h"
#include "SF_taylor.h"
#include <array>

namespace SF::Math::Polynomial {

/// @brief 样本坐标 -1,...,-2r。外推到 0，导数针对无量纲坐标，未除阶乘。
/// @details 短模板和宽模板均完整再现 r 次多项式。宽模板减小对等方差噪声的放大，
/// 光滑指标在相同的一个网格尺度上度量。几何权重只构建一次，缺秩直接报错。
class OneSidedTaylor {
    struct Candidate {
        Rows derivatives;
        double precision;
    };
    int degree_;
    std::array<Candidate,2> candidates_;

public:
    explicit OneSidedTaylor(int degree,double projectionCoefficient):degree_(degree) {
        if(degree<2) throw std::invalid_argument("Two distinct one-sided stencils require degree >= 2");
        for(int s=0;s<2;++s) {
            const int count=s==0 ? degree+1 : 2*degree;
            Rows columns(degree+1,std::vector<double>(count));
            std::vector<double> weights(count);
            for(int j=0;j<count;++j) {
                const double x=-(j+1.)/(2.*degree);
                weights[j]=projectionScale(projectionCoefficient,x*x);
                columns[0][j]=weights[j];
                for(int d=1;d<=degree;++d) columns[d][j]=x*columns[d-1][j];
            }
            const Detail::PivotedQR qr(std::move(columns),"One-sided Taylor projection");
            auto& candidate=candidates_[s];
            for(int d=0;d<=degree;++d) {
                std::vector<double> target(degree+1);
                target[d]=Taylor::factorial(d)/std::pow(2.*degree,d);
                auto& row=candidate.derivatives.emplace_back(qr.functional(target));
                for(int j=0;j<count;++j) row[j]*=weights[j];
            }
            const auto& row=candidate.derivatives.front();
            candidate.precision=1./std::inner_product(row.begin(),row.end(),row.begin(),0.);
        }
    }

    /// @param[in] values 从近到远的样本，必须提供两套完整支撑。
    /// @param[in] scales 正的分量尺度，使不同单位的光滑指标可相加。
    /// @param[out] result 包含值和 1...r 阶导数，各分量共用非线性权重。
    /// @param[in] components 只读取前 components 个分量，未启用的分量不影响光滑指标，输出为零。
    template<std::size_t N>
    void project(const std::vector<std::array<double,N>>& values,const std::array<double,N>& scales,
                 std::vector<std::array<double,N>>& result,std::size_t components=N) const {
        if(values.size()!=std::size_t(2*degree_)) throw std::invalid_argument("Incomplete one-sided samples");
        if(!components || components>N) throw std::invalid_argument("Invalid Taylor component count");
        for(std::size_t v=0;v<components;++v) if(!(scales[v]>0.) || !std::isfinite(scales[v]))
            throw std::domain_error("Invalid Taylor component scale");
        result.assign(degree_+1,{});
        double total=0.;
        for(const auto& candidate:candidates_) {
            std::vector<std::array<double,N>> jet(degree_+1);
            double beta=0.;
            for(int d=0;d<=degree_;++d) {
                const auto& row=candidate.derivatives[d];
                // Remove the reference before applying signed weights to preserve constants exactly.
                for(std::size_t j=1;j<row.size();++j)
                    for(std::size_t v=0;v<components;++v) jet[d][v]+=row[j]*(values[j][v]-values[0][v]);
                if(d>0) for(std::size_t v=0;v<components;++v) {
                    const double a=jet[d][v]/(Taylor::factorial(d)*scales[v]);
                    beta+=a*a;
                }
            }
            const double denom=1.e-12+beta;
            const double weight=candidate.precision/(denom*denom);
            if(!(weight>0.) || !std::isfinite(weight)) throw std::domain_error("Non-finite one-sided Taylor weight");
            total+=weight;
            for(int d=0;d<=degree_;++d) for(std::size_t v=0;v<components;++v)
                result[d][v]+=weight/total*(jet[d][v]-result[d][v]);
        }
        for(std::size_t v=0;v<components;++v) result[0][v]+=values[0][v];
    }
};
}
