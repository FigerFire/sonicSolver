#pragma once

/// @file SF_constrainedProjection.h
/// @brief 以两次列主元 Householder QR 构造线性约束最小二乘的求值权重。

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SF::Math::Polynomial {

using Rows = std::vector<std::vector<double>>;

struct ConstrainedProjection {
    Rows weights;
    std::vector<double> offset;
    double constraintError = 0.;
    double reproductionError = 0.;
    double maxRowSum = 0.;
};

namespace Detail {
/// @brief 按列存储的薄 QR。列按二范数缩放，返回向量的坐标顺序仍是原矩阵的列序。
class PivotedQR {
    Rows columns_, reflectors_;
    std::vector<int> permutation_;
    std::vector<double> scales_;

    void reflect(int j, std::vector<double>& x) const {
        const auto& v=reflectors_[j];
        const double a=2.*std::inner_product(v.begin()+j,v.end(),x.begin()+j,0.);
        for (std::size_t i=j;i<x.size();++i) x[i]-=a*v[i];
    }

public:
    PivotedQR(Rows columns,const std::string& name): columns_(std::move(columns)) {
        const int n=static_cast<int>(columns_.size());
        const int m=n ? static_cast<int>(columns_[0].size()) : 0;
        if (!n || m<n) throw std::runtime_error(name+": insufficient rows for full column rank");
        for (int j=0;j<n;++j) {
            auto& col=columns_[j];
            if (static_cast<int>(col.size())!=m) throw std::runtime_error(name+": inconsistent column length");
            double norm=0.;
            for (double v:col) norm=std::hypot(norm,v);
            if (!(norm>0.) || !std::isfinite(norm)) throw std::runtime_error(name+": zero or non-finite column");
            for (double& v:col) v/=norm;
            scales_.push_back(norm);
            permutation_.push_back(j);
        }
        for (int j=0;j<n;++j) {
            double best=0.;
            int pivot=j;
            for (int k=j;k<n;++k) {
                const auto& c=columns_[k];
                const double sq=std::inner_product(c.begin()+j,c.end(),c.begin()+j,0.);
                if (sq>best) { best=sq; pivot=k; }
            }
            if (!(best>1.e-24) || !std::isfinite(best))
                throw std::runtime_error(name+": numerical rank "+std::to_string(j)+" of "+std::to_string(n));
            std::swap(columns_[j],columns_[pivot]);
            std::swap(permutation_[j],permutation_[pivot]);
            auto& v=reflectors_.emplace_back(columns_[j]);
            v[j]+=std::copysign(std::sqrt(best),v[j]);
            const double norm=std::sqrt(std::inner_product(v.begin()+j,v.end(),v.begin()+j,0.));
            for (int i=j;i<m;++i) v[i]/=norm;
            for (int k=j;k<n;++k) reflect(j,columns_[k]);
        }
    }

    /// @brief Q^T x，末尾分量是在转置矩阵零空间内的正交坐标。
    void coordinates(std::vector<double>& x) const {
        for (std::size_t j=0;j<reflectors_.size();++j) reflect(static_cast<int>(j),x);
    }

    /// @brief 对原矩阵求 min ||Ax-b||₂。按置换逆序恢复变量及列尺度。
    std::vector<double> solve(std::vector<double> b) const {
        if (b.size()!=columns_.front().size()) throw std::invalid_argument("QR right-hand side size");
        coordinates(b);
        const int n=static_cast<int>(columns_.size());
        std::vector<double> x(n);
        for (int j=n-1;j>=0;--j) {
            for (int k=j+1;k<n;++k) b[j]-=columns_[k][j]*b[k];
            b[j]/=columns_[j][j];
            const int index=permutation_[j];
            x[index]=b[j]/scales_[index];
            if (!std::isfinite(x[index])) throw std::runtime_error("Non-finite least squares solution");
        }
        return x;
    }

    /// @brief 满列秩 A 的最小范数解 A^T w=b。只解所需的求值行。
    std::vector<double> functional(const std::vector<double>& b) const {
        const int n=static_cast<int>(columns_.size());
        std::vector<double> w(columns_[0].size(),0.);
        for (int j=0;j<n;++j) {
            const int p=permutation_[j];
            const auto& col=columns_[j];
            w[j]=(b[p]/scales_[p]-std::inner_product(col.begin(),col.begin()+j,w.begin(),0.))/col[j];
        }
        for (int j=n-1;j>=0;--j) reflect(j,w);
        return w;
    }
};
} // namespace Detail

/// @brief 满列秩最小二乘。输入按列存储，缺秩抛错，不加正则项。
inline std::vector<double> leastSquaresColumns(Rows columns,std::vector<double> rhs,const std::string& name) {
    return Detail::PivotedQR(std::move(columns),name).solve(std::move(rhs));
}

/// @brief 多个右端共用一次列主元分解，每个右端及其解各占一行。
inline Rows leastSquaresMultiple(Rows columns,Rows rhs,const std::string& name) {
    const Detail::PivotedQR qr(std::move(columns),name);
    for (auto& row:rhs) row=qr.solve(std::move(row));
    return rhs;
}

/// @brief 对增广约束同步做两遍正交化。只消除相容的相关行，不改变供体矩阵的秩要求。
inline void independentConstraints(Rows& rows,std::vector<double>& rhs) {
    if (rows.empty() || (!rhs.empty() && rhs.size()!=rows.size()))
        throw std::invalid_argument("Invalid joint constraint dimensions");
    const auto n=rows.front().size();
    Rows q;
    std::vector<double> d;
    const auto inner=[](const auto& a,const auto& b){return std::inner_product(a.begin(),a.end(),b.begin(),0.);};
    for (std::size_t i=0;i<rows.size();++i) {
        auto& a=rows[i];
        if (a.size()!=n) throw std::invalid_argument("Invalid constraint width");
        double b=rhs.empty()?0.:rhs[i],scale=std::sqrt(inner(a,a)),magnitude=std::abs(b);
        if (!std::isfinite(scale)||!std::isfinite(b)) throw std::runtime_error("Invalid joint constraint");
        for (int pass=0;pass<2;++pass) for (std::size_t j=0;j<q.size();++j) {
            double t=inner(a,q[j]);
            if (t==0.) continue;
            for (std::size_t k=0;k<n;++k) a[k]-=t*q[j][k];
            b-=t*d[j];
            magnitude+=std::abs(t*d[j]);
        }
        double length=std::sqrt(inner(a,a));
        if (!std::isfinite(length)||!std::isfinite(b)) throw std::runtime_error("Invalid constraint reduction");
        if (length<=1.e-12*scale) {
            if (std::abs(b)>1.e-11*(1.+magnitude))
                throw std::runtime_error("Conflicting constraints at row "+std::to_string(i));
            continue;
        }
        for (auto& v:a) v/=length;
        q.push_back(std::move(a));
        d.push_back(b/length);
    }
    rows=std::move(q);
    if (!rhs.empty()) rhs=std::move(d);
}

/// @brief 预计算 Cc=d 下 min ||Ac-z||₂ 的仿射求值 Bc=Wz+offset。
/// @param[in] rhs d 的每一行，省略表示齐次约束。
/// @param[in] samples A 的行。加权时 A、z 必须使用相同的行缩放。
/// @param[in] constraints 独立硬约束 C 的行。要求非空，满秩时直接计算约束唯一解。
/// @param[in] targets B 的行，列与 A、C 同序。
/// @return W、无量纲约束与多项式再现误差、最大绝对行和。任一 QR 缺秩均拒绝。
inline ConstrainedProjection constrainedProjection(
        const Rows& samples,const Rows& constraints,const Rows& targets,
        const std::vector<double>& rhs={}) {
    const std::size_t r=constraints.size(), n=r ? constraints.front().size() : 0;
    if (!r || r>n || targets.empty() || samples.size()<n-r)
        throw std::runtime_error("Constrained projection: insufficient observations or invalid constraint dimensions");
    const Detail::PivotedQR basis(constraints,"Wall constraints");
    ConstrainedProjection out;
    std::vector<double> particular, predicted;
    if (!rhs.empty()) {
        if (rhs.size()!=r) throw std::runtime_error("Constraint RHS dimension mismatch");
        particular=basis.functional(rhs);
        for (std::size_t i=0;i<r;++i) {
            const double fitted=std::inner_product(particular.begin(),particular.end(),constraints[i].begin(),0.);
            const double err=std::abs(fitted-rhs[i])/(1.+std::abs(rhs[i]));
            if (!std::isfinite(err)) throw std::runtime_error("Invalid constraint RHS");
            out.constraintError=std::max(out.constraintError,err);
        }
    }
    // Q = [Y Z] comes from QR(C^T). Only the Z coordinates enter the fit.
    const auto restrictRow=[&](std::vector<double> a) {
        if (a.size()!=n) throw std::runtime_error("Constrained projection: inconsistent row length");
        basis.coordinates(a);
        a.erase(a.begin(),a.begin()+r);
        for (double v:a) if (!std::isfinite(v)) throw std::runtime_error("Non-finite null-space coordinates");
        return a;
    };
    for (const auto& c:constraints) {
        const double norm=std::sqrt(std::inner_product(c.begin(),c.end(),c.begin(),0.));
        for (double v:restrictRow(c)) out.constraintError=std::max(out.constraintError,std::abs(v)/norm);
    }
    if (r==n) {
        if (out.constraintError>1.e-11) throw std::runtime_error("Invalid fully prescribed constraints");
        for (const auto& target:targets) {
            if (target.size()!=n) throw std::invalid_argument("Invalid target size");
            out.weights.emplace_back(samples.size(),0.);
            out.offset.push_back(rhs.empty()?0.:std::inner_product(target.begin(),target.end(),particular.begin(),0.));
        }
        return out;
    }
    Rows az(n-r,std::vector<double>(samples.size()));
    for (std::size_t i=0;i<samples.size();++i) {
        const auto row=restrictRow(samples[i]);
        if (!rhs.empty()) predicted.push_back(std::inner_product(
            particular.begin(),particular.end(),samples[i].begin(),0.));
        for (std::size_t j=0;j<n-r;++j) az[j][i]=row[j];
    }
    const Detail::PivotedQR fit(az,"Visible donor matrix");
    for (const auto& target:targets) {
        auto b=restrictRow(target);
        auto& w=out.weights.emplace_back(fit.functional(b));
        // c=c0+Za. The fitted data are z-Ac0, so restore Bc0-WAc0 once per target.
        double shift=0.;
        if (!rhs.empty()) {
            shift=std::inner_product(particular.begin(),particular.end(),target.begin(),0.)
                -std::inner_product(w.begin(),w.end(),predicted.begin(),0.);
            if (!std::isfinite(shift)) throw std::runtime_error("Invalid affine projection");
        }
        out.offset.push_back(shift);
        double sum=0.;
        for (double v:w) sum+=std::abs(v);
        if (!std::isfinite(sum)) throw std::runtime_error("Non-finite constrained weights");
        out.maxRowSum=std::max(out.maxRowSum,sum);
        for (std::size_t j=0;j<b.size();++j) {
            const double value=std::inner_product(az[j].begin(),az[j].end(),w.begin(),0.);
            const double error=std::abs(value-b[j])/(1.+std::abs(b[j]));
            if (!std::isfinite(error)) throw std::runtime_error("Non-finite reproduction error");
            out.reproductionError=std::max(out.reproductionError,error);
        }
    }
    if (out.constraintError>1.e-11 || out.reproductionError>1.e-8)
        throw std::runtime_error("Constrained projection failed null-space or reproduction check");
    return out;
}

} // namespace SF::Math::Polynomial
