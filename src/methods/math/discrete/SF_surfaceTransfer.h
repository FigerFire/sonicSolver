#pragma once
/// @file SF_surfaceTransfer.h
/// @brief 有限截面的局部测度分配和伴随回传。只读已就绪的邻接行，不交换数据。
#include "SF_compensatedDot.h"
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace SF::Math {

/// @brief 混合格内截面。位置相对本格格心，格宽和位置共用长度单位 h，测度除以 h^(D-1)。
template<std::size_t D>
struct SurfaceSample {
    std::array<double,D> normal,centre,width;
    double area;

    /// @return 关于两截面对称的紧支撑权。法向从同一相指向另一相。shift 为相邻格索引增量。
    double kernel(const SurfaceSample& other,const std::array<int,D>& shift) const {
        double cosine=0.,distance2=0.,offset=0.;
        for(std::size_t d=0;d<D;++d) {
            const double x=shift[d]*(.5*(width[d]+other.width[d]))+(other.centre[d]-centre[d]);
            cosine+=normal[d]*other.normal[d];
            distance2+=x*x;
            offset+=.5*(normal[d]+other.normal[d])*x;
        }
        // 对向薄膜、法向错开半格及以上或相距至少两格的截面不在同一个局部面片内。
        if(cosine<=0. || distance2>=4. || std::abs(offset)>=.5)return 0.;
        const double w=cosine*(1.-.25*distance2)*(1.-4.*offset*offset);
        return w*w;
    }
};

/// @brief 以真实截面测度 A_i 离散 P = B M^{-1} B^T A。每个实例仅服务一次冻结几何。
/// @details B_ij = K_ij A_j / S_i，S_i = Σ_j K_ij A_j。M_j 为分到面片 j 的总测度。
/// 只存本地持有行，列含一层邻格。伴随聚合利用 K 的对称性从同一份邻接表读取，
/// 不将邻区局部贡献误作状态副本。所有行含自身，常曲率用差分形式精确再现。
class SurfaceTransfer {
    struct Link {
        int cell;
        double gather,back;
    };
    struct Row {
        int cell;
        std::size_t begin,end;
    };
    std::vector<Link> links_;
    std::vector<Row> rows_;
    using Array=std::vector<double>;
public:
    /// @brief 在当前未封口行追加邻格 j。kernel 为 K_ij，area 为 A_j。
    void add(int j,double kernel,double area) {
        links_.push_back({j,kernel,kernel*area});
    }

    /// @brief 在本格行加入 K_ii=1，完成回传权 B 并写 share[i]=A_i/S_i。失败表示测度不可表示。
    bool finish(int i,double area,Array& share) {
        const auto start=rows_.empty()?0:rows_.back().end;
        add(i,1.,area);
        rows_.push_back({i,start,links_.size()});
        double sum=0.;
        for(auto j=start;j<links_.size();++j)sum+=links_[j].back;
        if(!(area>0. && sum>0. && std::isfinite(sum)))return false;
        share[i]=area/sum;
        for(auto j=start;j<links_.size();++j)links_[j].back/=sum;
        return share[i]>0. && share[i]<=1.;
    }

    /// @brief 所有 share 副本就绪后，将每条边的核值就地换为面片聚合权 K_ji (A_i/S_i) / (M_j/A_j)。
    /// @return 只允许在每个冻结几何上调用一次。任一非正或非有限测度令本次装配失败。
    bool normalize(const Array& share) {
        for(const auto& row:rows_) {
            double sum=0.;
            for(auto j=row.begin;j<row.end;++j) {
                auto& link=links_[j];
                link.gather*=share[link.cell];
                sum+=link.gather;
            }
            if(!(sum>0. && std::isfinite(sum)))return false;
            for(auto j=row.begin;j<row.end;++j)links_[j].gather/=sum;
        }
        return true;
    }

    /// @brief 从一层就绪的截面量 x 形成面片均值。写 patch 的本区混合格行，不覆盖 x。
    void gather(const Array& x,Array& patch) const {
        for(const auto& row:rows_) {
            const double origin=x[row.cell];
            CompensatedDot mean(origin);
            for(auto j=row.begin;j<row.end;++j) {
                const auto& link=links_[j];
                mean.addProduct(link.gather,x[link.cell]-origin);
            }
            patch[row.cell]=mean.value();
        }
    }

    /// @brief 面片均值就绪后写 y=(I-P)x 的本区混合格行。y 与 x 允许同址，均不能与 patch 同址。
    void defect(const Array& x,const Array& patch,Array& y) const {
        for(const auto& row:rows_) {
            const double origin=x[row.cell];
            CompensatedDot error(0.);
            for(auto j=row.begin;j<row.end;++j) {
                const auto& link=links_[j];
                error.addProduct(link.back,origin-patch[link.cell]);
            }
            y[row.cell]=error.value();
        }
    }
};

} // namespace SF::Math
