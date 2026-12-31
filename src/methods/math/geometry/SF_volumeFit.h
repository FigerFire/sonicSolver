#pragma once
/// @file SF_volumeFit.h
/// @brief 以中心格体积分数为约束，沿单位法向的切空间拟合邻格体积。仅作用于已准备的局部几何。
#include "SF_planarCut.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace SF::Math::Geometry {

/// @brief 一轮带单位阻尼的切向最小二乘。二维一维切向，三维二维切向。
/// @details 权重由格心距离指定。记录真实体积差的平方和，与仅用于本轮步幅的阻尼分开。
template<std::size_t D>
class VolumeTangent {
    static_assert(D==2 || D==3);
    using Vec=std::array<double,D>;
    Vec n_,u_{},v_{};
    double uu_=1.,uv_=0.,vv_=1.,gu_=0.,gv_=0.,error_=0.;
    // 二阶项以 h 为公共长度尺度，一格均匀坐标的二阶矩 1/12 给出固定的平直先验。
    double uk_=0.,vk_=0.,kk_=1./12.,gk_=0.;
    static double dot(const Vec& a,const Vec& b) {
        double product=0.;
        for(std::size_t i=0;i<D;++i)product+=a[i]*b[i];
        return product;
    }
public:
    /// @param[in] n 物理平面中由气相指向液相的单位向量。各轴使用相同长度单位。
    explicit VolumeTangent(const Vec& n):n_(n) {
        if constexpr(D==2)u_={-n[1],n[0]};
        else {
            // 选与 n 最不平行的轴作叉积，避免竖直界面附近的病态角参数。
            int k=0;
            for(int d=1;d<3;++d)if(std::abs(n[d])<std::abs(n[k]))k=d;
            const int i=(k+1)%3,j=(k+2)%3;
            const double r=std::hypot(n[i],n[j]);
            if(!(r>0.))throw std::domain_error("Volume fit requires a resolved unit normal");
            u_[i]=-n[j]/r;
            u_[j]=n[i]/r;
            v_[i]=-n[k]*u_[j];
            v_[j]=n[k]*u_[i];
            v_[k]=r;
        }
    }

    /// @param[in] residual 当前平面在邻格预测的气率减实际气率。
    /// @param[in] gradient 切面量除以格体积，再乘中心切面质心减邻格切面质心。纯侧的导数为零。
    /// @param[in] weight 正无量纲权重。累加误差平方与切向正规方程，不缓存邻格。
    void add(double residual,const Vec& gradient,double weight) {
        const double a=dot(u_,gradient);
        gu_+=weight*residual*a;
        uu_+=weight*a*a;
        if constexpr(D==3) {
            const double b=dot(v_,gradient);
            gv_+=weight*residual*b;
            uv_+=weight*a*b;
            vv_+=weight*b*b;
        }
        error_+=weight*residual*residual;
    }

    /// @brief 从中心及一个邻格的真实混合截面，装配含单个等向弯曲量的截距方程。
    /// @details 两个质心和二阶矩均在各自格心系内。邻格平移后以 n·质心取截距，
    ///          它对 n 的导数正好是质心。二阶列在本次切向线性化期间冻结。
    void addOffset(const Vec& origin,double origin2,const Vec& neighbour,double neighbour2,
                   const Vec& delta,double gas) {
        Vec difference;
        for(std::size_t d=0;d<D;++d)difference[d]=delta[d]+neighbour[d]-origin[d];
        const double r=dot(n_,difference);
        const double r2=dot(delta,delta);
        const double bend=.5*(neighbour2-origin2+r2)+dot(delta,neighbour);
        const double weight=4.*gas*(1.-gas)/r2;
        add(r,difference,weight);
        uk_+=weight*dot(u_,difference)*bend;
        if constexpr(D==3)vk_+=weight*dot(v_,difference)*bend;
        kk_+=weight*bend*bend;
        gk_+=weight*r*bend;
    }

    /// @brief 每轮累积完所有混合截面后消去局部标量曲率。它不作为物理场发布。
    /// @details 截距无有效观测时，目标只剩平直先验与零步幅的正定罚项，最优增量为零。
    void eliminateBend() {
        if(!(kk_>0. && std::isfinite(kk_)))throw std::domain_error("Nonfinite cut moment metric");
        uu_-=uk_*uk_/kk_;
        uv_-=uk_*vk_/kk_;
        vv_-=vk_*vk_/kk_;
        gu_-=uk_*gk_/kk_;
        gv_-=vk_*gk_/kk_;
        error_-=gk_*gk_/kk_;
    }

    /// @return 实际加权平方和。截距模式包含最优弯曲的先验代价。
    double error() const {
        if(!(error_>=0. && std::isfinite(error_)))throw std::domain_error("Invalid volume fit objective");
        return error_;
    }

    /// @return 解 (I + Jᵀ W J) δ = −Jᵀ W e 后归一化的试探方向。正则项是每轮数学定义的一部分。
    Vec trial() const {
        const double det=uu_*vv_-uv_*uv_;
        if(!(det>0. && std::isfinite(det)))throw std::domain_error("Volume fit lost positive definiteness");
        const double du=(uv_*gv_-vv_*gu_)/det,dv=(uv_*gu_-uu_*gv_)/det;
        Vec value;
        for(std::size_t d=0;d<D;++d)value[d]=n_[d]+du*u_[d]+dv*v_[d];
        const double norm=std::sqrt(dot(value,value));
        if(!(norm>0. && std::isfinite(norm)))throw std::domain_error("Nonfinite volume fit trial normal");
        for(double& x:value)x/=norm;
        return value;
    }
};

/// @brief 平面邻格的实际矩形，坐标以中心格的格心为原点，两个轴共用同一尺度。
struct FitRectangle {
    std::array<double,2> offset,width;
    double gas;
};

/// @brief 最小化真实邻格与延伸半平面的气率误差或混合格截距残差。每个候选重求中心截距。
/// @param[in] osculating 以同向等面积截线的二阶矩吸收等向弯曲，仅用于法向估计。
/// @param[in] normal 物理单位法向，width 是中心格的两个边长，gas 为中心混合格气率。
/// @param[in] cells 实际活动邻格，仅前 count 条有效。passes 为定长的切向迭代数。
/// @return 初始和各轮候选中误差最小者，同分保留较早方向。不会写回气量。
inline std::array<double,2> fitAreaNormal(std::array<double,2> normal,const std::array<double,2>& width,
                    double gas,const std::array<FitRectangle,8>& cells,int count,int passes,bool osculating) {
    if(count<=0 || count>8 || passes<=0)throw std::invalid_argument("Area fit needs a nonempty stencil and positive passes");
    auto result=normal;
    double best=0.;
    for(int it=0;;++it) {
        VolumeTangent<2> fit(normal);
        const double a=normal[0]*width[0],b=normal[1]*width[1];
        const PlanarCut cut(a,b,gas);
        const auto line=cut.segment();
        const double intercept=cut.offset()*std::hypot(a,b);
        const double cx=.5*width[0]*(line.a.x+line.b.x),cy=.5*width[1]*(line.a.y+line.b.y);
        const auto square=[](const Segment2& chord,const std::array<double,2>& extent,double x,double y) {
            const double dx=(chord.b.x-chord.a.x)*extent[0],dy=(chord.b.y-chord.a.y)*extent[1];
            return x*x+y*y+(dx*dx+dy*dy)/12.;
        };
        const double centre2=osculating?square(line,width,cx,cy):0.;
        for(int k=0;k<count;++k) {
            const auto& cell=cells[k];
            if(osculating) {
                if(cell.gas>0. && cell.gas<1.) {
                    const auto chord=PlanarCut(normal[0]*cell.width[0],normal[1]*cell.width[1],cell.gas).segment();
                    const double px=.5*cell.width[0]*(chord.a.x+chord.b.x),py=.5*cell.width[1]*(chord.a.y+chord.b.y);
                    fit.addOffset({cx,cy},centre2,{px,py},square(chord,cell.width,px,py),cell.offset,cell.gas);
                }
                continue; // 纯格只给截距不等式，不属于等体积截面矩的观测集。
            }
            const double x=cell.offset[0],y=cell.offset[1];
            const double u=std::abs(normal[0])*cell.width[0],v=std::abs(normal[1])*cell.width[1];
            const double high=std::max(u,v),low=std::min(u,v);
            const double t=std::fma(-x,normal[0],std::fma(-y,normal[1],intercept));
            const double depth=.5*(u+v)-std::abs(t);
            const double side=t>0.?-1.:1.;
            double small=0.;
            std::array<double,2> gradient{};
            if(depth>0.) {
                // 三角形取两个交点的中点，梯形取跨整格截线的中点。
                const bool triangle=depth<low;
                const double widthRatio=triangle?depth/low:1.;
                const double p=triangle?.5*depth/high:(depth-.5*low)/high;
                small=triangle?p*widthRatio:p;
                const double q=.5*widthRatio;
                const double dx=std::copysign(cell.width[0],normal[0])*side*((u>=v?p:q)-.5);
                const double dy=std::copysign(cell.width[1],normal[1])*side*((u>=v?q:p)-.5);
                const double jac=widthRatio/high;
                gradient={jac*(cx-x-dx),jac*(cy-y-dy)};
            }
            const double residual=t>0.?(1.-cell.gas)-small:small-cell.gas;
            fit.add(residual,gradient,1./(x*x+y*y));
        }
        if(osculating)fit.eliminateBend();
        const double error=fit.error();
        if(!it || error<best) {best=error;result=normal;}
        if(it==passes || error==0.)return result;
        normal=fit.trial();
    }
}

} // namespace SF::Math::Geometry
