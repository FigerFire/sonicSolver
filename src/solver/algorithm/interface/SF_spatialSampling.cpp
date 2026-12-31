/// @file SF_spatialSampling.cpp
/// @brief 以全域格心系确定半开宿主，复用格心插值、二次样条及单位盒有限切面。

#include "SF_spatialSampling.h"
#include "SF_spatialInlets.h"
#include "core/field/SF_field.h"
#include "core/interfaces/SF_executionRuntime.h"
#include "core/state/SF_distributedField.h"
#include "methods/math/discrete/SF_bilinear.h"
#include "methods/math/discrete/SF_knotGradient.h"
#include "methods/math/discrete/SF_fractionAverage.h"
#include "methods/math/discrete/SF_quadraticSpline.h"
#include "methods/math/geometry/SF_boxCut.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace SF::SolverAlgorithm {

SpatialSampling::SpatialSampling(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                                 const CartesianBox& grid,const SpatialInlets& inlets,FDM::ParticleInput::Interpolation interpolation)
    :grid_(grid),inlets_(inlets),block_(block),ghost_(mesh.NG()),shape_{mesh.MX(),mesh.MY(),mesh.MZ()},
     interpolation_(interpolation),owner_(mesh.TotalSize()) {
    for(int c:grid_.owned)owner_[c]=1.+double(block);
    if(runtime.distributed()) {
        auto view=State::workspaceView("space.samplingOwner",block,mesh,owner_,1,State::ExchangeKind::BoxState);
        view.boxDepth=3;
        runtime.synchronizeTransient({view});
    }
}

int SpatialSampling::owner(int cell) const {
    return cell>=0 && std::size_t(cell)<owner_.size() ? int(owner_[cell]-1.) : -1;
}

int SpatialSampling::slot(const Index& global) const {
    int cell=0;
    for(int d=0;d<3;++d) {
        if(global[d]<0 || global[d]>=grid_.size[d])return -1;
        const auto i=std::int64_t(global[d])-grid_.offset[d]+ghost_;
        if(i<0 || i>=shape_[d])return -1;
        cell+=int(i)*grid_.stride[d];
    }
    return owner(cell)>=0?cell:-1;
}

std::int64_t SpatialSampling::natural(int cell) const {
    if(owner(cell)<0)return -1;
    // CartesianBox::natural 只对六面邻点有保证。棱角副本从同一整数坐标变换直接求号。
    std::int64_t id=0;
    for(int d=2;d>=0;--d) {
        const int i=cell/grid_.stride[d]%shape_[d];
        const auto global=std::int64_t(grid_.offset[d])+i-ghost_;
        if(global<0 || global>=grid_.size[d])return -1;
        id=id*grid_.size[d]+global;
    }
    return id;
}

int SpatialSampling::local(std::int64_t id) const {
    if(id<0 || id>=grid_.count)return -1;
    Index index{};
    for(int d=0;d<3;++d) {
        index[d]=int(id%grid_.size[d]);
        id/=grid_.size[d];
    }
    return slot(index);
}

std::optional<SpatialSampling::Stencil> SpatialSampling::locate(const Vec& x) const {
    Stencil at;
    at.span_=int(owner_.size());
    at.stride_=grid_.stride;
    using Method=FDM::ParticleInput::Interpolation;
    const bool spline=interpolation_==Method::QuadraticSpline;
    at.width_=spline?3:2;
    Index first{},last{};
    const double h=grid_.width[0];
    for(int d=0;d<3;++d) {
        // 各区只减全域原点。先决定格心插值区间，再按半开物理格决定宿主。
        double u=(x[d]-grid_.origin[d])/h;
        if(!(u>=0. && u<grid_.size[d]))return {};
        // 格心求积点在以同一运算生成的确切格心上。物理坐标相等才确认为节点，
        // 避免非二进制格宽下先乘后除产生虚假的微小邻格权重。邻近点绝不按容差吸附。
        const double node=std::round(u);
        const bool knot=x[d]==grid_.origin[d]+node*h;
        if(knot)u=node;
        if(knot && interpolation_==Method::TensorLinearFluidKnots)at.knotAxes_|=1u<<d;
        // 完整直角盒中，最末格心只属于闭合于此处的左侧插值段。物理壁与格心之间无格心插值。
        const bool lastKnot=interpolation_==Method::TensorLinearFluidKnots && knot && node==grid_.size[d]-1;
        if(!lastKnot && !(u<grid_.size[d]-1))return {};
        const int lower=int(u)-int(lastKnot);
        const double f=u-lower;
        const int right=int(f>=.5);
        at.index[d]=lower+right;
        at.offset[d]=f-right;
        if(spline) {
            const Math::QuadraticSpline basis(lower,f);
            at.weights_[d]=basis.weights;
            first[d]=basis.first;
        } else {
            at.weights_[d]={1.-f,f,0.};
            first[d]=lower;
        }
        last[d]=first[d]+at.width_-1;
    }
    // 检查两个对角的三轴范围，不能把超出行末的槽误当成下一行。零权角也须有物理支撑。
    at.first_=slot(first);
    if(at.first_<0 || slot(last)<0)return {};
    for(int k=0;k<at.width_;++k)for(int j=0;j<at.width_;++j)for(int i=0;i<at.width_;++i)
        if(owner(at.first_+i+j*at.stride_[1]+k*at.stride_[2])<0)return {};
    at.host=slot(at.index);
    at.owner=owner(at.host);
    if(at.owner<0)return {};
    return at;
}

bool SpatialSampling::Stencil::pureLiquid(const Array& alpha) const {
    if(host<0 || alpha.size()!=std::size_t(span_))return false;
    for(int k=0;k<width_;++k)for(int j=0;j<width_;++j)for(int i=0;i<width_;++i)
        if(alpha[first_+i+j*stride_[1]+k*stride_[2]]!=0.)return false;
    return true;
}

double SpatialSampling::Stencil::sampleFraction(const Array& alpha) const {
    if(host<0 || alpha.size()!=std::size_t(span_))
        throw std::invalid_argument("3D fraction sampling needs a located stencil and a complete gas fraction column");
    Math::FractionAverage a;
    eachWeight([&](int c,double w){a.add(w,alpha[c]);});
    return a.value();
}

double SpatialSampling::Stencil::sample(const Array& field,int offset) const {
    if(host<0 || offset<0 || field.size()<std::size_t(offset)+span_)
        throw std::invalid_argument("3D sampling needs a located stencil and a complete cell component");
    double value=0.;
    eachWeight([&](int c,double w){value+=w*field[std::size_t(offset)+c];});
    if(!std::isfinite(value))throw std::invalid_argument("Nonfinite interpolated 3D value");
    return value;
}

SpatialSampling::Probe SpatialSampling::probe(const Stencil& at,const Array& alpha,const Array& phi,
                                              const Array& normal,const Array& intercept,bool cuts,Math::Geometry::PathDirection<3>* paths) const {
    const auto n=owner_.size();
    if(at.host<0 || at.owner!=block_ || owner(at.host)!=block_ || slot(at.index)!=at.host ||
       std::size_t(at.span_)!=n || phi.size()!=n ||
       (paths && !cuts) || (cuts && (alpha.size()!=n || normal.size()!=3*n || intercept.size()!=n)))
        throw std::invalid_argument("3D distance probe needs a local owned host and complete geometry columns");
    const double h=grid_.width[0],band=3.5*h;
    const auto& s=grid_.stride;
    // 运动权重每轴可有三点。距离点值用包围盒的三线性插值。fluid 的折点梯度另取带内完整邻盒平均。
    int first=at.first_;
    Vec f{};
    if(at.width_==2) {
        for(int d=0;d<3;++d)f[d]=at.weights_[d][1];
    } else {
        first=at.host;
        f=at.offset;
        for(int d=0;d<3;++d)if(f[d]<0.) {
            first-=s[d];
            f[d]+=1.;
        }
    }
    const Math::Bilinear xy{f[0],f[1]};
    const auto weights=xy.weights();
    bool inBand=true,normalBand=true,gas=true,liquid=true;
    std::array<double,2> value{};
    std::array<std::array<double,2>,2> gradient{};
    for(int k=0;k<2;++k) {
        std::array<double,4> row{};
        for(int p=0;p<4;++p) {
            const double v=phi[first+k*s[2]+(p/2)*s[1]+p%2];
            if(!std::isfinite(v))throw std::invalid_argument("Nonfinite distance in a 3D probe stencil");
            row[p]=v;
            const bool inside=std::abs(v)<band;
            normalBand=normalBand && inside;
            if(weights[p]!=0. && (k==0?f[2]!=1.:f[2]!=0.)) {
                inBand=inBand && inside;
                gas=gas && v<0.;
                liquid=liquid && v>0.;
            }
        }
        value[k]=xy.value(row);
        gradient[k]=xy.gradient(row);
    }
    const auto blend=[&](double a,double b){return (1.-f[2])*a+f[2]*b;};
    Probe out;
    out.distance=blend(value[0],value[1]);
    out.inBand=inBand;
    out.phase=inBand ? (out.distance<0.?-1:out.distance>0.?1:0) : (gas?-1:liquid?1:2);
    for(int d=0;d<2;++d)out.gradient[d]=blend(gradient[0][d],gradient[1][d])/h;
    out.gradient[2]=(value[1]-value[0])/h;
    if(at.knotAxes_) {
        const auto inside=[&](int c) {
            if(owner(c)<0)return false;
            if(!std::isfinite(phi[c]))throw std::invalid_argument("Nonfinite 3D distance at a fluid knot");
            return std::abs(phi[c])<band;
        };
        const auto mean=Math::knotGradient(first,f,s,at.knotAxes_,inside,
                           [&](int c){return phi[c];},[h](int,unsigned){return h;});
        normalBand=mean.has_value();
        if(mean)out.gradient=*mean;
    }
    const double length=std::hypot(out.gradient[0],out.gradient[1],out.gradient[2]);
    if(!std::isfinite(out.distance) || !std::isfinite(length))
        throw std::invalid_argument("Nonfinite 3D distance interpolation or gradient");
    out.normalValid=normalBand && length>0.;
    if(cuts) {
        const double d=boundaryDistance(at,alpha,normal,intercept,paths);
        out.boundaryValid=std::abs(d)<3.;
        out.boundary=h*d;
    }
    return out;
}

double SpatialSampling::boundaryDistance(const Stencil& at,const Array& alpha,const Array& normal,
                                         const Array& intercept,Math::Geometry::PathDirection<3>* paths) const {
    const auto n=owner_.size();
    const auto& s=grid_.stride;
    const auto fraction=[&](int c) {
        const double a=alpha[c];
        if(!(a>=0. && a<=1.))throw std::invalid_argument("Invalid gas fraction in 3D PLIC probe");
        return a;
    };
    const auto cut=[&](int c) {
        return Math::Geometry::BoxCut{{normal[c],normal[n+c],normal[2*n+c]},intercept[c],alpha[c]>.5};
    };
    const auto phase=[&](int c,const Vec& p) {
        const double a=fraction(c);
        return a==0.?1:a==1.?-1:cut(c).side(p);
    };
    const int sign=phase(at.host,at.offset);
    if(!sign)return 0.;

    // 点偏离宿主格心至多半格。第四层及其与第三层的公共面距点至少 3h。
    Index lo{},hi{};
    for(int d=0;d<3;++d) {
        lo[d]=-std::min(3,at.index[d]);
        hi[d]=std::min(3,grid_.size[d]-1-at.index[d]);
    }
    double best=3.;
    // 仅标量时，同长面可剪去。方向查询须保留分辨范围内所有竞争面，含同长而垂足不同的情况。
    const auto needed=[&](double d){return paths?paths->competes(d,best):d<best;};
    const auto accept=[&](double d,const Vec& first) {
        if(paths && paths->competes(d,best))paths->add(d,first);
        best=std::min(best,d);
    };
    for(int k=lo[2];k<=hi[2];++k)for(int j=lo[1];j<=hi[1];++j)for(int i=lo[0];i<=hi[0];++i) {
        const Index shift{i,j,k};
        const int c=at.host+i+j*s[1]+k*s[2];
        Vec q{},foot{},gap{};
        for(int d=0;d<3;++d) {
            q[d]=at.offset[d]-shift[d];
            // 到闭立方体的欧氏投影。公共面的两个切向坐标也正是这两个分量。
            foot[d]=std::clamp(q[d],-.5,.5);
            gap[d]=q[d]-foot[d];
        }
        if(!needed(std::hypot(gap[0],gap[1],gap[2])))continue;
        const double a=fraction(c);
        const bool mixed=a>0. && a<1.;
        if(mixed) {
            Vec first{};
            const double d=cut(c).distance(q,paths?&first:nullptr);
            accept(d,first);
        } else if(const auto inlet=inlets_.jump(c,a)) {
            // 点到有限入口方形的距离。两个切向投影必须限制在本格内，不能延长为无限平面。
            const int d=inlet->axis;
            Vec first=gap;
            first[d]=q[d]-.5*inlet->side;
            accept(std::hypot(first[d],first[(d+1)%3],first[(d+2)%3]),first);
        }

        // 两侧迹不同的面片也属于边界。若到整个方形面的最近点不在异相区，
        // 到该区的最近点必在某侧切面的迹线上，已由有限切面距离覆盖。
        for(int d=0;d<3;++d) {
            if(shift[d]==hi[d])continue;
            const int other=c+s[d];
            if(!mixed && alpha[other]==a)continue;
            const double dist=std::hypot(q[d]-.5,gap[(d+1)%3],gap[(d+2)%3]);
            if(!needed(dist))continue;
            Vec p=foot;
            p[d]=.5;
            const int left=phase(c,p);
            p[d]=-.5;
            const int right=phase(other,p);
            if(!left || !right || left!=right) {
                Vec first=gap;
                first[d]=q[d]-.5;
                accept(dist,first);
            }
        }
    }
    return best==0.?0.:sign*best;
}

} // namespace SF::SolverAlgorithm
