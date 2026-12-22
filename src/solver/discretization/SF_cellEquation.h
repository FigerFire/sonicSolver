#pragma once

/// @file SF_cellEquation.h
/// @brief Cell-vector Upwind1/Central2 contributions and explicit numerical update.
///
/// @par 接口约定
/// 算子按给定几何、系数及实际字段取样。注意返回的是值、面通量或其散度；后续装配不能重复施加度量因子。

#include "core/config/types/SF_termRecipe.h"
#include "core/field/SF_field.h"
#include "core/state/SF_distributedField.h"
#include "core/mesh/SF_dimension.h"
#include "core/interfaces/SF_termKernel.h"
#include "solver/boundary/SF_immersedLinks.h"
#include "methods/numerics/structured/SF_vectorCalculus.h"
#include "methods/math/SF_newtonian.h"
#include "methods/numerics/structured/SF_canonicalFace.h"

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace SF::Discretization::CellEquation {

struct Stencil {
    const State::DistributedFieldView& velocity;
    const Field& geometry;
    const std::vector<double>& faceFlux;
    std::array<bool,3> active{true,true,true};
    const State::DistributedFieldView* coefficient=nullptr;
    double constantCoefficient=1;
    const std::vector<Vector3>* traction=nullptr;
    const Boundary::ImmersedLinks* links=nullptr;
};
using Kernel = double (*)(const Stencil&, int cell, int component);
using GradientKernel=std::array<double,3> (*)(const Field&,const State::DistributedFieldView&,int,
                                              const Boundary::ImmersedLinks*);
/// @brief 物理压力梯度。跨壁连线用读点侧的压力样本，压力修正另有离散边界行。
inline std::array<double,3> centralGradient(const Field& geometry,const State::DistributedFieldView& value,int cell,
                                             const Boundary::ImmersedLinks* links=nullptr) {
    int i,j,k;geometry.getIJK(cell,i,j,k);
    const auto g=CENTRAL2::gradSampled(geometry,[&](int x,int y,int z) {
        const int to=geometry.getIdx(x,y,z);
        if(links) if(const auto* sample=links->sample(x!=i?0:y!=j?1:2,cell,to)) return sample->pressure;
        return value.read(to,0);
    },i,j,k);
    return {g.x,g.y,g.z};
}
struct Contribution {
    Kernel spatial=nullptr;
    System::PrimitiveMomentumSource point;
    double weight=1;
    const State::DistributedFieldView* coefficient=nullptr;
    double constantCoefficient=1;
    std::optional<FDM::ViscousForm> viscousForm;
};
struct GradientContribution {
    const State::DistributedFieldView* input;
    GradientKernel kernel;double weight,divisor;
};

namespace detail {

inline int adjacent(const Field& geometry,int cell,int axis,int sign) {
    int i=0,j=0,k=0;
    geometry.getIJK(cell,i,j,k);
    if (axis==0) i+=sign;
    else if (axis==1) j+=sign;
    else k+=sign;
    if (i<0 || i>=geometry.MX() || j<0 || j>=geometry.MY()
        || k<0 || k>=geometry.MZ())
        throw std::runtime_error("Pressure stencil exceeds allocated halo.");
    return geometry.getIdx(i,j,k);
}

inline std::size_t faceIndex(const Field& geometry,int axis,int lower) {
    return (size_t)axis*(size_t)geometry.TotalSize()+(size_t)lower;
}

inline std::array<double,3> faceArea(const Field& geometry,
                                      int axis,int lower) {
    int i=0,j=0,k=0;
    geometry.getIJK(lower,i,j,k);
    return Numerics::CanonicalFace::geometry(geometry,axis,i,j,k).cofactor;
}

inline double spacing(const Field& geometry,int axis,int lower) {
    const int upper=adjacent(geometry,lower,axis,1);
    int i=0,j=0,k=0,ni=0,nj=0,nk=0;
    geometry.getIJK(lower,i,j,k);
    geometry.getIJK(upper,ni,nj,nk);
    const double dx=geometry.X(ni,nj,nk)-geometry.X(i,j,k);
    const double dy=geometry.Y(ni,nj,nk)-geometry.Y(i,j,k);
    const double dz=geometry.Z(ni,nj,nk)-geometry.Z(i,j,k);
    const double h=std::sqrt(dx*dx+dy*dy+dz*dz);
    if (!std::isfinite(h) || h<=0.0)
        throw std::runtime_error("Pressure operator found degenerate face spacing.");
    return h;
}

// 连通面由两行共享一个牵引。壁面两侧是两个物理边界，各有自己的牵引。
inline std::size_t tractionIndex(const Stencil& stencil,int axis,int lower,int sign) {
    if(stencil.links) {
        const int side=stencil.links->wallSide(axis,lower,sign);
        if(side>=0) return 3*std::size_t(stencil.geometry.TotalSize())+side;
    }
    return faceIndex(stencil.geometry,axis,lower);
}

inline Vector3 sampledVelocity(const Stencil& stencil,int cell,const FDM::VelocityPressureSample* ghost) {
    if(ghost) return {ghost->velocity[0],ghost->velocity[1],ghost->velocity[2]};
    return {stencil.velocity.read(cell,0),stencil.velocity.read(cell,1),stencil.velocity.read(cell,2)};
}

// 仅在均匀正向 Cartesian 支撑上使用。穿壁时以本侧 R 为唯一读点，虚拟端 G
// 的切向差分也从 R 取样，不能从薄板另一侧的真实行借梯度。
inline Tensor3 wallFaceGradient(const Stencil& stencil,int axis,int reader,int target,int sign,int side) {
    const auto& links=*stencil.links;
    const auto& mesh=stencil.geometry;
    const auto u=sampledVelocity(stencil,reader,nullptr);
    const auto v=sampledVelocity(stencil,target,links.sample(axis,reader,target));
    const auto normal=(v-u)*(sign/spacing(mesh,axis,std::min(reader,target)));
    Tensor3 gradient;
    for(int c=0;c<3;++c) gradient[c][axis]=normal[c];
    for(int t=0;t<3;++t) if(t!=axis && stencil.active[t]) {
        const auto atReader=[&](int shift) {
            const int to=adjacent(mesh,reader,t,shift);
            return sampledVelocity(stencil,to,links.sample(t,reader,to));
        };
        const auto atTarget=[&](int shift) {
            const int to=adjacent(mesh,target,t,shift);
            return sampledVelocity(stencil,to,links.tangentSample(side,t,shift));
        };
        const auto tangent=((atReader(1)-atReader(-1))+(atTarget(1)-atTarget(-1)))*(.25/spacing(mesh,t,reader));
        for(int c=0;c<3;++c) gradient[c][t]=tangent[c];
    }
    return gradient;
}

} // namespace detail

inline double primitiveUpwind1(const Stencil& stencil,
                               int cell,int component) {
    double advective=0.0;
    for (int axis=0;axis<3;++axis) {
        if (!stencil.active[axis]) continue;
        for (int sign:{-1,1}) {
            const int lower=sign>0?cell:detail::adjacent(stencil.geometry,cell,axis,-1);
            if(stencil.links && stencil.links->blocked(axis,lower)) continue;
            const int upper=detail::adjacent(stencil.geometry,lower,axis,1);
            const double flux=stencil.faceFlux[
                detail::faceIndex(stencil.geometry,axis,lower)];
            const double upwind=stencil.velocity.read(
                flux>=0.0?lower:upper,component);
            advective+=sign*flux*upwind;
        }
    }
    return advective;
}

inline double central2(const Stencil& stencil,
                       int cell,int component) {
    double laplacian=0.0;
    for (int axis=0;axis<3;++axis) {
        if (!stencil.active[axis]) continue;
        for (int sign:{-1,1}) {
            const int lower=sign>0?cell:detail::adjacent(stencil.geometry,cell,axis,-1);
            const auto area=detail::faceArea(stencil.geometry,axis,lower);
            const double magnitude=std::sqrt(
                area[0]*area[0]+area[1]*area[1]+area[2]*area[2]);
            const int neighbour=detail::adjacent(stencil.geometry,cell,axis,sign);
            const auto* side=stencil.links?stencil.links->sample(axis,cell,neighbour):nullptr;
            const double other=side?side->velocity[component]:stencil.velocity.read(neighbour,component);
            laplacian+=magnitude
                *(other-stencil.velocity.read(cell,component))
                /detail::spacing(stencil.geometry,axis,lower);
        }
    }
    return laplacian;
}

/// @brief 用两点法向差和两端切向梯度均值计算沿正轴定向的面牵引。
/// @param[in] sign 从当前方程行指向邻居的方向，±1。仅在穿壁面选择实际读点侧。
/// @return 应力乘有向面积向量。散度装配时另乘行方向及逆体积。
inline Vector3 stressFace(const Stencil& stencil,int axis,int lower,int sign) {
    const int upper=detail::adjacent(stencil.geometry,lower,axis,1);
    const auto area=detail::faceArea(stencil.geometry,axis,lower);
    const double magnitude=std::sqrt(area[0]*area[0]+area[1]*area[1]+area[2]*area[2]);
    if(!std::isfinite(magnitude) || magnitude<=0)throw std::runtime_error("Stress face needs positive finite geometry area");
    const int side=stencil.links?stencil.links->wallSide(axis,lower,sign):-1;
    if(side>=0) {
        if(stencil.coefficient || !(stencil.constantCoefficient>0.) || !std::isfinite(stencil.constantCoefficient))
            throw std::invalid_argument("Immersed face traction requires a positive constant coefficient");
        const auto gradient=detail::wallFaceGradient(stencil,axis,sign>0?lower:upper,sign>0?upper:lower,sign,side);
        return Constitutive::Newtonian::traction(Constitutive::Newtonian::stress(stencil.constantCoefficient,gradient),
                                                 Vector3(area[0],area[1],area[2]));
    }
    const auto mu=[&](int c){return stencil.coefficient?stencil.coefficient->read(c,0):stencil.constantCoefficient;};
    const double left=mu(lower),right=mu(upper);
    if(!std::isfinite(left) || left<0 || !std::isfinite(right) || right<0)throw std::runtime_error("Stress coefficient must be finite and nonnegative");
    const double faceMu=.5*(left+right);
    int i,j,k,ni,nj,nk;stencil.geometry.getIJK(lower,i,j,k);stencil.geometry.getIJK(upper,ni,nj,nk);
    Tensor3 gradient;
    const double h=detail::spacing(stencil.geometry,axis,lower);
    const Vector3 normal((stencil.geometry.X(ni,nj,nk)-stencil.geometry.X(i,j,k))/h,
        (stencil.geometry.Y(ni,nj,nk)-stencil.geometry.Y(i,j,k))/h,
        (stencil.geometry.Z(ni,nj,nk)-stencil.geometry.Z(i,j,k))/h);
    for(int c=0;c<3;++c) {
        // 连通面的切向支撑也可能被截断。两端各从自己的真实流体侧读取轴向样本。
        const auto at=[&](int cell,int x,int y,int z) {
            return CENTRAL2::gradSampled(stencil.geometry,[&](int a,int b,int d) {
                const int to=stencil.geometry.getIdx(a,b,d);
                if(stencil.links)
                    if(const auto* ghost=stencil.links->sample(a!=x?0:b!=y?1:2,cell,to)) return ghost->velocity[c];
                return stencil.velocity.read(to,c);
            },x,y,z);
        };
        gradient[c]=.5*(at(lower,i,j,k)+at(upper,ni,nj,nk));
        // Replace only the interpolated normal derivative by the two-point face derivative.
        gradient[c]=gradient[c]+normal*((stencil.velocity.read(upper,c)-stencil.velocity.read(lower,c))/h-dot(gradient[c],normal));
    }
    return Constitutive::Newtonian::traction(Constitutive::Newtonian::stress(faceMu,gradient),Vector3(area[0],area[1],area[2]));
}
inline double stressArithmeticCentral2(const Stencil& stencil,int cell,int component) {
    if(!stencil.traction)throw std::runtime_error("Stress kernel lacks its once-evaluated face traction workspace");
    double divergence=0;
    for(int axis=0;axis<3;++axis)if(stencil.active[axis])for(int sign:{-1,1}) {
        const int lower=sign>0?cell:detail::adjacent(stencil.geometry,cell,axis,-1);
        divergence+=sign*stencil.traction->at(detail::tractionIndex(stencil,axis,lower,sign))[component];
    }
    return divergence;
}

/// @brief 完整空间 RHS；只读所有邻域，不乘 dt、不写未知量。
inline void evaluate(const Stencil& stencil,const std::vector<int>& cells,const std::vector<Contribution>& terms,
        const std::vector<GradientContribution>& gradients,std::vector<double>& rhs,std::vector<double>* withoutGradient=nullptr) {
    const auto& field=stencil.geometry;const int total=field.TotalSize();rhs.assign((size_t)total*3,0);
    if(withoutGradient)withoutGradient->assign(rhs.size(),0);
    std::vector<std::vector<Vector3>> traction(terms.size());
    for(std::size_t n=0;n<terms.size();++n)if(terms[n].viscousForm==FDM::ViscousForm::DeviatoricStress) {
        auto bound=stencil;bound.coefficient=terms[n].coefficient;bound.constantCoefficient=terms[n].constantCoefficient;
        traction[n].resize(std::size_t(total)*3+(stencil.links?stencil.links->wallSideCount():0));
        std::vector<bool> evaluated(traction[n].size(),false);
        // A connected face has one traction. A disconnected pair has two independent wall sides.
        for(int cell:cells)for(int axis=0;axis<3;++axis)if(stencil.active[axis])for(int sign:{-1,1}) {
            const int lower=sign>0?cell:detail::adjacent(field,cell,axis,-1);
            const auto face=detail::tractionIndex(stencil,axis,lower,sign);
            if(evaluated[face]) continue;
            traction[n][face]=stressFace(bound,axis,lower,sign);
            evaluated[face]=true;
        }
    }
    for(int cell:cells) {
        int i,j,k;field.getIJK(cell,i,j,k);const auto volume=field.Jac(i,j,k);
        if(!std::isfinite(volume) || volume<=0)throw std::runtime_error("Cell equation has invalid inverse volume");
        const Vector3 value(stencil.velocity.read(cell,0),stencil.velocity.read(cell,1),stencil.velocity.read(cell,2));
        Vector3 source;
        for(const auto& term:terms)if(term.point){const auto q=term.point(field,i,j,k,value);source=source+(term.weight==1?q:Vector3(term.weight*q.x,term.weight*q.y,term.weight*q.z));}
        const double sources[3]={source.x,source.y,source.z};
        for(int c=0;c<3;++c) {
            double spatial=0;bool first=true;
            for(std::size_t n=0;n<terms.size();++n)if(terms[n].spatial){const auto& term=terms[n];auto bound=stencil;bound.coefficient=term.coefficient;bound.constantCoefficient=term.constantCoefficient;bound.traction=&traction[n];const double next=term.weight*term.spatial(bound,cell,c);if(first){spatial=next;first=false;}else spatial+=next;}
            const auto index=(size_t)c*total+cell;rhs[index]=volume*spatial+sources[c];
            if(withoutGradient)(*withoutGradient)[index]=rhs[index];
        }
        for(const auto& term:gradients) {
            const auto g=term.kernel(field,*term.input,cell,stencil.links);
            for(int c=0;c<3;++c)rhs[(size_t)c*total+cell]+=term.weight/term.divisor*g[c];
        }
        for(int c=0;c<3;++c)if(!std::isfinite(rhs[(size_t)c*total+cell]))throw std::runtime_error("Nonfinite cell RHS");
    }
}

/// @brief 生成 CFL 和显式自对流共用的有向体积通量，固定速度面与压力校正共用 U_b·S。
/// @param[in] links 如果浸入壁截断连接，保持通量为零，不读取固体速度。
/// @param[in] exterior 串行整面闭合的外边界节点掩码。为空时沿用原支撑的归属。
/// @param[in] prescribed 按 2*axis+upper 标识已给定速度的面。开口和内部面保留中心插值。
inline std::vector<double> candidateFlux(const State::DistributedFieldView& value,const Field& geometry,
        const std::vector<int>& cells,const std::array<bool,3>& active,const Boundary::ImmersedLinks* links=nullptr,
        const std::vector<unsigned char>* exterior=nullptr,const std::array<bool,6>& prescribed={}) {
    std::vector<double> flux((size_t)geometry.TotalSize()*3,0.0);
    for(int cell:cells)for(int axis=0;axis<3;++axis)if(active[axis])for(int sign:{-1,1}) {
        const auto lower=sign>0?cell:detail::adjacent(geometry,cell,axis,-1);
        if(links && (!links->assemblesFace(axis,lower,sign) || links->blocked(axis,lower))) continue;
        if(exterior && !links && sign<0 && !(*exterior)[lower]) continue;
        const auto upper=detail::adjacent(geometry,lower,axis,1);
        const auto area=detail::faceArea(geometry,axis,lower);
        const int boundary=sign>0?upper:lower;
        const bool fixed=exterior && (*exterior)[boundary] && prescribed[2*axis+(sign>0)];
        flux[detail::faceIndex(geometry,axis,lower)]=Numerics::CanonicalFace::volumeFlux(area,[&](int c) {
            return fixed?value.read(boundary,c):0.5*(value.read(lower,c)+value.read(upper,c));
        });
    }return flux;
}

} // namespace SF::Discretization::CellEquation
