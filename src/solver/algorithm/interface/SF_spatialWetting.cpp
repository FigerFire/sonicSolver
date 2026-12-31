/// @file SF_spatialWetting.cpp
/// @brief 立方格固壁上的有界相量迹。压缩、重构、曲率和黏性牵引独立读同一子段的数据。
#include "SF_volumeSpace.h"
#include "methods/math/geometry/SF_contactGradient.h"
#include "methods/math/geometry/SF_linearStrip.h"
#include <algorithm>
#include <cmath>

namespace SF::SolverAlgorithm {

void SpatialVolume::bindWetting() {
    const bool history=model_.carriesGradient(),instant=model_.usesContactGradient();
    if(!(history || instant))return;
    bool unique=true;
    contactIndex_.assign(n_,-1);
    for(int c:grid_.owned) {
        ContactCell contact{c};
        bool found=false;
        for(int d=0;d<3;++d)for(int e:{-1,1}) {
            if(grid_.active[c+e*grid_.stride[d]])continue;
            const auto& b=wall(c,d,e);
            if(b.kind!=Kind::NoSlip && b.kind!=Kind::Slip)continue;
            found=true;
            contact.cosine[2*d+(e>0)]=Math::Geometry::contactCosine(b.liquidAngle);
        }
        if(!found)continue;
        if(instant)unique=unique && Math::Geometry::contractiveContact(contact.cosine);
        contactIndex_[c]=static_cast<int>(contacts_.size());
        contacts_.push_back(contact);
    }
    if(instant) {
        require(unique,"3D contactGradient requires a contractive angle stencil on every wall cell, including edges and corners");
        staticGradient_.resize(contacts_.size());
    }
    if(history)wallIncrement_.resize(contacts_.size());
    if(model_.wallTraction==Model::WallTraction::ContactMixture)wallViscosity_.resize(contacts_.size());
}

double SpatialVolume::wettingFraction(const Array& a,int c,int side,Trace trace) const {
    const auto j=contactIndex_[c];
    if(trace==Trace::CarriedGradient)return a[c]-wallIncrement_[j][side];
    const auto& g=staticGradient_[j];
    const double r=std::hypot(g[0],g[1],g[2]);
    return Math::Geometry::contactGasTrace(a[c],contacts_[j].cosine[side],r,1.);
}

double SpatialVolume::fractionDifference(const Array& a,int c,int d,double* slope) const {
    const auto sample=[&](int side) {
        const int t=c+side*grid_.stride[d];
        if(grid_.active[t])return std::pair{a[t],1.};
        const auto& b=wall(c,d,side);
        return std::pair{b.kind==Kind::Velocity?b.gasFraction:a[c],2.};
    };
    const auto lo=sample(-1),hi=sample(1);
    if(slope) {
        // 斜率和负梯度各有自己的边值，不能把斜率的半格样本重复计入 Gauss 增量。
        const auto value=[&](int side,const auto& p) {
            if(p.second==1. || model_.slopeWall==Trace::Cell)return p.first;
            const auto kind=wall(c,d,side).kind;
            if(kind!=Kind::NoSlip && kind!=Kind::Slip)return p.first;
            return wettingFraction(a,c,2*d+(side>0),model_.slopeWall);
        };
        const double lower=value(-1,lo),upper=value(1,hi);
        *slope=model_.endpointProfile()?
            Math::Geometry::vanLeerMinimum(lower,a[c],upper,lo.second,hi.second,a[c]<=.5):
            Math::Geometry::vanLeerSlope(lower,a[c],upper,lo.second,hi.second);
    }
    return (.5*lo.second)*(lo.first-a[c])-(.5*hi.second)*(hi.first-a[c]);
}

SpatialVolume::Vec SpatialVolume::fractionGradient(const Array& a,int c,Trace trace,double* slope) const {
    Vec g;
    for(int d=0;d<3;++d)g[d]=fractionDifference(a,c,d,slope?slope+d*n_:nullptr);
    if(trace==Trace::Cell || contactIndex_[c]<0)return g;
    const auto j=contactIndex_[c];
    if(trace==Trace::ContactGradient)return staticGradient_[j];
    const auto& delta=wallIncrement_[j];
    for(int d=0;d<3;++d)g[d]+=delta[2*d+1]-delta[2*d];
    return g;
}

void SpatialVolume::updateWetting(const Array* before,const Array& after) {
    using Math::Geometry::wettingIncrement;
    for(std::size_t j=0;j<contacts_.size();++j) {
        const auto& contact=contacts_[j];
        const int c=contact.cell;
        auto g=fractionGradient(after,c,Trace::Cell);
        if(!staticGradient_.empty())
            staticGradient_[j]=Math::Geometry::contactGradient(g,contact.cosine,{1.,1.,1.},after[c]);
        if(wallIncrement_.empty())continue;
        auto& delta=wallIncrement_[j];
        if(!before) {
            // 点相重分配没有经历新的时间层，只重新施加本格相迹的可行区间。
            for(double& x:delta)x=wettingIncrement(after[c],after[c],x);
            continue;
        }
        // 角点上所有接触面的试迹先同时进入切向梯度。后面的写回不能改变另一面的输入。
        for(int i=0;i<6;++i)if(contact.cosine[i]!=0.)
            g[i/2]+=(i%2?1.:-1.)*wettingIncrement(after[c],after[c],delta[i]);
        for(int i=0;i<6;++i)if(contact.cosine[i]!=0.) {
            const int d=i/2;
            const double previous=(*before)[c]-delta[i];
            const double target=contact.cosine[i]*std::hypot(delta[i],.5*g[(d+1)%3],.5*g[(d+2)%3]);
            delta[i]=wettingIncrement(after[c],previous,target);
        }
    }
}

bool SpatialVolume::prepareWallViscosity(const Array& a) {
    bool valid=true;
    for(std::size_t j=0;j<wallViscosity_.size();++j) {
        const int c=contacts_[j].cell;
        for(int d=0;d<3;++d)for(int e:{-1,1}) {
            if(grid_.active[c+e*grid_.stride[d]] || wall(c,d,e).kind!=Kind::NoSlip)continue;
            const int side=2*d+(e>0);
            const double trace=wettingFraction(a,c,side,model_.tractionWall);
            const double mu=phaseViscosity(c).mixture(trace);
            valid=valid && trace>=0. && trace<=1. && mu>0. && std::isfinite(mu);
            wallViscosity_[j][side]=mu;
        }
    }
    return valid;
}

} // namespace SF::SolverAlgorithm
