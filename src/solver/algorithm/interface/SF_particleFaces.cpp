/// @file SF_particleFaces.cpp
/// @brief 保存有排液支撑的规范内面，区分实际气液运输、点轨迹、动量重构和压力投影后的速度。
#include "SF_planarMomentum.h"
#include "core/interfaces/SF_log.h"
#include <algorithm>
#include <iomanip>
#include <numeric>
#include <sstream>

namespace SF::SolverAlgorithm {
namespace {
// 局部面槽只在发送前有意义。跨块时用整数面号和固定宽度数值行，未选的重构列不进入日志。
enum Column {
    First,Total,Gas,Liquid,Mass,Sweep,Rate,BeforeL,BeforeR,EndL,EndR,AlphaL,AlphaR,Wall,
    Moment,ShearMass,ShearMoment,Stencil,Ux,Uy,LowerX,LowerY,UpperX,UpperY,AdvX,AdvY,
    Projected,Intrinsic,Coverage,Sub,Segments,Limiter,Count
};
}

void PlanarMomentum::captureParticleFaces(const Array& a,const Array& velocity,
        const GeometricTransport& geometry,double dt,int first,int sub,int count) {
    if(!sub) {particleKeys_.clear();particleSlots_.clear();particleFaces_.clear();}
    const bool simultaneous=grid_.model.unsplit();
    const int n=grid_.total;
    const auto& volume=*volume_;
    for(const auto& face:grid_.faces)if(!face.patch) {
        const int axis=face.axis,f=face.slot,l=face.lower,r=face.upper,s=grid_.stride[axis];
        const bool start=simultaneous || axis==first;
        const auto beta=[&](int c) {
            return simultaneous?volume.occupancy(c,sub,count):start?volume.old[c]:volume.middle[c];
        };
        if(volume.sweep[f]==0. && volume.rate[f]==0. && beta(l)==0. && beta(r)==0.
           && volume.next[l]==0. && volume.next[r]==0.)continue;
        const auto& alpha=start?a:geometry.intermediate;
        const auto& from=start?velocity:intermediate_;
        const int donor=geometry.massFlux[f]>=0.?l:r;
        particleKeys_.push_back(2*grid_.globalCell(l)+axis);
        particleSlots_.push_back(f);
        const auto offset=particleFaces_.size();
        particleFaces_.resize(offset+Count);
        auto* row=particleFaces_.data()+offset;
        row[First]=first;row[Sub]=sub;row[Segments]=count;
        if(!momentScale_.empty())row[Limiter]=momentScale_[donor];
        // 投影会覆盖旧面速，必须与本步的 T 在同一版本读取。与 J 一样，T 已除以参考面积 h₀²。
        row[Total]=((dt/grid_.h)*speed_[f])*(grid_.span(l,1-axis)/grid_.h);
        row[Gas]=geometry.gasOut(l,axis,1);row[Liquid]=geometry.liquidSweep(f);
        row[Mass]=geometry.massFlux[f];row[Sweep]=volume.sweep[f]/count;row[Rate]=volume.rate[f];
        if(!volume.faceFraction.empty())row[Coverage]=volume.faceFraction[f];
        row[BeforeL]=beta(l);row[BeforeR]=beta(r);
        row[EndL]=volume.occupancy(l,sub+1,count);row[EndR]=volume.occupancy(r,sub+1,count);
        row[AlphaL]=alpha[l];row[AlphaR]=alpha[r];
        row[Wall]=geometry.momentumWall(donor,axis);
        if(!geometry.massMoment.empty())row[Moment]=geometry.massMoment[f];
        if(!geometry.shearMass.empty())row[ShearMass]=geometry.shearMass[f];
        if(!geometry.shearMoment.empty())row[ShearMoment]=geometry.shearMoment[f];
        const bool stencil=!geometry.massMoment.empty() && row[Mass]!=0.
            && grid_.active(donor-s) && grid_.active(donor+s);
        row[Stencil]=stencil?1.:0.;
        for(int d=0;d<2;++d) {
            const int p=d*n+donor;
            row[Ux+d]=from[p];
            if(stencil) {row[LowerX+d]=from[p-s];row[UpperX+d]=from[p+s];}
            row[AdvX+d]=momentumFace_[d][f];
        }
    }
}

void PlanarMomentum::captureProjectedFaces() {
    // 此时两种面速都与位置输运的终点相配。端点气体交接可能改变本征速度。
    for(std::size_t i=0;i<particleSlots_.size();++i) {
        auto* row=particleFaces_.data()+i*Count;
        row[Projected]=speed_[particleSlots_[i]];
        row[Intrinsic]=intrinsic_[particleSlots_[i]];
    }
}

void PlanarMomentum::publishParticleFaces(int step,double time) {
    // 局部槽必须活到所有校正轮结束。每次投影覆盖同两列，接受后才丢弃索引并路由最终记录。
    particleSlots_.clear();
    auto& runtime=grid_.runtime;
    if(runtime.distributed())
        runtime.routeEntities(std::vector<int>(particleKeys_.size(),-1),Count,particleKeys_,particleFaces_);
    if(!SF::logFromThisProcess())return;
    std::vector<std::size_t> order(particleKeys_.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto i,auto j){
        if(particleKeys_[i]!=particleKeys_[j])return particleKeys_[i]<particleKeys_[j];
        return particleFaces_[i*Count+Sub]<particleFaces_[j*Count+Sub];
    });
    const bool linear=grid_.model.usesMassMoment();
    const bool shear=grid_.model.wallMomentum==FDM::ImmiscibleInput::WallMomentum::LinearNoSlip;
    for(auto i:order) {
        const auto key=particleKeys_[i];
        const auto* row=particleFaces_.data()+i*Count;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" cell="<<key/2
            <<" axis="<<key%2<<" first="<<int(row[First])<<" total="<<row[Total]
            <<" gas="<<row[Gas]<<" liquid="<<row[Liquid]<<" mass="<<row[Mass]
            <<" sweep="<<row[Sweep]<<" rate="<<row[Rate]
            <<" beforeL="<<row[BeforeL]<<" beforeR="<<row[BeforeR]
            <<" endL="<<row[EndL]<<" endR="<<row[EndR]
            <<" alphaL="<<row[AlphaL]<<" alphaR="<<row[AlphaR]<<" wall="<<int(row[Wall]);
        if(!volume_->faceFraction.empty())line<<" faceFraction="<<row[Coverage];
        if(grid_.model.unsplit())line<<" sub="<<int(row[Sub])<<" segments="<<int(row[Segments]);
        if(linear)line<<" moment="<<row[Moment];
        if(!momentScale_.empty())line<<" momentScale="<<row[Limiter];
        if(shear)line<<" shearMass="<<row[ShearMass];
        if(shear && linear)line<<" shearMoment="<<row[ShearMoment];
        line<<" ux="<<row[Ux]<<" uy="<<row[Uy]<<" stencil="<<int(row[Stencil]);
        if(row[Stencil]!=0.)line<<" lowerX="<<row[LowerX]<<" lowerY="<<row[LowerY]
                                <<" upperX="<<row[UpperX]<<" upperY="<<row[UpperY];
        line<<" advX="<<row[AdvX]<<" advY="<<row[AdvY]
            <<" projected="<<row[Projected]<<" intrinsic="<<row[Intrinsic];
        SF::broadcast("ParticleFace ",line.str());
    }
}
} // namespace SF::SolverAlgorithm
