/// @file SF_resolvedParcels.cpp
/// @brief 用原相通量连接物理步两端的气区。只在一对一闭合路径延续分片，逐格核算两种持有方式的收支。

#include "SF_resolvedParcels.h"
#include "core/interfaces/SF_log.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace SF::SolverAlgorithm {
namespace {
using Id=std::int64_t;
using Region=GeometricTransport::GasRegion;
constexpr std::size_t pointArea=11; // 仅排液模型占用的尾列，与已有十一项在同一次 SUM 中归并。

// 支撑格数与拓扑决定是否交接，不使用浮点积分的相对误差作为判据。
const char* obstruction(const Region& r,int limit) {
    if(r.wall>0. || r.opening>0.)return "boundary";
    if(r.adjacent)return "adjacent";
    if(r.cells>limit)return "size";
    return nullptr;
}

struct Path {
    std::vector<std::size_t> from,to; ///< 两端按瞬时标签升序的气区下标。
    bool exterior=false;
};

void uniqueAcrossBlocks(const PlanarGrid& grid,std::vector<Id>& keys) {
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    grid.runtime.globalIdentifierUnion(keys);
}
} // namespace

ResolvedParcels::ResolvedParcels(const PlanarGrid& grid,View& euler,View& parcel)
    :grid_(grid),policy_(grid.model.resolvedParcels.value()),euler_(euler),parcel_(parcel),beta_(grid.total) {}

void ResolvedParcels::read(Array& total,const View& published) const {
    bool valid=true;
    for(int c:grid_.owned) {
        const double a=euler_.read(grid_.fieldCell(c),0),b=parcel_.read(grid_.fieldCell(c),0);
        total[c]=a+b;
        valid=valid && a>=0. && b>=0. && (a==0. || b==0.) && total[c]<=1. && total[c]==published.read(grid_.fieldCell(c),0);
    }
    grid_.require(valid,"Accepted Euler and parcel gas must be disjoint and compose exactly the published fraction");
}

void ResolvedParcels::match(const GeometricTransport& geometry,const Frame& before,const Frame& after,
                            const Labels& groups,std::set<Id>& blocked) {
    // 每个根格为一条边的唯一提供者。全域只对齐各时间组和端点下标，不收集逐格分片。
    Labels keys;
    for(int c:grid_.owned)if(groups[c] && groups[c]==grid_.globalCell(c)+1)keys.push_back(groups[c]);
    uniqueAcrossBlocks(grid_,keys);
    constexpr std::size_t maxCount=std::numeric_limits<int>::max();
    const auto oldCount=before.regions.size(),newCount=after.regions.size();
    if(keys.empty() || keys.size()>maxCount || oldCount>maxCount || newCount>maxCount)
        throw std::runtime_error("Missing or oversized swept region graph for resolved parcels");
    const Id count=Id(keys.size());
    Labels edges;
    bool valid=true;
    for(int c:grid_.owned)if(groups[c]) {
        const Id root=grid_.globalCell(c)+1;
        const bool oldRoot=before.labels[c]==root,newRoot=after.labels[c]==root;
        bool exchange=false;
        for(int d=0;d<2;++d)for(int sign:{-1,1})
            if(!grid_.active(c+sign*grid_.stride[d]) && geometry.gasOut(c,d,sign)!=0.)exchange=true;
        if(!oldRoot && !newRoot && !exchange)continue;
        const auto g=std::lower_bound(keys.begin(),keys.end(),groups[c]);
        if(g==keys.end() || *g!=groups[c]) {valid=false;continue;}
        const Id k=g-keys.begin();
        // 商 0 标记有实际边界通量。其余商从 1 起依次表示旧、新气区。两序号始终走整数通道。
        if(exchange)edges.push_back(k);
        const auto connect=[&](const Frame& frame,Id offset) {
            const auto it=std::lower_bound(frame.regions.begin(),frame.regions.end(),root,
                [](const Region& r,Id label){return r.label<label;});
            if(it==frame.regions.end() || it->label!=root) {valid=false;return;}
            edges.push_back((1+offset+(it-frame.regions.begin()))*count+k);
        };
        if(oldRoot)connect(before,0);
        if(newRoot)connect(after,Id(oldCount));
    }
    grid_.require(valid,"Missing canonical PLIC endpoint or swept region identity");
    uniqueAcrossBlocks(grid_,edges);
    std::vector<Path> paths(keys.size());
    std::size_t seen=0;
    for(Id edge:edges) {
        const auto ordinal=std::size_t(edge/count);
        auto& path=paths[std::size_t(edge%count)];
        if(!ordinal) {path.exterior=true;continue;}
        if(ordinal!=++seen || ordinal>oldCount+newCount)
            throw std::runtime_error("Duplicate or missing endpoint in the resolved parcel graph");
        if(ordinal<=oldCount)path.from.push_back(ordinal-1);
        else path.to.push_back(ordinal-1-oldCount);
    }
    if(seen!=oldCount+newCount)throw std::runtime_error("Incomplete resolved parcel graph");

    for(std::size_t k=0;k<paths.size();++k) {
        const auto& path=paths[k];
        for(const auto i:path.from) {
            const auto old=before.regions[i].label;
            const auto parcel=current_.find(old);
            if(parcel==current_.end())continue;
            // 拓扑不明时整只泡在步首交还，禁止按新质心最近距离分摊原有编号。
            const char* reason=path.exterior?"exchange":
                (path.from.size()!=1 || path.to.size()!=1)?"topology":
                obstruction(after.regions[path.to[0]],policy_.releaseCells);
            if(reason) {
                releases_.emplace(old,reason);
                for(const auto j:path.to)blocked.insert(after.regions[j].label);
            } else {
                pending_.emplace(after.regions[path.to[0]].label,parcel->second);
                carried_.insert(keys[k]);
            }
        }
    }
    if(current_.size()!=carried_.size()+releases_.size() || carried_.size()!=pending_.size())
        throw std::runtime_error("A resolved parcel has no unique continuation or release");
}

void ResolvedParcels::prepare(const GeometricTransport& geometry,const Array& old,const Array& total,const Array* points,
                              const Frame& before,const Frame& after,const Labels& groups,int step,double time) {
    pending_.clear();
    releases_.clear();
    carried_.clear();
    next_=last_;
    const bool active=policy_.active(time);
    if(active) {
        std::set<Id> blocked;
        if(occupied())match(geometry,before,after,groups,blocked);
        // 新号按全局根格升序分配，完全独立于消息到达顺序和分区方式。已经注销的号不再使用。
        for(const auto& r:after.regions) {
            if(blocked.count(r.label) || pending_.count(r.label) || obstruction(r,policy_.captureCells))continue;
            if(next_==std::numeric_limits<Id>::max())throw std::runtime_error("Exhausted resolved parcel identities");
            pending_.emplace(r.label,++next_);
        }
    } else {
        for(const auto& item:current_)releases_.emplace(item.first,"window");
    }

    // 交回发生在步首，接收发生在步末。仅延续组把完整两向气量通量记到分片一侧。
    // 这两个视角相加严格回到原总气量方程，不对同一条带做第二次几何计算。
    std::fill(beta_.begin(),beta_.end(),0.);
    sums_.clear();
    if(!active && !occupied())return;
    sums_.resize(pointArea+(points?1:0));
    const double area=GeometricTransport::GasIntegral::scale*grid_.h*grid_.h;
    bool valid=true;
    for(int c:grid_.owned) {
        const bool carried=!carried_.empty() && carried_.count(groups[c]);
        const double a0=old[c],a1=total[c];
        const double b0=step?parcel_.read(grid_.fieldCell(c),0):0.;
        const Id label=active?after.labels[c]:0;
        const auto found=pending_.find(label);
        const bool attached=found!=pending_.end();
        const double b1=attached?a1:0.;
        const double give=carried?0.:b0;
        const double take=carried?0.:b1;
        const bool oldParcel=occupied() && current_.count(before.labels[c]);
        valid=valid && b0==(oldParcel?a0:0.) && a1>=0. && a1<=1. &&
              (!carried || (b0==a0 && b1==a1)) && (!attached || (found->second<=last_)==carried);
        beta_[c]=b1;
        double net=0.;
        if(step)for(int d=0;d<2;++d)for(int sign:{-1,1}) {
            const double flow=geometry.gasOut(c,d,sign);
            net+=flow;
            if(carried && flow!=0.) {
                const int t=c+sign*grid_.stride[d];
                valid=valid && grid_.active(t) && groups[t]==groups[c];
                if(sign>0)sums_[9]+=std::abs(flow)*area;
            }
        }
        // 流入和流出按同一个持有格的外向符号核算。对分量分别取绝对值以发现局部串账。
        const double parcelDefect=(b1-b0)+(carried?net:0.)+give-take;
        const double eulerDefect=((a1-b1)-(a0-b0))+(carried?0.:net)+take-give;
        sums_[0]+=b0*area;
        sums_[1]+=b1*area;
        sums_[2]+=take*area;
        sums_[3]+=give*area;
        sums_[4]+=(a1-b1)*area;
        // 分片已经包含在 a1 中。独立点才另占体积，不能以其材料密度猜测载液份额。
        const double displaced=points?(*points)[c]:0.;
        valid=valid && displaced>=0. && displaced<1. && (displaced==0. || a1==0.);
        sums_[5]+=(1.-a1-displaced)*area;
        if(points)sums_[pointArea]+=displaced*area;
        sums_[6]+=parcelDefect*area;
        sums_[7]+=std::abs(parcelDefect)*area;
        sums_[8]+=std::abs(eulerDefect)*area;
        sums_[10]+=((a1-b1)+b1-a1)*area;
    }
    grid_.require(valid,"Invalid allocation, overlapping point and gas volumes, duplicate gas inventory or unpaired parcel sweep before acceptance");
    grid_.runtime.globalSum(sums_);
    if(!std::all_of(sums_.begin(),sums_.end(),[](double v){return std::isfinite(v);}) || sums_[10]!=0.)
        throw std::runtime_error("Non-finite resolved parcel balance or inconsistent gas partition");
    // 每个物理格（含共享角点）从唯一持有行获取占位。纯液或无分片格的占位严格为零。
    if(!pending_.empty())grid_.copy("volume.parcelOccupancy",beta_,1,1);
    valid=true;
    for(int c:grid_.local) {
        const double expected=active && pending_.count(after.labels[c])?total[c]:0.;
        valid=valid && beta_[c]==expected;
    }
    grid_.require(valid,"Shared resolved parcel occupancy does not match the accepted PLIC footprint");
}

void ResolvedParcels::report(const Frame& before,const Frame& after,int step,double time,double oldTime) const {
    if(!SF::logFromThisProcess() || sums_.empty())return;
    const auto amount=[&](int k){return GeometricTransport::GasIntegral{sums_[k]};};
    std::ostringstream summary;
    summary<<std::setprecision(17)<<"step="<<step<<" time="<<time
           <<" connectivity="<<(policy_.connectivity==GeometricTransport::GasConnectivity::PositiveCells?"positiveCells":"plicAperture")
           <<" count="<<pending_.size()<<" captured="<<next_-last_<<" continued="<<carried_.size()
           <<" released="<<releases_.size()<<" oldParcel="<<amount(0)<<" newParcel="<<amount(1)
           <<" capture="<<amount(2)<<" release="<<amount(3)<<" euler="<<amount(4)<<" liquid="<<amount(5);
    if(sums_.size()>pointArea)summary<<" particleArea="<<amount(pointArea);
    summary<<" parcelDefect="<<amount(6)<<" parcelDefectL1="<<amount(7)<<" eulerDefectL1="<<amount(8)
           <<" parcelSweep="<<amount(9)<<" allocationDefect="<<amount(10);
    SF::broadcast("GasAllocation ",summary.str());
    const auto write=[&](const Region& r,Id id,const char* action,const char* reason,double sampleTime) {
        const double rho=grid_.model.gas.rho;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" action="<<action<<" reason="<<reason
            <<" sampleTime="<<sampleTime<<" id="<<id<<" label="<<r.label<<" cells="<<r.cells;
        r.writeMoments(line,rho,false);
        SF::broadcast("GasParcel ",line.str());
    };
    // release 使用本区间步首的几何和冲量，其余两类使用步末的候选。step 标识相同的收支区间。
    for(const auto& r:before.regions)if(const auto it=releases_.find(r.label);it!=releases_.end())
        write(r,current_.at(r.label),"release",it->second,oldTime);
    for(const auto& r:after.regions)if(const auto it=pending_.find(r.label);it!=pending_.end()) {
        if(it->second>last_)write(r,it->second,"capture","isolated",time);
        else write(r,it->second,"continue","oneToOne",time);
    }
}

void ResolvedParcels::accept(State::StateBundle& state,const Array& total,const Frame& before,
                             const Frame& after,int step,double time) {
    for(int c:grid_.local)for(int k:grid_.fieldCells(c)) {
        parcel_.write(k,0,beta_[c]);
        euler_.write(k,0,total[c]-beta_[c]);
    }
    state.distributed.markModified(euler_.name,euler_.blockId);
    state.distributed.markModified(parcel_.name,parcel_.blockId);
    report(before,after,step,time,state.time);
    current_.swap(pending_);
    last_=next_;
}
} // namespace SF::SolverAlgorithm
