/// @file SF_supportSphere.cpp
/// @brief 按体积与质心将点气量交回球面，按净差排液并按需携带显热与预测速度的黏性分量。
#include "SF_spatialParticles.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include "methods/math/geometry/SF_boxCut.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <tuple>
#include <stdexcept>

namespace SF::SolverAlgorithm {
namespace {
using Id=std::int64_t;
using Vec=SpatialSampling::Vec;
using Dot=Math::CompensatedDot;
using Model=FDM::ImmiscibleInput;

// 只在一组的规范持有者上存在（最小格号，或原捕获组首点的宿主）。moment 是 Σ β_pc V_p，未乘气相密度。
struct Member {
    int owner;
    double b;
    Vec moment,u;
    double temperature=0.;
    Vec radial{};
    double a=0.,radius=0.;
    double gasGain=0.,gasTemperature=0.,liquidTemperature=0.;
    Vec targetGas{},mixed{},delivered{};
    Dot received{0.};
    std::optional<Vec> viscous{}; ///< 只有合并后的排液组按需搬运载液黏性增速。混合后改存其在新速度中的份额 [m/s]。
};
using Group=std::map<Id,Member>;

Vec location(Id cell,const CartesianBox& grid) {
    Vec index;
    for(int d=0;d<3;++d) {
        index[d]=double(cell%grid.size[d]);
        cell/=grid.size[d];
    }
    return index;
}

// 对给出的明确支撑积分。球不能越过支撑边界，也不能只落在没有可定向界面的单格中。
// 原点选组内第一格，使远离全域原点的小球仍按局部格距累计一阶矩。
double shape(Group& group,const CartesianBox& grid) {
    const auto anchor=location(group.begin()->first,grid);
    Dot volume(0.);
    std::array<Dot,3> moment{Dot(0.),Dot(0.),Dot(0.)};
    for(auto& [key,p]:group) {
        const auto x=location(key,grid);
        volume.addProduct(1.,p.b);
        for(int d=0;d<3;++d) {
            p.radial[d]=x[d]-anchor[d];
            moment[d].addProduct(p.radial[d],p.b);
        }
    }
    const double radius=std::cbrt(volume.value()*(3./(4.*3.14159265358979323846)));
    if(!(radius>0. && std::isfinite(radius)))throw std::runtime_error("invalid volume-equivalent radius");
    Dot error(0.);
    int cuts=0;
    Member* pivot=nullptr;
    for(auto& [key,p]:group) {
        for(int d=0;d<3;++d)p.radial[d]-=moment[d].value()/volume.value();
        const auto& x=p.radial;
        p.a=Math::Geometry::sphereCellFraction(x,radius);
        if(!(p.a>=0. && p.a<=1.))throw std::runtime_error("invalid sphere fraction");
        error.addProduct(1.,p.b);
        error.addProduct(-1.,p.a);
        if(p.a==0.)continue;
        if(p.a!=1.) {
            if(!(std::hypot(x[0],x[1],x[2])>0.))throw std::runtime_error("mixed cell centre has no radial normal");
            ++cuts;
            if(!pivot || std::abs(p.a-.5)<std::abs(pivot->a-.5))pivot=&p;
        }
        // 球的正体积交格面连通。逐一查相邻的缺格，不能把越界薄帽误认为积分尾差。
        Id stride=1;
        for(int d=0;d<3;++d) {
            const Id i=(key/stride)%grid.size[d];
            for(int sign:{-1,1}) {
                if(i+sign>=0 && i+sign<grid.size[d] && group.count(key+sign*stride))continue;
                auto offset=x;
                offset[d]+=sign;
                if(Math::Geometry::sphereCellFraction(offset,radius)!=0.)
                    throw std::runtime_error("sphere extends beyond the selected point support");
            }
            stride*=grid.size[d];
        }
    }
    if(cuts<2)throw std::runtime_error("fewer than two distinct mixed cells on the reconstructed sphere");
    if(std::abs(error.value())>1024.*std::numeric_limits<double>::epsilon()*volume.value())
        throw std::runtime_error("integrated sphere does not enclose the released volume");
    // 仅在闭合误差通过后，以支撑总体积减其余交格积分定义条件最好的混合格。
    // 不能靠改变纯相、截断或补给缺格来满足该约束。
    pivot->a+=error.value();
    if(!(pivot->a>0. && pivot->a<1.))throw std::runtime_error("volume closure changes sphere cut topology");
    return radius;
}

// 给体按真实交出量混合。气体从 b>a 格流向 a>b 格，液体沿相反方向流动。
struct Pool {
    Dot amount{0.},thermal{0.};
    std::array<Dot,3> momentum{Dot(0.),Dot(0.),Dot(0.)};
    std::array<Dot,3> viscous{Dot(0.),Dot(0.),Dot(0.)};
    void add(double q,const Member& p,bool gas) {
        amount.addProduct(1.,q);
        thermal.addProduct(q,p.temperature);
        for(int d=0;d<3;++d) {
            momentum[d].addProduct(q,gas?p.moment[d]/p.b:p.u[d]);
            if(!gas && p.viscous)viscous[d].addProduct(q,(*p.viscous)[d]);
        }
    }
};

// 每一来源使用自己的给体总量与速度。target 与 source 可以相同（按正占位连通或没有来源重叠）。
double moveGas(Group& source,Group& target,const CartesianBox& grid) {
    const double radius=shape(source,grid);
    Pool gas;
    Dot demand(0.);
    for(const auto& [id,p]:source) {
        if(p.a>p.b)demand.addProduct(1.,p.a-p.b);
        if(p.b>p.a)gas.add(p.b-p.a,p,true);
    }
    const double supply=gas.amount.value();
    if((supply>0.)!=(demand.value()>0.))throw std::runtime_error("unpaired gas redistribution within one origin");
    for(const auto& [id,p]:source) {
        auto& row=target.at(id);
        row.received.addProduct(1.,p.b);
        if(p.a==0.)continue;
        if(&source!=&target && row.a>0.)throw std::runtime_error("distinct reconstructed spheres cut the same cell");
        row.radius=radius;
        row.radial=p.radial;
        row.a=p.a;
        const double gain=std::max(0.,p.a-p.b);
        row.gasGain=gain;
        if(gain>0.)row.gasTemperature=gas.thermal.value()/supply;
        for(int d=0;d<3;++d) {
            const double retained=p.b>p.a?(p.a/p.b)*p.moment[d]:p.moment[d];
            const double incoming=gain>0.?gain*(gas.momentum[d].value()/supply):0.;
            row.targetGas[d]=retained+incoming;
        }
    }
    return std::abs(supply-demand.value());
}

// 其它来源的点量也可能在本格退出。只按总差额排液，避免在同一格重复使用液体。
void mixLiquid(Group& group,const Model& model) {
    Pool liquid;
    Dot demand(0.),volume(0.);
    for(const auto& [id,p]:group) {
        if(!(std::abs(p.received.value()-p.b)<=128.*std::numeric_limits<double>::epsilon()*p.b))
            throw std::runtime_error("origin contributions do not recover the removed occupancy");
        volume.addProduct(1.,p.b);
        if(p.a>p.b)liquid.add(p.a-p.b,p,false);
        if(p.b>p.a)demand.addProduct(1.,p.b-p.a);
    }
    const double supply=liquid.amount.value();
    if((supply>0.)!=(demand.value()>0.) ||
       std::abs(supply-demand.value())>1024.*std::numeric_limits<double>::epsilon()*volume.value())
        throw std::runtime_error("unpaired net liquid counterflow");
    const double rg=model.gas.rho,rl=model.liquid.rho;
    for(auto& [key,p]:group) {
        const double gain=std::max(0.,p.a-p.b),loss=std::max(0.,p.b-p.a);
        if(loss>0.)p.liquidTemperature=liquid.thermal.value()/supply;
        for(int d=0;d<3;++d) {
            // 对接近纯气或纯液的格只累加非负留存体积。避免从两个大动量之差恢复小余量。
            const double liqIn=loss>0.?loss*(liquid.momentum[d].value()/supply):0.;
            const double gasMomentum=rg*p.targetGas[d];
            const double liquidMomentum=rl*((1.-std::max(p.a,p.b))*p.u[d]+liqIn);
            p.delivered[d]=gasMomentum+rl*(liqIn-gain*p.u[d]);
            p.mixed[d]=(gasMomentum+liquidMomentum)/model.density(p.a);
            if(!std::isfinite(p.mixed[d]) || !std::isfinite(p.delivered[d]))
                throw std::runtime_error("unrepresentable counterflow momentum");
            if(p.viscous) {
                // 多来源气体与本步载液应力无关。仅按格内净差分配液体携带的增速。
                auto& change=(*p.viscous)[d];
                const double incoming=loss>0.?loss*(liquid.viscous[d].value()/supply):0.;
                change=rl*((1.-std::max(p.a,p.b))*change+incoming)/model.density(p.a);
                if(!std::isfinite(change))throw std::runtime_error("unrepresentable viscous velocity after liquid counterflow");
            }
        }
    }
}

using Sources=std::map<int,Group>;

// 仅在共用格的排液组持有者上归并。不同进程的接收次序不得进入浮点求和序。
void splitGas(const std::vector<Id>& ids,const std::vector<double>& values,const std::vector<int>& component,
              std::map<std::size_t,Group>& groups,std::map<int,Sources>& sources) {
    struct Part {Id cell;int origin,offset;double volume;Vec v;};
    std::vector<Part> rows;
    rows.reserve(ids.size());
    for(std::size_t i=0;i<ids.size();++i) {
        const auto* r=values.data()+6*i;
        rows.push_back({ids[i],int(r[0]),int(r[1]),r[2],{r[3],r[4],r[5]}});
    }
    std::sort(rows.begin(),rows.end(),[](const auto& a,const auto& b) {
        return std::tie(a.origin,a.cell,a.offset)<std::tie(b.origin,b.cell,b.offset);
    });
    for(std::size_t i=0;i<rows.size();) {
        const int origin=rows[i].origin,j=component.at(origin);
        const Id cell=rows[i].cell;
        const auto& whole=groups.at(j).at(cell);
        Dot amount(0.);
        std::array<Dot,3> moment{Dot(0.),Dot(0.),Dot(0.)};
        int previous=-1;
        do {
            const auto& p=rows[i++];
            if(p.offset<=previous || !(p.volume>0.))throw std::runtime_error("invalid or duplicate origin term");
            previous=p.offset;
            amount.addProduct(1.,p.volume);
            for(int d=0;d<3;++d)moment[d].addProduct(p.volume,p.v[d]);
        } while(i<rows.size() && rows[i].origin==origin && rows[i].cell==cell);
        const Vec v{moment[0].value(),moment[1].value(),moment[2].value()};
        sources[j][origin].emplace(cell,Member{whole.owner,amount.value(),v,whole.u,whole.temperature});
    }
}
} // namespace

void SpatialParticles::returnSpheres(Array& alpha,Array& u,const Array* temperature,Array* viscous,
    Array owners,const std::vector<std::vector<int>>& cells,const Array& mark,
    const std::vector<int>& component,const std::vector<Id>& keys) {
    auto& t=*transfer_;
    const auto& beta=volume_->next;
    std::map<Id,int> local;
    bool valid=true;
    for(std::size_t j=0;j<mark.size();++j)if(mark[j])for(int c:cells[j]) {
        const Id id=sampling_.natural(c);
        if(alpha[c]!=0. || !(beta[c]>0. && beta[c]<=*input_.maximumFraction) ||
           !local.emplace(id,c).second)valid=false;
    }
    require(valid,"3D supportSphere requires unique point donors in pure liquid");
    runtime_.globalSum(owners);
    std::vector<int> dest;
    std::vector<Id> ids;
    Array payload;
    for(std::size_t j=0;j<mark.size();++j)if(mark[j]) {
        if(!(owners[j]>=1. && owners[j]-1.<=std::numeric_limits<int>::max())) {valid=false;continue;}
        for(int c:cells[j]) {
            dest.push_back(int(owners[j]-1.));
            ids.push_back(sampling_.natural(c));
            // 只有全域并集中的稀疏序号和块号是可精确表示的 int。真实格号通过整数消息传送。
            payload.insert(payload.end(),{double(j),double(block_),beta[c]});
            for(int d=0;d<3;++d)payload.push_back(volume_->momentum[d*n_+c]);
            for(int d=0;d<3;++d)payload.push_back(u[d*n_+c]);
            if(temperature)payload.push_back((*temperature)[c]);
            if(viscous)for(int d=0;d<3;++d)payload.push_back((*viscous)[d*n_+c]);
        }
    }
    require(valid,"3D supportSphere needs one canonical owner for every selected component");
    const int width=(temperature?10:9)+(viscous?3:0),back=(temperature?14:11)+(viscous?3:0);
    runtime_.routeEntities(dest,width,ids,payload);
    std::map<std::size_t,Group> groups;
    for(std::size_t k=0;k<ids.size();++k) {
        const double* r=payload.data()+k*width;
        const auto j=std::size_t(r[0]);
        Member member{int(r[1]),r[2],{r[3],r[4],r[5]},{r[6],r[7],r[8]}};
        if(temperature)member.temperature=r[9];
        if(viscous)member.viscous=Vec{r[width-3],r[width-2],r[width-1]};
        if(j>=mark.size() || owners[j]!=double(block_)+1. || !groups[j].emplace(ids[k],member).second)valid=false;
    }
    require(valid,"3D supportSphere needs one unique row per selected cell, routed to its component owner");
    ids.clear();payload.clear();dest.clear();
    std::string message="3D supportSphere requires complete sphere coverage, disjoint target cells, multiple oriented cuts and conservative volume pairing";
    std::vector<int> counts(component.size());
    if(!component.empty()) {
        for(int j:component)++counts[j];
        // 点仍在其端点宿主。仅多来源的已选排液组需要逐点拆分，每个正权项按全局格号直达组持有者。
        for(const auto& p:pending_) {
            const auto it=std::lower_bound(keys.begin(),keys.end(),p.captureRoot());
            if(it==keys.end() || *it!=p.captureRoot()) {valid=false;continue;}
            const int origin=int(it-keys.begin()),j=component[origin];
            if(!mark[j] || counts[j]<2)continue;
            p.at.eachWeight([&](int c,double w) {
                dest.push_back(int(owners[j]-1.));
                ids.push_back(sampling_.natural(c));
                payload.insert(payload.end(),{double(origin),double(p.groupOffset),p.fraction*w,p.v[0],p.v[1],p.v[2]});
            });
        }
        require(valid,"3D supportSphere lost a selected capture origin");
        runtime_.routeEntities(dest,6,ids,payload);
    }
    try {
        std::map<int,Sources> sources;
        if(!component.empty())splitGas(ids,payload,component,groups,sources);
        ids.clear();payload.clear();dest.clear();
        for(auto& [j,group]:groups) {
            if(!component.empty() && counts[j]>1) {
                auto& parts=sources.at(int(j));
                if(int(parts.size())!=counts[j])throw std::runtime_error("missing gas origin on a shared support");
                for(auto& [origin,part]:parts)t.gasL1+=moveGas(part,group,grid_);
            } else t.gasL1+=moveGas(group,group,grid_);
            mixLiquid(group,carrier_);
            for(const auto& [id,p]:group) {
                dest.push_back(p.owner);
                ids.push_back(id);
                payload.insert(payload.end(),{p.a,p.radial[0],p.radial[1],p.radial[2],p.radius});
                payload.insert(payload.end(),p.mixed.begin(),p.mixed.end());
                payload.insert(payload.end(),p.delivered.begin(),p.delivered.end());
                if(temperature)payload.insert(payload.end(),{p.gasGain,p.gasTemperature,p.liquidTemperature});
                if(viscous)payload.insert(payload.end(),p.viscous->begin(),p.viscous->end());
            }
        }
    } catch(const std::exception& e) {valid=false;message+=". ";message+=e.what();}
    require(valid,message.c_str());
    runtime_.routeEntities(dest,back,ids,payload);
    t.cells.reserve(local.size());
    for(std::size_t k=0;k<ids.size();++k) {
        const auto entry=local.find(ids[k]);
        if(entry==local.end()) {valid=false;continue;}
        const int c=entry->second;
        const double* r=payload.data()+k*back;
        const double before=carrier_.carrierDensity(0.,beta[c]),after=carrier_.density(r[0]);
        t.cells.push_back({c,{r[1],r[2],r[3]},r[4],beta[c],temperature?r[11]:0.,
                           temperature?r[12]:0.,temperature?r[13]:0.});
        alpha[c]=t.gas[c]=r[0];
        for(int d=0;d<3;++d) {
            const int slot=d*n_+c;
            const double old=u[slot],next=r[5+d],added=r[8+d];
            t.momentum[d]+=added;
            t.momentumL1+=std::abs(after*next-before*old-added);
            t.kinetic+=.5*(after*next*next-before*old*old);
            u[slot]=next;
            if(viscous)(*viscous)[slot]=r[back-3+d];
        }
        local.erase(entry);
    }
    require(valid && local.empty(),"3D supportSphere must return each selected support row to its original owner");
}
} // namespace SF::SolverAlgorithm
