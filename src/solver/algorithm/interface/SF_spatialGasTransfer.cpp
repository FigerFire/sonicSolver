/// @file SF_spatialGasTransfer.cpp
/// @brief 投影端点上完整气体支撑的格心求积捕获、选择性交回与质量动量交接。
#include "SF_spatialParticles.h"
#include "SF_transferSchedule.h"
#include "SF_captureSupport.h"
#include "methods/math/geometry/SF_boxCut.h"
#include "solver/algorithm/pressure/SF_cartesianRegions.h"
#include "methods/math/discrete/SF_binary64Sum.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace SF::SolverAlgorithm {
namespace {
using Array=std::vector<double>;
using Id=std::int64_t;
using Vec=SpatialSampling::Vec;
using Runtime=FDM::IExecutionRuntime;

void unite(Runtime& runtime,std::vector<Id>& keys) {
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    runtime.globalIdentifierUnion(keys);
}
double speed2(const Vec& v) {return v[0]*v[0]+v[1]*v[1]+v[2]*v[2];}

// 只在捕获时借用端点切面。点占位没有 PLIC 切面，交回的分组规则与此独立。
struct GasTraces {
    const Array& normal;
    const Array& depth;
    int stride;
    bool connected(const Array& a,int l,int r,int d) const {
        const auto cut=[&](int c) {
            return Math::Geometry::BoxCut{{normal[c],normal[stride+c],normal[2*stride+c]},depth[c],a[c]>.5};
        };
        if(a[l]==1.)return a[r]==1. || !cut(r).pureFace(d,-1,false);
        if(a[r]==1.)return !cut(l).pureFace(d,1,false);
        return cut(l).overlapsGas(cut(r),d,1);
    }
};

// 默认按六邻接正体积分组。按来源时，两个点组若共用一格，必须一同交回并按净量排液。
// 界面和气相动量仍按来源重建。共享格的传递闭包只归并排液依赖，不改变原点号。
struct Supports {
    std::vector<int> group,component;
    int joint(int j) const {return component.empty()?j:component[j];}
    std::vector<std::vector<int>> cells;
    std::vector<Id> keys;
    Array diameter,owners;

    void allocate(Runtime& runtime) {
        unite(runtime,keys);
        if(keys.size()>std::size_t(std::numeric_limits<int>::max()))
            throw std::runtime_error("3D gasTransfer exceeds the supported number of groups");
        cells.resize(keys.size());
        owners.resize(keys.size());
    }

    void byOrigin(const std::vector<SpatialRecord>& points,const Array& beta,const CartesianBox& grid,
                  const SpatialSampling& sampling,int block,Runtime& runtime) {
        for(const auto& p:points)keys.push_back(p.captureRoot());
        allocate(runtime);
        std::vector<Id> ids;
        std::vector<int> destination;
        Array values;
        bool valid=true;
        std::vector<Id> edges;
        const Id count=Id(keys.size());
        const auto assign=[&](int c,int j) {
            if(c<0 || sampling.owner(c)!=block || !(beta[c]>0.) || j<0 || j>=count) {valid=false;return;}
            if(group[c]<0)group[c]=j;
            else if(group[c]!=j) {
                // 两个目录号各不超过 INT_MAX。消息保留为 int64，避免把点号或边编码成 double。
                edges.push_back(Id(std::min(group[c],j))*count+std::max(group[c],j));
            }
        };
        // 正权重决定共同交回依赖。只有确实共用格的组才需要拆分动量。
        for(const auto& p:points) {
            const int j=int(std::lower_bound(keys.begin(),keys.end(),p.captureRoot())-keys.begin());
            if(p.groupOffset==0)owners[j]=double(block)+1.;
            p.at.eachWeight([&](int c,double) {
                const int owner=sampling.owner(c);
                if(owner<0) {valid=false;return;}
                if(owner==block)assign(c,j);
                else {
                    ids.push_back(sampling.natural(c));
                    destination.push_back(owner);
                    values.push_back(double(j));
                }
            });
        }
        if(runtime.distributed()) {
            runtime.routeEntities(destination,1,ids,values);
            for(std::size_t i=0;i<ids.size();++i)assign(sampling.local(ids[i]),int(values[i]));
        }
        unite(runtime,edges);
        if(!edges.empty()) {
            component.resize(keys.size());
            std::iota(component.begin(),component.end(),0);
            const auto root=[&](int j) {
                while(j!=component[j]) {
                    component[j]=component[component[j]];
                    j=component[j];
                }
                return j;
            };
            for(Id edge:edges) {
                const int a=root(int(edge/count)),b=root(int(edge%count));
                component[std::max(a,b)]=std::min(a,b);
            }
            for(int j=0;j<count;++j)component[j]=root(j);
        }
        for(int c:grid.owned) {
            if(group[c]>=0) {
                group[c]=joint(group[c]);
                cells[group[c]].push_back(c);
            } else if(beta[c]!=0.)valid=false;
        }
        if(runtime.globalMinimum(valid?1.:0.)<.5)
            throw std::runtime_error("3D capturedComponent needs complete canonical support for each initial point or captured gas group");
    }

    Supports(const Array& a,const CartesianBox& grid,const SpatialSampling& sampling,
             Field& mesh,int block,Runtime& runtime,bool measure,const std::vector<SpatialRecord>* points=nullptr,
             const GasTraces* traces=nullptr)
        :group(a.size(),-1) {
        if(points)byOrigin(*points,a,grid,sampling,block,runtime);
        else {
            bool valid=true;
            const auto joined=[&](int c,int t,int d,int side) {
                if(sampling.owner(t)<0 || !(a[t]>0.))return false;
                if(!traces)return true;
                try {return traces->connected(a,side>0?c:t,side>0?t:c,d);}
                catch(const std::exception&) {valid=false;return false;}
            };
            CartesianRegions regions(mesh,block,runtime,grid.owned,-1,
                [&](int c){return sampling.natural(c);},[&](int c){return a[c]>0.;},joined);
            if(traces && runtime.globalMinimum(valid?1.:0.)<.5)
                throw std::runtime_error("3D plicAperture capture needs valid, current mixed-cell cuts on each shared gas face");
            regions.propagate();
            for(int c:grid.owned)if(regions.parent[c]==c)keys.push_back(regions.labels[c]);
            allocate(runtime);
            for(int c:grid.owned)if(regions.parent[c]>=0) {
                const int j=int(std::lower_bound(keys.begin(),keys.end(),regions.labels[c])-keys.begin());
                group[c]=j;
                cells[j].push_back(c);
                if(sampling.natural(c)+1==keys[j])owners[j]=double(block)+1.;
            }
        }
        if(!measure)return;
        // 等体积球径是离散事件判据。对规范格的非负体积作可复现求和，
        // 避免阈值附近因并行树改变捕获集合。按批复用临时列，未配置则无需这次求和。
        diameter.resize(keys.size());
        // 按来源时从记录本身读取代表体积。不能把重叠格的占位分别计入每个来源。
        std::vector<std::vector<double>> amounts;
        if(points) {
            amounts.resize(keys.size());
            for(const auto& p:*points)
                amounts[std::lower_bound(keys.begin(),keys.end(),p.captureRoot())-keys.begin()].push_back(p.fraction);
        }
        Array work,encoded;
        for(std::size_t base=0;base<cells.size();base+=512) {
            const auto end=std::min(base+512,cells.size());
            work.clear();
            for(auto j=base;j<end;++j) {
                Math::Binary64Sum sum;
                if(points)for(double q:amounts[j])sum.add(q);
                else for(int c:cells[j])sum.add(a[c]);
                sum.encode(encoded);
                work.insert(work.end(),encoded.begin(),encoded.end());
            }
            runtime.globalSum(work);
            auto it=work.begin();
            for(auto j=base;j<end;++j) {
                std::copy_n(it,encoded.size(),encoded.begin());
                it+=encoded.size();
                const double amount=Math::Binary64Sum::decode(encoded);
                diameter[j]=std::cbrt(6.*amount/3.14159265358979323846);
            }
        }
    }
};

// 格心采用与流场相同的全域原点和立方格宽。记录数量与同一直径的实际球数相互独立。
Vec centre(Id id,const CartesianBox& grid) {
    Vec x;
    for(int d=0;d<3;++d) {
        x[d]=grid.origin[d]+double(id%grid.size[d])*grid.width[0];
        id/=grid.size[d];
    }
    return x;
}
} // namespace

bool SpatialParticles::releaseGas(Array& alpha,Array& u,const Array& normal,const Array& intercept,const Array* temperature,
                                  Array* viscous,double begin,double end,std::int64_t step) {
    auto& t=*transfer_;
    Transfer fresh;
    fresh.gas.swap(t.gas);
    t=std::move(fresh);
    std::fill(t.gas.begin(),t.gas.end(),0.);
    t.before=population_-(merges_?Id(merges_->count):0);
    t.last=lastAssigned_;
    const auto& law=*input_.gasTransfer;
    const TransferSchedule when(law,begin,end,step);
    when.check(false);
    if(!t.before || !(when.release || law.releaseGapCells || law.releaseMinFraction ||
                         law.releaseMinDiameterCells || law.resolveAtWall))return when.capture;

    const auto& beta=volume_->next;
    const double rho=carrier_.gas.rho;
    Supports supports(beta,grid_,sampling_,mesh_,block_,runtime_,law.releaseMinDiameterCells.has_value(),
                      law.byCapture?&pending_:nullptr);
    Array mark(supports.cells.size());
    if(mark.empty())throw std::runtime_error("3D gasTransfer lost all supports of nonempty point gas");
    for(std::size_t j=0;j<mark.size();++j) {
        if(when.release || (law.releaseMinDiameterCells && supports.diameter[j]>=*law.releaseMinDiameterCells))
            mark[supports.joint(int(j))]=1.;
        for(int c:supports.cells[j]) {
            if(law.releaseMinFraction && beta[c]>=*law.releaseMinFraction)mark[j]=1.;
            if(law.resolveAtWall)for(int d=0;d<3;++d)for(int s:{-1,1})
                if(sampling_.owner(c+s*grid_.stride[d])<0) {
                    const auto kind=carrier_.boundary[2*d+(s>0)].kind;
                    if(kind==FDM::InterfacePatch::Kind::Slip || kind==FDM::InterfacePatch::Kind::NoSlip)mark[j]=1.;
                }
        }
    }
    bool valid=true;
    try {
        for(const auto& p:pending_) {
            const int j=supports.group[p.at.host];
            if(j<0) {valid=false;continue;}
            if(law.releaseGapCells) {
                const double radius=.5*diameter(p.units)/grid_.width[0];
                const double distance=sampling_.boundaryDistance(p.at,alpha,normal,intercept);
                valid=valid && std::isfinite(distance) && distance>=0.;
                if(distance<=radius+*law.releaseGapCells)mark[j]=1.;
            }
        }
    } catch(const std::exception&) {valid=false;}
    require(valid,"3D gas release needs an occupied host and a finite signed PLIC distance in liquid");
    runtime_.globalMaximum(mark);
    for(std::size_t j=0;j<mark.size();++j)if(mark[supports.joint(int(j))])++t.releaseGroups;
    if(!t.releaseGroups)return when.capture;
    when.check(true);

    // 共用格的来源需从真实记录恢复各自的气相体积矩，故先交回后移走已选点。
    t.spherical=law.supportSphere();
    if(t.spherical)returnSpheres(alpha,u,temperature,viscous,std::move(supports.owners),supports.cells,mark,
                                 supports.component,supports.keys);
    std::size_t keep=0;
    for(const auto& p:pending_) {
        if(mark[supports.group[p.at.host]]==0.)pending_[keep++]=p;
        else t.pointKinetic-=.5*rho*p.fraction*speed2(p.v);
    }
    t.released=runtime_.globalSum(Id(pending_.size()-keep));
    pending_.resize(keep);
    if(t.released<=0 || t.released>t.before)
        throw std::runtime_error("3D gas release needs a nonempty selected population");

    // β 与 Σ β v 此刻仍是交回前的记录沉积。先把它们完整交给载流体，再重建余下点的端点量。
    if(!t.spherical)for(std::size_t j=0;j<mark.size();++j)if(mark[j])for(int c:supports.cells[j]) {
        const double b=beta[c];
        if(alpha[c]!=0. || !(b>0. && b<=*input_.maximumFraction)) {valid=false;continue;}
        const double before=carrier_.carrierDensity(0.,b),after=carrier_.density(b);
        t.gas[c]=b;
        alpha[c]=b;
        for(int d=0;d<3;++d) {
            const int k=d*n_+c;
            const double add=rho*volume_->momentum[k],old=u[k];
            const double next=(before*old+add)/after;
            valid=valid && std::isfinite(next);
            t.momentum[d]+=add;
            t.momentumL1+=std::abs(after*next-before*old-add);
            t.kinetic+=.5*(after*next*next-before*old*old);
            u[k]=next;
            // 返还的点动量不含本步载流体应力。面权分开时只把留存的黏性份额折入新质量。
            if(viscous) {
                (*viscous)[k]*=before/after;
                valid=valid && std::isfinite((*viscous)[k]);
            }
        }
    }
    require(valid,"3D gas release requires pure liquid support and finite remapped cell momentum");
    volume_->rebuild(pending_);
    for(std::size_t j=0;j<mark.size();++j)if(mark[j])for(int c:supports.cells[j]) {
        // 球外旧支撑可能没有欧拉气体，但其点相同样必须已全部撤销。
        t.gasL1+=std::abs(beta[c]);
        valid=valid && beta[c]==0.;
    }
    require(valid,"3D gas release split a point support");
    return when.capture;
}

void SpatialParticles::captureGas(Array& alpha,const Array& u,const Array& normal,const Array& intercept) {
    auto& t=*transfer_;
    const auto& law=*input_.gasTransfer;
    const auto& beta=volume_->next;
    const double rho=carrier_.gas.rho;
    const double limit=law.captureMaxFraction.value_or(*input_.maximumFraction);
    const GasTraces traces{normal,intercept,n_};
    Supports supports(alpha,grid_,sampling_,mesh_,block_,runtime_,law.captureMaxDiameterCells.has_value(),
                      nullptr,law.captureByAperture?&traces:nullptr);
    if(supports.cells.empty())return;
    const auto groups=supports.cells.size();
    Array blocked(groups),size(groups);
    for(std::size_t j=0;j<groups;++j) {
        size[j]=double(supports.cells[j].size());
        for(int c:supports.cells[j]) {
            if(alpha[c]>limit || t.gas[c]!=0. || beta[c]!=0.)blocked[j]=1.;
            // 格心必须可生成完整三线性模板。采用累计导数时还要排除向域外沉积的端点。
            for(int d=0;d<3;++d)for(int s:{-1,1})if(sampling_.owner(c+s*grid_.stride[d])<0) {
                const auto kind=carrier_.boundary[2*d+(s>0)].kind;
                const bool wall=kind==FDM::InterfacePatch::Kind::Slip || kind==FDM::InterfacePatch::Kind::NoSlip;
                if(s>0 || (!input_.cellMoments() && (u[d*n_+c]<0. || (u[d*n_+c]==0. && input_.derivativeOpening()))) ||
                   (law.resolveAtWall && wall))blocked[j]=1.;
            }
        }
    }
    runtime_.globalSum(size);
    runtime_.globalMaximum(blocked);
    for(std::size_t j=0;j<groups;++j)
        if(size[j]>law.captureCells || (law.captureMaxDiameterCells && supports.diameter[j]>*law.captureMaxDiameterCells))
            blocked[j]=1.;

    std::vector<Id> positive;
    const auto excludeJoint=[&](Array& mask) {
        const auto veto=jointlyBlocked(runtime_,grid_.owned,positive,[&](int c){
            const int j=supports.group[c];
            return mask[j]?Id(0):supports.keys[j];
        });
        for(Id key:veto)mask[std::lower_bound(supports.keys.begin(),supports.keys.end(),key)-supports.keys.begin()]=1.;
        t.jointRejected+=int(veto.size());
    };
    if(law.captureByAperture) {
        t.apertureGroups=int(groups);
        CartesianRegions bulk(mesh_,block_,runtime_,grid_.owned,-1,[&](int c){return sampling_.natural(c);},
            [&](int c){return alpha[c]>0.;},[&](int,int k,int,int){return sampling_.owner(k)>=0 && alpha[k]>0.;});
        bulk.propagate();
        positive=std::move(bulk.labels);
        excludeJoint(blocked);
    }

    bool valid=true;
    if(law.captureGapCells) {
        Array remaining=alpha;
        const double reach=*law.captureGapCells+.5*input_.sphere->diameter/grid_.width[0];
        // 同时试删所有候选。被否决的整组重新成为其余候选的障碍，直到集合不再收缩。
        while(std::find(blocked.begin(),blocked.end(),0.)!=blocked.end()) {
            ++t.gapRounds;
            for(std::size_t j=0;j<groups;++j)
                for(int c:supports.cells[j])remaining[c]=blocked[j]?alpha[c]:0.;
            if(runtime_.distributed()) {
                auto view=State::workspaceView("space.remainingGas",block_,mesh_,remaining,1,State::ExchangeKind::BoxState);
                view.boxDepth=3;
                runtime_.synchronizeTransient({view});
            }
            Array next=blocked;
            try {
                for(std::size_t j=0;j<groups;++j)if(!blocked[j])for(int c:supports.cells[j]) {
                    const auto at=sampling_.locate(centre(sampling_.natural(c),grid_));
                    if(!at || at->host!=c) {valid=false;continue;}
                    const double d=sampling_.boundaryDistance(*at,remaining,normal,intercept);
                    valid=valid && std::isfinite(d) && d>=0.;
                    if(d<=reach)next[j]=1.;
                }
            } catch(const std::exception&) {valid=false;}
            require(valid,"3D gas capture requires exact cell centres and a finite distance to remaining PLIC cuts");
            runtime_.globalMaximum(next);
            if(next==blocked)break;
            if(law.captureByAperture)excludeJoint(next);
            blocked.swap(next);
        }
    }

    std::vector<Id> chosen;
    for(std::size_t j=0;j<groups;++j)if(!blocked[j]) {
        ++t.captureGroups;
        for(int c:supports.cells[j])chosen.push_back(sampling_.natural(c));
    }
    if(!t.captureGroups)return;
    // 仅被捕获的格号进入有序并集。所有者独立取得相同的 ID 偏移，无需收集三维场。
    unite(runtime_,chosen);
    const auto count=Id(chosen.size());
    if(count<=0 || count>Id(std::numeric_limits<int>::max())-(t.before-t.released) ||
       lastAssigned_>std::numeric_limits<Id>::max()-count)
        throw std::runtime_error("3D gas capture cannot assign a distinct supported set of particle IDs");
    t.captured=count;
    t.last=lastAssigned_+count;
    for(std::size_t j=0;j<groups;++j)if(!blocked[j])for(int c:supports.cells[j]) {
        const auto cell=sampling_.natural(c);
        const auto where=std::lower_bound(chosen.begin(),chosen.end(),cell);
        const Vec x=centre(cell,grid_);
        const auto at=sampling_.locate(x);
        const Vec v{u[c],u[n_+c],u[2*n_+c]};
        const double a=alpha[c],m=a*grid_.volume*rho;
        if(!at || at->owner!=block_ || at->host!=c || at->offset!=Vec{} || where==chosen.end() || *where!=cell ||
           !(m>0. && std::isfinite(m))) {valid=false;continue;}
        // 选中气区的最小全域格号同样出现在 chosen 中。本批至多 INT_MAX 条，
        // 因而仅存序差即可精确保留源组号，不用给跨区点另设全局映射表。
        int offset=0;
        if(law.byCapture) {
            const Id root=supports.keys[j]-1;
            const auto first=std::lower_bound(chosen.begin(),chosen.end(),root);
            if(first>where || *first!=root) {valid=false;continue;}
            offset=int(where-first);
        }
        pending_.push_back({lastAssigned_+1+Id(where-chosen.begin()),x,v,*at,a,offset});
        const double before=carrier_.density(a),after=carrier_.carrierDensity(0.,a);
        for(int d=0;d<3;++d) {
            const double add=-rho*a*v[d];
            t.momentum[d]+=add;
            t.momentumL1+=std::abs(after*v[d]-before*v[d]-add);
        }
        const double energy=.5*rho*a*speed2(v);
        t.kinetic-=energy;
        t.pointKinetic+=energy;
        t.gas[c]=-a;
        alpha[c]=0.;
    }
    require(valid,"3D gas capture needs exact canonical centre weights and positive finite representative mass");
    std::sort(pending_.begin(),pending_.end(),[](const Record& a,const Record& b){return a.id<b.id;});
    volume_->rebuild(pending_);
    for(int c:grid_.owned) {
        if(alpha[c]!=0. && beta[c]!=0.)valid=false;
        if(t.gas[c]<0.) {
            t.gasL1+=std::abs(t.gas[c]+beta[c]);
            valid=valid && beta[c]==-t.gas[c];
        }
    }
    require(valid,"3D cellQuadrature needs particleExclusion and exact captured gas at the original cell");
}

void SpatialParticles::publishExchange() {
    if(!runtime_.distributed())return;
    auto view=State::workspaceView("space.gasTransfer",block_,mesh_,transfer_->gas,1,State::ExchangeKind::BoxState);
    view.boxDepth=1;
    runtime_.synchronizeTransient({view});
}
} // namespace SF::SolverAlgorithm
