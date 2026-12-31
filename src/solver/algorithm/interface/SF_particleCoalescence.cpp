/// @file SF_particleCoalescence.cpp
/// @brief 旧宿主按同步弦或冻结轨迹首次入射判定二体完全黏结。只读副本不排液，父记录各扫向共同质心。
#include "SF_planarParticles.h"
#include "SF_spatialParticles.h"
#include "core/interfaces/SF_executionRuntime.h"
#include "core/interfaces/SF_log.h"
#include "methods/math/geometry/SF_segmentApproach.h"
#include "methods/math/geometry/SF_relaxedEntry.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>

namespace SF::SolverAlgorithm {
namespace {
using Id=std::int64_t;
using Array=std::vector<double>;
using Input=FDM::ParticleInput;
template<std::size_t D> using Cell=std::array<Id,D>;

// 直径都不超过 h，两条自由轨迹各走不超过 h/4。旧宿主沿任意轴最多差两格。
template<std::size_t D,class Visit>
void neighbours(const Cell<D>& at,const Visit& visit) {
    constexpr int depth=D==3?2:0;
    for(int z=-depth;z<=depth;++z)for(int y=-2;y<=2;++y)for(int x=-2;x<=2;++x) {
        Cell<D> other{at[0]+x,at[1]+y};
        if constexpr(D==3)other[2]=at[2]+z;
        visit(other,x,y,z);
    }
}

template<std::size_t D>
struct Sample {
    enum {Source,Number,Parent,Owner,Units,Start,End=Start+D,Speed=End+D,Closest=Speed+D,Gap,
          Centre,Velocity=Centre+D,Loss=Velocity+D,Root,Columns};
};

template<std::size_t D>
bool startContacts(ParticleContacts<D>& events,bool proposing,double dt,bool first,std::size_t count) {
    if(proposing) {
        events.times.clear();
        events.entry=std::numeric_limits<double>::max();
    } else {
        events.count=0;
        events.ids.clear();
        events.samples.clear();
        if(first) {
            if(dt<events.entry)return false; // 终点、输出等截断区间，下一步从新步首重新隔离。
            if(dt!=events.entry)throw std::runtime_error("The physical step crossed a frozen entry time");
        }
    }
    return count>=2;
}

// 不同网格只提供旧宿主下标、邻区持有者和冻结漂移系数。配对、物理约束、冲突拒绝和路由共用。
// 只允许旧宿主写 pending，先对不可变试算集合完成全部检查，然后在下一操作消费候选。
template<std::size_t D,class Records,class Home,class Owner,class Frozen>
void assembleContacts(ParticleContacts<D>& events,const Input& input,FDM::IExecutionRuntime& runtime,
                      int block,double h,double baseMass,std::size_t population,const Records& current,Records& pending,
                      std::size_t rates,double duration,bool proposing,const Home& home,const Owner& owner,const Frozen& frozen) {
    using Vec=std::array<double,D>;
    struct Trial {
        Id id;
        int owner,units;
        Vec start,end,speed;
        Vec jump{}; ///< 选步时为终端速度减旧速。正式候选的 speed 读实际加速结果。
        double tau=0.;
    };
    const bool first=input.binarySticking==Input::Detection::FrozenEntry;
    if(!startContacts(events,proposing,duration,first,population))return;
    std::map<Cell<D>,std::vector<Trial>> bins;
    std::map<Id,std::size_t> owned;
    std::vector<std::size_t> slot;
    slot.reserve(current.size());
    std::vector<int> destinations;
    std::vector<Id> ids;
    Array payload;
    const auto append=[](Array& to,const Vec& v){to.insert(to.end(),v.begin(),v.end());};
    const auto load=[](const double* r){Vec v;std::copy_n(r,D,v.begin());return v;};
    const auto finite=[](const Vec& a){return std::all_of(a.begin(),a.end(),[](double x){return std::isfinite(x);});};
    const auto diameter=[&](int n){return aggregateDiameter(input.sphere->diameter,n);};
    bool valid=(proposing?rates:pending.size())==current.size();
    for(std::size_t k=0;valid && k<current.size();++k) {
        const auto& p=current[k];
        const auto& q=proposing?p:pending[k];
        Trial t{p.id,block,p.units,p.x,q.x,q.v};
        if(proposing)frozen(k,t.tau,t.jump);
        const auto at=home(p.at);
        const double travel=Math::Approach::length(Math::Approach::difference(t.end,t.start));
        double scale=h;
        for(double x:t.start)scale=std::max(scale,std::abs(x));
        // 留一次坐标写回的舍入空间。实际碰撞判据绝不扩大半径。
        if(!finite(t.start) || !finite(t.end) || !finite(t.speed) || t.units<=0 || t.id!=q.id ||
           (proposing && (!finite(t.jump) || !std::isfinite(t.tau) || t.tau<=0.)) ||
           travel>.25*h+4.*std::numeric_limits<double>::epsilon()*scale || travel>=.5*h ||
           !owned.emplace(t.id,k).second) {valid=false;break;}
        auto& bin=bins[at];
        slot.push_back(bin.size());bin.push_back(t);
        if(!runtime.distributed())continue;
        std::set<int> blocks;
        neighbours(at,[&](const auto&,int x,int y,int z) {
            const int destination=owner(p.at,x,y,z);
            if(destination<0)valid=false;
            else if(destination!=block)blocks.insert(destination);
        });
        constexpr Id exact=Id{1}<<53;
        for(auto index:at)if(index<0 || index>=exact)valid=false;
        for(int target:blocks) {
            destinations.push_back(target);ids.push_back(t.id);
            for(auto index:at)payload.push_back(double(index));
            payload.insert(payload.end(),{double(t.owner),double(t.units)});
            append(payload,t.start);append(payload,proposing?t.jump:t.end);append(payload,t.speed);
            if(proposing)payload.push_back(t.tau);
        }
    }
    const auto status=[&](bool ok) {
        const double code=ok?(ids.empty()?0.:1.):2.;
        return runtime.distributed()?runtime.globalMaximum(code):code;
    };
    const double ready=status(valid);
    if(ready==2.)throw std::runtime_error("Particle contact requires finite motion data, trials within h/4 and complete two-cell host ownership");
    if(ready==1.) {
        const int width=4*D+2+int(proposing);
        runtime.routeEntities(destinations,width,ids,payload);
        for(std::size_t k=0;k<ids.size();++k) {
            const double* r=payload.data()+width*k;
            Cell<D> at;
            for(std::size_t d=0;d<D;++d)at[d]=Id(r[d]);
            Trial t{ids[k],int(r[D]),int(r[D+1]),load(r+D+2),load(r+2*D+2),load(r+3*D+2)};
            if(proposing) {t.jump=t.end;t.end=t.start;t.tau=r[width-1];}
            bins[at].push_back(t);
        }
    }
    destinations.clear();ids.clear();payload.clear();
    std::vector<unsigned char> matched(current.size());
    const auto assign=[&](Id id,const Vec& x,const Vec& v,int units) {
        const auto it=owned.find(id);
        if(it==owned.end() || matched[it->second]) {valid=false;return;}
        const auto k=it->second;
        matched[k]=1;
        auto& p=pending[k];
        p.x=x;p.v=v;p.units=units;
    };
    bool admissible=true;
    for(std::size_t k=0;k<current.size();++k) {
        const auto at=home(current[k].at);
        const auto& a=bins.at(at)[slot[k]];
        neighbours(at,[&](const auto& cell,int,int,int) {
            const auto bin=bins.find(cell);
            if(bin==bins.end())return;
            for(const auto& b:bin->second) {
                if(a.id>=b.id)continue; // 每对只由小 ID 旧持有者解一次约束。
                const double separation=.5*(diameter(a.units)+diameter(b.units));
                if(proposing) {
                    // 到最早接触为止冻结两条旧态轨迹。此处分离事件与物理区间的最终选择。
                    if(Math::Approach::length(Math::Approach::difference(a.start,b.start))>separation+h)continue;
                    try {
                        const auto hit=Math::relaxedEntry<D>({a.start,a.speed,a.jump,a.tau},
                            {b.start,b.speed,b.jump,b.tau},separation,duration);
                        if(hit) {
                            // 候选端点和正式漂移使用同一个平均速度与写回精度，避免用时间容差决定同时性。
                            const auto position=[&](const Trial& path) {
                                const auto q=Math::linearRelaxation(*hit/path.tau);
                                Vec x=path.start;
                                for(std::size_t d=0;d<D;++d) {
                                    const double mean=path.speed[d]+q.complement*path.jump[d];
                                    x[d]+=*hit*mean;
                                }
                                return x;
                            };
                            events.times.emplace(std::make_pair(a.id,b.id),typename ParticleContacts<D>::Entry{*hit,position(a),position(b)});
                            events.entry=std::min(events.entry,*hit);
                        }
                    } catch(const std::invalid_argument&) {admissible=false;}
                      catch(const std::range_error&) {admissible=false;}
                    continue;
                }
                double fraction=1.,gap,root=duration;
                if(first) {
                    const auto hit=events.times.find({a.id,b.id});
                    if(hit==events.times.end())continue;
                    gap=Math::Approach::length(Math::Approach::difference(a.end,b.end))-separation;
                    // 两条独立轨迹都已到达各自入射时可存储的同一位置，才可把尚有正舍入间隙的另一对视作同时。
                    // 根必须已在本次稳定区间中隔离。不能按 dt 下限或放宽球半径合并后来才到的对象。
                    root=hit->second.time;
                    if(root>duration && gap>0. && (a.end!=hit->second.left || b.end!=hit->second.right))continue;
                    double scale=h;
                    for(std::size_t d=0;d<D;++d)scale=scale+std::abs(a.end[d])+std::abs(b.end[d]);
                    if(std::abs(gap)>16.*std::numeric_limits<double>::epsilon()*scale) {admissible=false;continue;}
                } else {
                    const auto near=Math::segmentApproach(Math::Approach::difference(a.start,b.start),
                                                           Math::Approach::difference(a.end,b.end));
                    gap=near.distance-separation;
                    if(gap>0.)continue;
                    fraction=near.fraction;
                }
                if(!std::isfinite(gap)) {admissible=false;continue;}
                const Id n=Id(a.units)+b.units;
                if(n>Id(input.initial.size()) || diameter(int(n))>h) {admissible=false;continue;}
                Vec centre,speed;
                double slip2=0.;
                for(std::size_t d=0;d<D;++d) {
                    centre[d]=(a.units*a.end[d]+b.units*b.end[d])/double(n);
                    speed[d]=(a.units*a.speed[d]+b.units*b.speed[d])/double(n);
                    const double slip=a.speed[d]-b.speed[d];
                    slip2+=slip*slip;
                }
                const double loss=.5*baseMass*(double(a.units)*b.units/double(n))*slip2;
                if(!finite(centre) || !finite(speed) || !std::isfinite(loss)) {admissible=false;continue;}
                assign(a.id,centre,speed,int(n));
                if(b.owner==block)assign(b.id,centre,speed,0);
                else {
                    destinations.push_back(b.owner);ids.push_back(b.id);
                    append(payload,centre);append(payload,speed);
                }
                const double index=double(events.ids.size()/2);
                const auto log=[&](const Trial& t,int parent) {
                    events.ids.push_back(t.id);
                    auto& r=events.samples;
                    r.insert(r.end(),{double(block),index,double(parent),double(t.owner),double(t.units)});
                    append(r,t.start);append(r,t.end);append(r,t.speed);
                    r.insert(r.end(),{fraction,gap});
                    append(r,centre);append(r,speed);
                    r.insert(r.end(),{loss,root});
                };
                log(a,0);log(b,1);
            }
        });
    }
    if(proposing) {
        // 有一个不可分辨的入射区间就不能宣布全域最早事件。负码随同一次最小值归约传递。
        events.entry=runtime.globalMinimum(admissible?events.entry:-1.);
        if(!(events.entry>0.))
            throw std::runtime_error("frozenEntry requires strictly separated initial spheres and a resolvable first inward root for every candidate pair");
        return;
    }
    const double answered=status(admissible);
    if(answered==2.)throw std::runtime_error("binarySticking requires finite collision data, matching frozen entry endpoints and merged diameter <= h");
    if(answered==1.) {
        runtime.routeEntities(destinations,2*D,ids,payload);
        for(std::size_t k=0;k<ids.size();++k) {
            const double* r=payload.data()+2*D*k;
            assign(ids[k],load(r),load(r+D),0);
        }
    }
    // 整数总数小于 int 上限。将冲突、参与记录和事件数在一次聚合中核对。
    Array totals{valid?0.:1.,double(std::count(matched.begin(),matched.end(),1)),double(events.ids.size()/2)};
    if(runtime.distributed())runtime.globalSum(totals);
    if(totals[0] || totals[1]!=2.*totals[2] || totals[1]>double(population) || (first && !totals[2]))
        throw std::runtime_error("binarySticking requires disjoint contacts with two unique old hosts per pair; multiple contact or lost parent");
    events.count=std::size_t(totals[2]);
}

template<std::size_t D>
void reportContacts(const ParticleContacts<D>& events,FDM::IExecutionRuntime& runtime,
                    bool first,double baseMass,double seedDiameter,Id step,double time) {
    using S=Sample<D>;
    auto ids=events.ids;
    auto data=events.samples;
    runtime.routeEntities(std::vector<int>(ids.size(),-1),S::Columns,ids,data);
    // 消息顺序不参与身份。两条记录以本次事件的 (旧块, 块内序号) 配对，再按存活 ID 排列。
    using Rows=std::array<std::size_t,2>;
    std::map<std::pair<Id,Id>,Rows> pairs;
    std::map<Id,Rows> order;
    const auto row=[&](std::size_t i){return data.data()+S::Columns*i;};
    bool valid=true;
    if(SF::logFromThisProcess()) {
        valid=ids.size()==2*events.count;
        std::set<Id> seen;
        for(std::size_t k=0;k<ids.size();++k) {
            const auto* r=row(k);
            auto& pair=pairs[{Id(r[S::Source]),Id(r[S::Number])}];
            const int side=int(r[S::Parent]);
            if((side!=0 && side!=1) || pair[side] || !seen.insert(ids[k]).second) {valid=false;break;}
            pair[side]=k+1;
        }
        for(const auto& entry:pairs) {
            const auto& pair=entry.second;
            if(!pair[0] || !pair[1] || ids[pair[0]-1]>=ids[pair[1]-1]) {valid=false;break;}
            order.emplace(ids[pair[0]-1],Rows{pair[0]-1,pair[1]-1});
        }
    }
    if(runtime.globalMinimum(valid?1.:0.)<.5)
        throw std::runtime_error("Missing or duplicate parent in accepted particle coalescence events");
    if(!SF::logFromThisProcess())return;
    for(const auto& entry:order) {
        const auto i=entry.second[0],j=entry.second[1];
        const auto *a=row(i),*b=row(j);
        const int units=int(a[S::Units]+b[S::Units]);
        std::ostringstream s;
        s<<std::setprecision(std::numeric_limits<double>::max_digits10)
         <<"step="<<step<<" time="<<time<<" left="<<ids[i]<<" right="<<ids[j];
        const auto vector=[&](const double* r,std::size_t offset,const char* prefix,const char* suffix) {
            for(std::size_t d=0;d<D;++d)s<<" "<<prefix<<"xyz"[d]<<suffix<<"="<<r[offset+d];
        };
        const auto parent=[&](const double* r,char side) {
            s<<" owner"<<side<<"="<<int(r[S::Owner])<<" units"<<side<<"="<<int(r[S::Units]);
            const char begin[]={'0',side,0},end[]={'1',side,0},label[]={side,0};
            vector(r,S::Start,"",begin);vector(r,S::End,"",end);vector(r,S::Speed,"v",label);
        };
        parent(a,'A');parent(b,'B');
        s<<(first?" entry=":" closest=")<<a[S::Closest]<<" gap="<<a[S::Gap];
        vector(a,S::Centre,"","");vector(a,S::Velocity,"v","");
        s<<" units="<<units<<" diameter="<<aggregateDiameter(seedDiameter,units)
         <<" mass="<<baseMass*units<<" loss="<<a[S::Loss];
        if(first)s<<" rootDt="<<a[S::Root]<<" commonDt="<<events.entry;
        SF::broadcast(D==3?"ParticleMerge3D ":"ParticleMerge ",s.str());
    }
}
} // namespace

double PlanarParticles::contactLimit(double stable) {
    contactPairs(stable,true);
    return std::min(merges_->entry,stable);
}
void PlanarParticles::coalesce(double dt) {contactPairs(dt,false);}

void PlanarParticles::contactPairs(double duration,bool proposing) {
    assembleContacts(*merges_,input_,grid_.runtime,grid_.block,grid_.h,reaction_->lineMass,population_,
        current_,pending_,rates_.size(),duration,proposing,
        [](const Stencil& s){return Cell<2>{s.i,s.j};},
        [&](const Stencil& s,int x,int y,int) {
            const int c=s.host()+x*grid_.stride[0]+y*grid_.stride[1];
            return grid_.active(c)?int(owner_[c])-1:grid_.block;
        },
        [&](std::size_t k,double& tau,Pair& jump) {
            const auto& r=rates_[k];
            tau=r.tau;
            for(int d=0;d<2;++d)jump[d]=tau*(r.drag[d]+r.reduced*grid_.model.gravity[d]);
        });
}

void PlanarParticles::publishMerges(int step,double time) const {
    reportContacts(*merges_,grid_.runtime,limitsByContact(),reaction_->lineMass,input_.sphere->diameter,step,time);
}

double SpatialParticles::contactLimit(double stable) {
    contactPairs(stable,true);
    return std::min(merges_->entry,stable);
}
void SpatialParticles::coalesce(double dt) {contactPairs(dt,false);}

void SpatialParticles::contactPairs(double duration,bool proposing) {
    using Stencil=SpatialSampling::Stencil;
    assembleContacts(*merges_,input_,runtime_,block_,grid_.width[0],drag_->mass,std::size_t(population_),
        current_,pending_,motion_.size(),duration,proposing,
        [](const Stencil& s){return Cell<3>{s.index[0],s.index[1],s.index[2]};},
        [&](const Stencil& s,int x,int y,int z) {
            // 物理边界外没有宿主。域内无副本则必须拒绝，不能当作空格跳过。
            const int delta[]={x,y,z};
            int c=s.host;
            for(int d=0;d<3;++d) {
                const Id t=Id(s.index[d])+delta[d];
                if(t<0 || t>=grid_.size[d])return block_;
                c+=delta[d]*grid_.stride[d];
            }
            return sampling_.owner(c);
        },
        [&](std::size_t k,double& tau,Vec& jump) {
            const auto& m=motion_[k];
            tau=m.tau;
            for(int d=0;d<3;++d)jump[d]=tau*(m.drag[d]+m.body[d]);
        });
}

void SpatialParticles::publishMerges(std::int64_t step,double time) const {
    reportContacts(*merges_,runtime_,limitsByContact(),drag_->mass,input_.sphere->diameter,step,time);
}

} // namespace SF::SolverAlgorithm
