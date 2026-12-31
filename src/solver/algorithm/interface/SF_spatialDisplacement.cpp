/// @file SF_spatialDisplacement.cpp
/// @brief 以三维点的同一格心基函数求体积、端点体积速度和逐轴扫量，按规范格归并后发布规范面。
#include "SF_spatialDisplacement.h"
#include "core/field/SF_field.h"
#include "core/state/SF_distributedField.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include "methods/math/discrete/SF_quadraticSpline.h"
#include "methods/math/discrete/SF_linearHat.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>

namespace SF::SolverAlgorithm {
namespace {
using Vec=SpatialSampling::Vec;
using Index=SpatialSampling::Index;
using Stencil=SpatialSampling::Stencil;
using Array=SpatialSampling::Array;

// ID 与坐标在宿主上配对后，只需保存相对旧宿主的一维坐标。接收块重新定位，槽号不跨块传递。
struct Path {
    std::int64_t id;
    double amount,endAmount; ///< 两父各自按旧量扫掠。最终格、面只沉积存活者的新量。
    Vec velocity;
    int host;
    Index shift;
    Vec begin,end;
};

enum Column {Before,AfterFirst,AfterSecond,After,Sweep,Rate=Sweep+3,Cover=Rate+3,Momentum=Cover+3,Count=Momentum+3};
struct Row {
    std::array<double,Count> high{},low{};
    void add(int i,double value) {
        const double sum=high[i]+value;
        low[i]+=Math::twoSumError(high[i],value,sum);
        high[i]=sum;
    }
    double operator[](int i) const {return high[i]+low[i];}
};

// 第一格、面和中间构形都按旧宿主的局部偏移表示。三轴混合位置只取两个端点已有的坐标。
template<class Axis,class Emit>
void scatter(const Path& p,const Index& stride,int first,bool moving,bool derivativeOpening,bool cellMoments,const Emit& emit) {
    using Position=std::array<Axis,3>;
    constexpr bool spline=std::is_same_v<Axis,Math::QuadraticSpline>;
    constexpr int width=spline?3:2;
    // locate 中 f>=1/2 才会存 f-1，此时相减精确。用同一偏移恢复 f，避免由物理坐标重复判侧。
    const auto axis=[](int shift,double offset) {
        const int right=offset<0.;
        return Axis(shift-right,offset+right);
    };
    const Position end{axis(p.shift[0],p.end[0]),axis(p.shift[1],p.end[1]),axis(p.shift[2],p.end[2])};
    const auto occupy=[&](const Position& at,int column) {
        const int base=p.host+at[0].first+at[1].first*stride[1]+at[2].first*stride[2];
        for(int k=0;k<width;++k)for(int j=0;j<width;++j)for(int i=0;i<width;++i) {
            const double x=at[0].weights[i],y=at[1].weights[j],z=at[2].weights[k];
            if(x==0. || y==0. || z==0.)continue;
            const int c=base+i+j*stride[1]+k*stride[2];
            const double occupied=(column==After?p.endAmount:p.amount)*(x*y*z);
            emit(c,column,occupied);
            if(column==After)for(int d=0;d<3;++d)if(p.velocity[d]!=0.)
                emit(c,Momentum+d,occupied*p.velocity[d]);
        }
    };
    const auto face=[&](const Position& at,int d,int lower,int column,double weight) {
        const int u=(d+1)%3,v=(d+2)%3;
        const int base=p.host+lower*stride[d]+at[u].first*stride[u]+at[v].first*stride[v];
        for(int j=0;j<width;++j)for(int i=0;i<width;++i) {
            const double x=at[u].weights[i],y=at[v].weights[j];
            if(x==0. || y==0.)continue;
            emit(base+i*stride[u]+j*stride[v],column+d,(column==Sweep?p.amount:p.endAmount)*(x*y)*weight);
        }
    };
    if(moving) {
        Position at{axis(0,p.begin[0]),axis(0,p.begin[1]),axis(0,p.begin[2])};
        occupy(at,Before);
        for(int i=0;i<3;++i) {
            const int d=(first+i)%3;
            const int last=std::max(at[d].first,end[d].first)+width-1;
            for(int f=std::min(at[d].first,end[d].first);f<last;++f) {
                const double amount=at[d].swept(end[d],f);
                if(amount!=0.)face(at,d,f,Sweep,amount);
            }
            at[d]=end[d];
            if(i<2)occupy(at,AfterFirst+i);
        }
    }
    if(p.endAmount==0.)return; // 本父记录已将全部扫量交至质心，端点由另一条记录唯一持有。
    occupy(end,After);
    if(cellMoments)return; // 端点体积速度从上面的格心动量列插值，不另行生成跨面导数。
    for(int d=0;d<3;++d) {
        const double v=p.velocity[d];
        if constexpr(spline) {
            // 即使此刻静止，端点样条的累积导数也会占用面。
            for(int j=0;j<2;++j) {
                const double w=end[d].derivatives[j];
                if(w==0.)continue;
                face(end,d,end[d].first+j,Cover,w);
                if(v!=0.)face(end,d,end[d].first+j,Rate,w*v);
            }
        } else if(derivativeOpening || v!=0.) {
            end[d].derivative(v,[&](int f,double w) {
                if(derivativeOpening)face(end,d,f,Cover,w);
                if(v!=0.)face(end,d,f,Rate,w*v);
            });
        }
    }
}

enum Failure {Ok,Route,Layout,Record,Host,Span,Support,Range,Receiver,Duplicate,Sum,Recount,Capacity,Boundary,Balance};
struct Check {
    Failure issue=Ok;
    std::int64_t key=-1;
    void fail(Failure code,std::int64_t id) {
        if(issue==Ok) {issue=code;key=id;}
    }
    // 无异地贡献时所有块一起省掉路由。仅错误路径再归约整数 ID 或格号，不经 double 编码。
    bool synchronize(FDM::IExecutionRuntime& runtime,const char* stage,bool send=false) const {
        const auto local=issue==Ok && send?Route:issue;
        const auto all=runtime.distributed()?Failure(int(runtime.globalMaximum(double(local)))):local;
        if(all<=Route)return all==Route;
        const auto id=runtime.globalMinimum(issue==all?key:std::numeric_limits<std::int64_t>::max());
        constexpr const char* cause[]={"","","invalid volume, sweep axis, point count or workspace layout",
            "expected one positive finite volume per paired ID and finite endpoint velocities",
            "full endpoint support and a unique original host are required",
            "one axis exceeds the adjacent interpolation support",
            "a nonzero volume or flux needs active cells on its full stencil",
            "a nonzero contribution underflowed or is not finite",
            "routed record does not reach a contributing owner",
            "duplicate point ID on one deposition block","nonfinite sum",
            "old occupancy does not equal the accepted point inventory",
            "initial, intermediate or endpoint occupancy exceeds [0,maximumFraction]",
            "exterior point flux or coverage, or no remaining face opening",
            "a directional occupancy change and its two face sweeps do not balance"};
        const auto at=all==Layout?std::string{}:
            std::string(all>=Sum?" at global cell ":" at particle ID ")+std::to_string(id);
        throw std::runtime_error(std::string("3D particle displacement (")+stage+"): "+cause[all]+at);
    }
};
} // namespace

SpatialDisplacement::SpatialDisplacement(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
        const CartesianBox& grid,const SpatialSampling& sampling,const std::vector<Pressure::FaceProjection::Face>& faces,
        bool quadratic,FDM::ParticleInput::FaceOccupancy opening,double maximumFraction,bool keepStages)
    :mesh_(mesh),block_(block),n_(mesh.TotalSize()),runtime_(runtime),grid_(grid),sampling_(sampling),
     faces_(faces),quadratic_(quadratic),derivativeOpening_(opening==FDM::ParticleInput::FaceOccupancy::CumulativeDerivative),
     cellMoments_(opening==FDM::ParticleInput::FaceOccupancy::CellMoments),maximum_(maximumFraction) {
    const bool valid=(!quadratic_ || derivativeOpening_ || cellMoments_) && maximum_>0. && maximum_<1. && mesh.NG()>=3 && n_>0 && n_<=std::numeric_limits<int>::max()/3;
    if(runtime_.globalMinimum(valid?1.:0.)<.5)
        throw std::invalid_argument("3D particle displacement needs cumulativeDerivative or cellMoments for splines, maximumFraction in (0,1), three layers and representable face slots");
    old.resize(n_);
    next.resize(n_);
    sweep.resize(3*n_);
    rate.resize(3*n_);
    momentum.resize(3*n_);
    if(derivativeOpening_)faceFraction.resize(3*n_);
    if(keepStages)middle.resize(grid_.owned.size());
}

void SpatialDisplacement::initialize(const std::vector<SpatialRecord>& current) {
    deposit(current,nullptr,0,old);
}
void SpatialDisplacement::move(const std::vector<SpatialRecord>& current,const std::vector<SpatialRecord>& pending,int first,bool merged) {
    deposit(current,&pending,first,next,merged);
}
void SpatialDisplacement::rebuild(const std::vector<SpatialRecord>& pending) {
    deposit(pending,nullptr,0,next);
}

void SpatialDisplacement::deposit(const std::vector<SpatialRecord>& source,const std::vector<SpatialRecord>* pending,
                                  int first,Array& endpoint,bool merged) {
    const bool moving=pending!=nullptr;
    firstAxis=-1;
    const char* stage=moving?"movement":&endpoint==&old?"initial":"rebuild";
    Check status;
    const std::size_t n=n_;
    if(first<0 || first>=3 || (moving && pending->size()!=source.size()) || old.size()!=n || next.size()!=n ||
       momentum.size()!=3*n || sweep.size()!=3*n || rate.size()!=3*n || faceFraction.size()!=(derivativeOpening_?3*n:0) ||
       (!middle.empty() && middle.size()!=grid_.owned.size()))
        status.fail(Layout,-1);

    std::vector<Path> paths;
    paths.reserve(source.size());
    const auto finite=[](const Vec& v){return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);};
    const auto locate=[&](std::int64_t id,double amount,double endAmount,const Vec& x0,const Vec& x1,const Vec& v,
                          const Stencil* accepted) {
        if(id<0 || !(amount>0. && std::isfinite(amount) && endAmount>=0. && std::isfinite(endAmount)) || !finite(v)) {status.fail(Record,id);return;}
        const auto a=sampling_.locate(x0),b=moving?sampling_.locate(x1):a;
        if(!a || !b || (accepted && (a->owner!=block_ || accepted->owner!=block_ || accepted->host!=a->host ||
           accepted->index!=a->index || accepted->offset!=a->offset)) || (!accepted && a->owner==block_)) {
            status.fail(Host,id);return;
        }
        Index shift{};
        for(int d=0;d<3;++d) {
            shift[d]=b->index[d]-a->index[d];
            // 漂移受步长限制。黏结还有到质心的有限重排，按实际模板并集检查三层副本覆盖。
            const int lowerShift=shift[d]+int(a->offset[d]<0.)-int(b->offset[d]<0.);
            if(std::abs(shift[d])>1 || std::abs(lowerShift)>1) {status.fail(Span,id);return;}
            if(!cellMoments_ && !quadratic_ && b->offset[d]==0.) {
                // 插值可以在最外格心取内侧值。向外的排液导数仍然需要一个真实相邻格。
                const bool both=v[d]==0. && derivativeOpening_;
                if((b->index[d]==0 && (v[d]<0. || both)) ||
                   (b->index[d]==grid_.size[d]-1 && (v[d]>0. || both))) {
                    status.fail(Support,id);return;
                }
            }
        }
        paths.push_back({id,amount,endAmount,v,a->host,shift,a->offset,b->offset});
    };
    const auto visit=[&](const Path& p,const auto& emit) {
        if(quadratic_)scatter<Math::QuadraticSpline>(p,grid_.stride,first,moving,derivativeOpening_,cellMoments_,emit);
        else scatter<Math::LinearHat>(p,grid_.stride,first,moving,derivativeOpening_,cellMoments_,emit);
    };
    // 每个目标块只收一份全域坐标和不变体积，接收者仍按本块的真实格心持有关系装配。
    std::vector<int> destinations;
    std::vector<std::int64_t> ids;
    Array payload;
    for(std::size_t k=0;k<source.size() && status.issue==Ok;++k) {
        const auto& p=source[k];
        const auto& q=moving?(*pending)[k]:p;
        if(p.id!=q.id || (!merged && p.fraction!=q.fraction) || !finite(p.v) ||
           (q.fraction==0.)!=(q.units==0)) {status.fail(Record,p.id);break;}
        locate(p.id,p.fraction,q.fraction,p.x,q.x,q.v,&p.at);
        if(status.issue!=Ok || !runtime_.distributed())continue;
        const auto start=destinations.size();
        visit(paths.back(),[&](int c,int,double) {
            const int owner=sampling_.owner(c);
            if(owner<0) {status.fail(Support,p.id);return;}
            if(owner==block_ || std::find(destinations.begin()+start,destinations.end(),owner)!=destinations.end())return;
            destinations.push_back(owner);
            ids.push_back(p.id);
            payload.push_back(p.fraction);
            if(merged)payload.push_back(q.fraction);
            if(moving)payload.insert(payload.end(),p.x.begin(),p.x.end());
            payload.insert(payload.end(),q.x.begin(),q.x.end());
            payload.insert(payload.end(),q.v.begin(),q.v.end());
        });
    }
    if(status.synchronize(runtime_,stage,!ids.empty())) {
        const int width=moving?10+int(merged):7;
        runtime_.routeEntities(destinations,width,ids,payload);
        if(payload.size()!=width*ids.size())status.fail(Layout,-1);
        const auto vectorAt=[](const double* q){return Vec{q[0],q[1],q[2]};};
        for(std::size_t k=0;k<ids.size() && status.issue==Ok;++k) {
            const auto* row=payload.data()+width*k;
            const auto* end=row+width-6;
            locate(ids[k],row[0],row[int(merged)],vectorAt(row+1+int(merged)),vectorAt(end),vectorAt(end+3),nullptr);
        }
    }
    // 本地与远端按相同 ID 顺序归并。哈希表只寻找被触及的格，不决定浮点求和顺序。
    std::sort(paths.begin(),paths.end(),[](const Path& a,const Path& b){return a.id<b.id;});
    std::unordered_map<int,Row> rows;
    std::int64_t previous=-1;
    for(const auto& p:paths) {
        if(p.id==previous) {status.fail(Duplicate,p.id);break;}
        previous=p.id;
        bool reached=false;
        visit(p,[&](int c,int column,double value) {
            const int owner=sampling_.owner(c);
            if(owner<0 || (column>=Sweep && column<Momentum && sampling_.owner(c+grid_.stride[(column-Sweep)%3])<0)) {
                status.fail(Support,p.id);return;
            }
            if(value==0. || !std::isfinite(value)) {status.fail(Range,p.id);return;}
            if(owner!=block_)return;
            rows[c].add(column,value);
            reached=true;
        });
        if(!reached)status.fail(Receiver,p.id);
    }
    const Row empty{};
    const auto rowAt=[&](int c)->const Row& {
        const auto i=rows.find(c);
        return i==rows.end()?empty:i->second;
    };
    // 无支撑处是空和。重建端点时保留实际扫量，接受前绝不覆盖旧占位。
    for(auto* a:{&endpoint,&rate,&faceFraction,&momentum})std::fill(a->begin(),a->end(),0.);
    if(moving)std::fill(sweep.begin(),sweep.end(),0.);
    for(int c:grid_.owned) {
        const auto& row=rowAt(c);
        for(int i=Before;i<Count;++i)if(!std::isfinite(row[i]))status.fail(Sum,sampling_.natural(c));
        if(moving && old[c]!=row[Before])status.fail(Recount,sampling_.natural(c));
        for(int i=Before;i<=After;++i)if(!(row[i]>=0. && row[i]<=maximum_))status.fail(Capacity,sampling_.natural(c));
        endpoint[c]=row[After];
        for(int d=0;d<3;++d) {
            const int f=d*n_+c;
            if(moving)sweep[f]=row[Sweep+d];
            rate[f]=row[Rate+d];
            if(derivativeOpening_)faceFraction[f]=row[Cover+d];
            momentum[f]=row[Momentum+d];
        }
    }
    status.synchronize(runtime_,stage);

    // 正向面先随低端格行送到一层含角副本（包括共享实格），再由规范面持有者发布。
    using Kind=State::ExchangeKind;
    std::vector<State::DistributedFieldView> views;
    if(runtime_.distributed()) {
        const auto cell=[&](const char* name,Array& field,int count) {
            auto view=State::workspaceView(name,block_,mesh_,field,count,Kind::BoxState);
            view.boxDepth=1;
            views.push_back(std::move(view));
        };
        cell("space.particle.endpoint",endpoint,1);
        cell("space.particle.momentum",momentum,3);
        if(!cellMoments_)cell("space.particle.rateRows",rate,3);
        if(moving)cell("space.particle.sweepRows",sweep,3);
        if(derivativeOpening_)cell("space.particle.coverRows",faceFraction,3);
        runtime_.synchronizeTransient(views);
    }
    for(const auto& f:faces_) {
        // 等格宽的两端作算术平均，和 opening() 中 β 的权重一致。物理外面保留无点穿越条件。
        if(cellMoments_ && !f.exterior) {
            const int d=f.axis*n_;
            rate[f.slot]=.5*(momentum[d+f.lower]+momentum[d+f.upper]);
            if(!std::isfinite(rate[f.slot]))status.fail(Sum,sampling_.natural(f.lower));
        }
        const double cover=derivativeOpening_?faceFraction[f.slot]:0.;
        if(!(cover>=0. && cover<1.) || (f.exterior && (cover!=0. || rate[f.slot]!=0. || (moving && sweep[f.slot]!=0.))))
            status.fail(Boundary,sampling_.natural(f.exterior?f.interior():f.lower));
    }
    if(runtime_.distributed()) {
        views.clear();
        const auto face=[&](const char* name,Array& field,Kind kind) {
            views.push_back(State::workspaceView(name,block_,mesh_,field,3,kind,State::FieldLocation::Face));
        };
        face("space.particle.rate",rate,Kind::CanonicalFaceFlux);
        if(moving)face("space.particle.sweep",sweep,Kind::CanonicalFaceFlux);
        if(derivativeOpening_)face("space.particle.cover",faceFraction,Kind::CanonicalFaceCoefficient);
        runtime_.synchronizeTransient(views);
    }
    // 验收下游实际读取的面，不用守恒残差修补任何一个格或面。
    std::size_t rowId=0;
    if(moving)for(int c:grid_.owned) {
        const auto& row=rowAt(c);
        const double beta[]={old[c],row[AfterFirst],row[AfterSecond],endpoint[c]};
        // 后续热给体由持有格计算。保留真实沉积，避免在极小余量上由面差反算构形。
        if(!middle.empty())middle[rowId++]={beta[1],beta[2]};
        for(int k=0;k<3;++k) {
            const int d=(first+k)%3,hi=d*n_+c,lo=hi-grid_.stride[d];
            const double out=sweep[hi],in=sweep[lo];
            const double scale=beta[k]+beta[k+1]+std::abs(out)+std::abs(in);
            const double roundoff=64.*(std::numeric_limits<double>::epsilon()*scale+
                                       std::numeric_limits<double>::denorm_min());
            if(!(std::abs((beta[k+1]-beta[k])+(out-in))<=roundoff))status.fail(Balance,sampling_.natural(c));
        }
    }
    status.synchronize(runtime_,stage);
    if(moving && !middle.empty())firstAxis=first;
}

} // namespace SF::SolverAlgorithm
