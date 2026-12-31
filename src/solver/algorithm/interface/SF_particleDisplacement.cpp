/// @file SF_particleDisplacement.cpp
/// @brief 按线性或二次格心基函数沉积小球占位、分向扫掠量和端点体积速度。只读同一旧宿主上的两份记录。
#include "SF_planarParticles.h"
#include "methods/math/discrete/SF_linearHat.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>

namespace SF::SolverAlgorithm {
namespace {
/// @brief 一粒子给一规范格的全部贡献。两个正向面的量先按低端格寻址，面持有者在格 COPY 后读取。
// 占位导数用于面开度，与交回事件的动量不会同时传输，复用这两列。
enum Column {Old,Middle,Next,SweepX,SweepY,RateX,RateY,MomentumX,MomentumY,Kinetic,Count,CoverX=MomentumX};
struct Deposit {
    int cell;
    std::int64_t id;
    std::array<double,Count> value{};
};
}

void PlanarParticles::deposit(int first,DepositStage stage) {
    if(input_.quadratic())depositShape<Math::QuadraticSpline>(first,stage);
    else depositShape<Math::LinearHat>(first,stage);
}

template<class AxisPosition>
void PlanarParticles::depositShape(int first,DepositStage stage) {
    using Position=std::array<AxisPosition,2>;
    constexpr bool spline=std::is_same_v<AxisPosition,Math::QuadraticSpline>;
    constexpr int support=spline?3:2;
    const bool release=stage==DepositStage::Released;
    const bool initial=stage==DepositStage::Initial;
    const bool motion=stage==DepositStage::Motion;
    const bool remap=!initial && !motion;
    const bool byCapture=release && input_.gasTransfer->byCapture;
    const bool coverageEnabled=input_.derivativeOpening();
    const bool cellMoments=input_.cellMoments();
    const int width=release?Count:coverageEnabled?Kinetic:MomentumX;
    const auto& source=remap?pending_:current_;
    auto& volume=*volume_;
    const auto& mesh=grid_.mesh;
    const int g=mesh.NG();
    const std::size_t n=grid_.total;
    const double base=(reaction_->lineMass/input_.sphere->density)/(grid_.h*grid_.h);
    bool valid=(first==0 || first==1) && (!motion || pending_.size()==current_.size())
        && base>0. && std::isfinite(base) && volume.maximum>0. && volume.maximum<1.;
    // 正常步沿用原来的两次全域状态判定。只有失败才额外归约整数身份，避免在 double 中舍入 ID。
    enum Failure {None=0,Route,InputState,InvalidRecord,Host,Outside,Range,Duplicate,Receiver,Sum,Recount,Capacity};
    Failure issue=valid?None:InputState;
    std::int64_t key=-1;
    const auto fail=[&](Failure reason,std::int64_t id) {
        if(valid) {issue=reason;key=id;valid=false;}
    };
    const auto check=[&](Failure local) {
        const auto status=grid_.runtime.distributed()?Failure(int(grid_.runtime.globalMaximum(double(local)))):local;
        if(status<=Route)return status;
        constexpr const char* causes[]={"","","invalid record count, sweep axis or base volume",
            "nonpositive or nonfinite mass, fraction, velocity or mismatched record",
            "endpoint needs all declared active interpolation centres",
            "nonzero occupancy or flux lacks an active cell owner",
            "nonzero deposit rounded to zero, overflowed or has an inexact routing coordinate",
            "duplicate contribution","routed contribution reached the wrong owner",
            "nonfinite assembled deposit","recount differs from the accepted or returned occupancy",
            "occupancy outside [0, maximumFraction]"};
        const auto identity=grid_.runtime.globalMinimum(issue==status?key:std::numeric_limits<std::int64_t>::max());
        const char* phase=initial?"initial":motion?"motion":release?"release":"capture";
        const auto at=status==InputState?std::string{}:
            std::string(status>=Sum?" at global cell ":" at particle ID ")+std::to_string(identity);
        throw std::runtime_error(std::string("Particle displacement (")+phase+"): "+causes[status]+at);
    };
    destinations_.clear();ids_.clear();payload_.clear();
    if(motion && !population_) {
        // 零个记录的 SUM 在所有规范格、规范面及其副本上都为零。
        // 先核验旧状态，再重建工作区。前次交回后 next 可能刚与非零的旧占位交换。
        if(!current_.empty() || !pending_.empty() || (merges_ && merges_->count))fail(InputState,-1);
        for(int c:grid_.owned)if(volume.old[c]!=0.)fail(Recount,grid_.globalCell(c));
        check(issue);
        for(auto* field:{&volume.middle,&volume.next,&volume.sweep,&volume.rate,&volume.faceFraction,&volume.cellRate})
            std::fill(field->begin(),field->end(),0.);
        return;
    }
    std::vector<Deposit> parcel,parts;
    const auto position=[&](const Stencil& s) {
        int i,j,k;mesh.getIJK(grid_.fieldCell(s.cells[0]),i,j,k);
        return Position{{{i,s.interpolation.x},{j,s.interpolation.y}}};
    };
    const auto active=[&](int i,int j) {
        if(i<0 || i>=mesh.MX() || j<0 || j>=mesh.MY())return false;
        const int c=grid_.cell(i,j);
        return grid_.active(c) && owner_[c]>=1.;
    };
    for(std::size_t k=0;valid && k<source.size();++k) {
        const auto& p=source[k];
        const double amount=representedFraction(p);
        if(!(amount>0. && std::isfinite(amount) && lineMass(p)>0. && std::isfinite(lineMass(p)))) {fail(InvalidRecord,p.id);break;}
        const auto& end=motion?pending_[k]:p;
        // 两个初级记录都保留自己的扫掠。质心处只由存活 ID 按总量生成一次端点占位和速度。
        const double endAmount=motion && merges_?representedFraction(end):amount;
        if(!(endAmount>=0. && std::isfinite(endAmount)) || (end.units!=0 && endAmount==0.)) {fail(InvalidRecord,p.id);break;}
        // 候选中的 at 尚是旧模板。端点必须按同一套全域面和格心定位。
        const auto at=motion?locate(end.x):std::optional<Stencil>(p.at);
        if(!at) {fail(Host,p.id);break;}
        if(p.id!=end.id || p.at.owner!=grid_.block ||
           !std::isfinite(end.v[0]) || !std::isfinite(end.v[1])) {fail(InvalidRecord,p.id);break;}
        const auto a=position(p.at),b=position(*at);
        parcel.clear();
        // 调用者只传入数学上非零的项。系数下溢为零也不能悄悄丢弃一份支撑。
        const auto add=[&](int i,int j,int column,double value) {
            if(!active(i,j)) {fail(Outside,p.id);return;}
            if(value==0. || !std::isfinite(value)) {fail(Range,p.id);return;}
            const int c=grid_.cell(i,j);
            auto it=std::find_if(parcel.begin(),parcel.end(),[&](const Deposit& e){return e.cell==c;});
            if(it==parcel.end()) {
                parcel.push_back({c,p.id,{}});
                it=parcel.end()-1;
            }
            if(it->value[column]!=0.)fail(Duplicate,p.id);
            it->value[column]=value;
        };
        const auto occupy=[&](const Position& x,int column,double value) {
            for(int j=0;j<support;++j)for(int i=0;i<support;++i) {
                const double u=x[0].weights[i],v=x[1].weights[j];
                if(u==0. || v==0.)continue;
                const int ix=x[0].first+i,iy=x[1].first+j;
                double amountPerCell=value;
                if(grid_.rectilinear()) {
                    if(!active(ix,iy)) {fail(Outside,p.id);return;}
                    const double ratio=grid_.weight(grid_.cell(ix,iy));
                    amountPerCell=transfer_ && !merges_?p.fraction*(p.referenceArea/ratio):value/ratio;
                }
                const double occupied=amountPerCell*(u*v);
                add(ix,iy,column,occupied);
                // 保留合并记录在终点的真实权重。首帧和交接重建用 Old 列，运动用 Next 列。
                if(cellMoments && !release && column==(motion?Next:Old))
                    for(int d=0;d<2;++d)if(end.v[d]!=0.)add(ix,iy,RateX+d,occupied*end.v[d]);
            }
        };
        occupy(a,Old,amount);
        if(release)for(auto& e:parcel) {
            // 交回不再计算运动的 Next 列。该列只传精确的 int 偏移，原始点号仍走整数通道。
            if(byCapture)e.value[Next]=double(p.groupOffset);
            const double mass=grid_.model.gas.rho*e.value[Old];
            e.value[MomentumX]=mass*p.v[0];e.value[MomentumY]=mass*p.v[1];
            e.value[Kinetic]=.5*mass*(p.v[0]*p.v[0]+p.v[1]*p.v[1]);
        }
        if(motion) {
            auto middle=a;
            middle[first]=b[first];
            occupy(middle,Middle,amount);
            if(endAmount>0.)occupy(b,Next,endAmount);
        }
        if(!release)for(int d=0;d<2;++d) {
            const int t=1-d;
            const auto face=[&](int low,const AxisPosition& cross,int column,double flux) {
                for(int side=0;side<support;++side) {
                    const double w=cross.weights[side];
                    if(w==0.)continue;
                    const int i=d?cross.first+side:low,j=d?low:cross.first+side;
                    if(!active(i+(d==0),j+(d==1))) {fail(Outside,p.id);return;}
                    double contribution=(column>=RateX?endAmount:amount)*w*flux;
                    // 累积帽函数的导数是 1/格心距。面积率再除以真实面长，才是投影使用的体积速度。
                    // 整段扫掠 J 始终按 h₀² 计量，无需这个导数。
                    if(grid_.rectilinear() && column>=RateX) {
                        if(!active(i,j)) {fail(Outside,p.id);return;}
                        const int l=grid_.cell(i,j),r=l+grid_.stride[d];
                        const double distance=d?grid_.y[r]-grid_.y[l]:grid_.x[r]-grid_.x[l];
                        contribution*=(grid_.h/distance)*(grid_.h/grid_.span(l,t));
                    }
                    add(i,j,column,contribution);
                }
            };
            if(motion) {
                // 同一条位移在两次分向更新中各用一次，横向基函数分别冻结在旧点和新点。
                const auto& cross=d==first?a[t]:b[t];
                for(int i=std::min(a[d].first,b[d].first);i<std::max(a[d].first,b[d].first)+support-1;++i) {
                    const double span=a[d].swept(b[d],i);
                    if(span!=0.)face(i,cross,SweepX+d,span);
                }
            }
            if(cellMoments)continue;
            const double speed=end.v[d];
            if constexpr(spline) {
                // 累积样条的导数给出同一时刻的面占位和点通量，静止记录也占据面。
                for(int k=0;k<2;++k) {
                    const double w=b[d].derivatives[k];
                    if(w==0. || endAmount==0.)continue;
                    face(b[d].first+k,b[t],CoverX+d,w);
                    if(speed!=0.)face(b[d].first+k,b[t],RateX+d,w*speed);
                }
            } else if(endAmount>0. && (coverageEnabled || speed!=0.)) {
                b[d].derivative(speed,[&](int low,double w) {
                    if(coverageEnabled)face(low,b[t],CoverX+d,w);
                    if(speed!=0.)face(low,b[t],RateX+d,w*speed);
                });
            }
        }
        for(const auto& e:parcel) {
            const int owner=int(owner_[e.cell]-1.);
            if(owner==grid_.block) {parts.push_back(e);continue;}
            int i,j,z;mesh.getIJK(grid_.fieldCell(e.cell),i,j,z);
            const auto x=grid_.offsetX+i-g,y=grid_.offsetY+j-g;
            constexpr auto limit=std::int64_t{1}<<53;
            if(x<0 || y<0 || x>=limit || y>=limit) {fail(Range,p.id);break;}
            destinations_.push_back(owner);
            ids_.push_back(e.id);
            payload_.insert(payload_.end(),{double(x),double(y)});
            payload_.insert(payload_.end(),e.value.begin(),e.value.begin()+width);
        }
    }

    // 无跨块项时免路由。任何块拒绝支撑时，全体在同一就绪点退出，空粒子块也参加判定。
    if(check(valid && !ids_.empty()?Route:issue)==Route) {
        const int columns=2+width;
        grid_.runtime.routeEntities(destinations_,columns,ids_,payload_);
        for(std::size_t k=0;k<ids_.size();++k) {
            const double* row=payload_.data()+columns*k;
            const double i=row[0]-grid_.offsetX+g,j=row[1]-grid_.offsetY+g;
            if(!(i>=g && i<g+mesh.NX() && j>=g && j<g+mesh.NY() && i==std::floor(i) && j==std::floor(j))) {
                fail(Receiver,ids_[k]);break;
            }
            const int c=grid_.cell(int(i),int(j));
            if(!grid_.active(c) || owner_[c]!=1.+grid_.block) {fail(Receiver,ids_[k]);break;}
            parts.push_back({c,ids_[k],{}});
            std::copy_n(row+2,width,parts.back().value.begin());
        }
    }
    std::sort(parts.begin(),parts.end(),[](const auto& a,const auto& b) {
        return std::tie(a.cell,a.id)<std::tie(b.cell,b.id);
    });
    if(initial)std::fill(volume.old.begin(),volume.old.end(),0.);
    // 端点交接不改写实际扫过的通量和分向中间占位。交还前先核对原有规范格的全部占位。
    if(!remap)for(auto* field:{&volume.middle,&volume.sweep})
        std::fill(field->begin(),field->end(),0.);
    if(!release)std::fill(volume.next.begin(),volume.next.end(),0.);
    std::fill(volume.rate.begin(),volume.rate.end(),0.);
    if(cellMoments)std::fill(volume.cellRate.begin(),volume.cellRate.end(),0.);
    if(coverageEnabled)std::fill(volume.faceFraction.begin(),volume.faceFraction.end(),0.);
    struct Partial {
        Math::CompensatedDot gas{0.},mx{0.},my{0.};
    };
    std::map<std::int64_t,Partial> sources;
    for(std::size_t k=0;k<parts.size();) {
        const int c=parts[k].cell;
        // 本地和远程项一起按粒子 ID 顺序补偿求和。反向面流可能在同一格相消。
        std::array<double,Count> sum{},error{};
        do {
            const auto& e=parts[k++];
            if(k<parts.size() && parts[k].cell==c && parts[k].id==e.id)fail(Duplicate,e.id);
            if(byCapture) {
                const double offset=e.value[Next];
                if(!(offset>=0. && offset<=std::numeric_limits<int>::max() && offset==std::floor(offset) &&
                     int(offset)<=e.id)) {fail(Receiver,e.id);continue;}
                auto& r=sources[e.id-std::int64_t(offset)];
                r.gas.addProduct(1.,e.value[Old]);
                r.mx.addProduct(1.,e.value[MomentumX]);
                r.my.addProduct(1.,e.value[MomentumY]);
            }
            for(int col=0;col<width;++col) {
                if(byCapture && col==Next)continue;
                const double u=sum[col],v=e.value[col],s=u+v;
                error[col]+=std::abs(u)>=std::abs(v)?(u-s)+v:(v-s)+u;
                sum[col]=s;
            }
        } while(k<parts.size() && parts[k].cell==c);
        for(int col=0;col<width;++col) {
            sum[col]+=error[col];
            if(!std::isfinite(sum[col]))fail(Sum,grid_.globalCell(c));
        }
        if(initial)volume.old[c]=sum[Old];
        else if(release) {
            for(const auto& [root,r]:sources)
                transfer_->portions.push_back({c,root,r.gas.value(),{r.mx.value(),r.my.value()}});
            sources.clear();
            transfer_->gas[c]=sum[Old];
            transfer_->momentum[c]=sum[MomentumX];transfer_->momentum[n+c]=sum[MomentumY];
            transfer_->kinetic[c]=sum[Kinetic];
        } else if(remap)volume.next[c]=sum[Old];
        else {
            // 二维未用的第三方向仅在此借作步首重算槽，核对后清空，不覆盖已提交的 old。
            volume.sweep[2*n+c]=sum[Old];
            volume.middle[c]=sum[Middle];
            volume.next[c]=sum[Next];
        }
        for(int d=0;d<2;++d) {
            if(motion)volume.sweep[d*n+c]=sum[SweepX+d];
            (cellMoments?volume.cellRate:volume.rate)[d*n+c]=sum[RateX+d];
            if(coverageEnabled && !release)volume.faceFraction[d*n+c]=sum[CoverX+d];
        }
    }
    const auto admissible=[&](double value){return value>=0. && value<=volume.maximum;};
    for(int c:grid_.owned) {
        if(!admissible(volume.old[c]) || !admissible(volume.middle[c]) || !admissible(volume.next[c]))fail(Capacity,grid_.globalCell(c));
        if(motion && volume.old[c]!=volume.sweep[2*n+c])fail(Recount,grid_.globalCell(c));
        if(release && transfer_->gas[c]!=0. && volume.next[c]!=transfer_->gas[c])fail(Recount,grid_.globalCell(c));
        volume.sweep[2*n+c]=0.;
    }
    check(issue);
    if(release) {
        // 按整块正占位支撑交还。仍有运动点时，调用方从剩余点重建端点占位和瞬时点通量。
        std::fill(volume.next.begin(),volume.next.end(),0.);
        return;
    }
    // 先 COPY 格心行。低端格和规范面可能由不同的块持有，两种对象的发布不能合并。
    const PlanarGrid::CellField endpoint=initial?PlanarGrid::CellField{"particle.old",volume.old}:
                                                PlanarGrid::CellField{"particle.next",volume.next};
    const PlanarGrid::CellField middle{"particle.middle",volume.middle},sweeps{"particle.sweepRows",volume.sweep,3},
                                rates=cellMoments?PlanarGrid::CellField{"particle.cellRate",volume.cellRate,2}:
                                                  PlanarGrid::CellField{"particle.rateRows",volume.rate,3};
    if(coverageEnabled) {
        const PlanarGrid::CellField coverage{"particle.faceOccupancyRows",volume.faceFraction,3};
        if(motion)grid_.copy({middle,endpoint,sweeps,rates,coverage},1);
        else grid_.copy({endpoint,rates,coverage},1);
    } else if(motion)grid_.copy({middle,endpoint,sweeps,rates},1);
    else grid_.copy({endpoint,rates},1);
    for(const auto& f:grid_.faces) {
        // cellFaceIndex 的布局恰好等于低端格的分量槽，原位交接。域外面没有粒子穿越。
        const auto row=f.axis*n+f.lower;
        const double sweep=volume.sweep[row];
        // M_c 已经除过本格真实面积。与开度采用同一距离权重，不能再乘 h₀²/(面长×中心距)。
        const double rate=cellMoments && !f.exterior?
            grid_.atFace(f.lower,f.upper,f.axis,volume.cellRate[row],volume.cellRate[f.axis*n+f.upper]):volume.rate[row];
        if(!std::isfinite(rate))valid=false;
        if(f.exterior && (sweep!=0. || rate!=0.))valid=false;
        if(coverageEnabled) {
            const double b=volume.faceFraction[row];
            if(!(b>=0. && b<1.) || (f.exterior && b!=0.))valid=false;
            volume.faceFraction[f.slot]=f.exterior?0.:b;
        }
        if(motion)volume.sweep[f.slot]=f.exterior?0.:sweep;
        volume.rate[f.slot]=f.exterior?0.:rate;
    }
    const PlanarGrid::FaceField j{"particle.rate",volume.rate},integral{"particle.sweep",volume.sweep};
    if(coverageEnabled) {
        grid_.require(valid,"Cumulative derivative particle deposition needs positive open area and no exterior face occupancy or flux");
        const PlanarGrid::FaceField cover{"particle.faceOccupancy",volume.faceFraction,State::ExchangeKind::CanonicalFaceCoefficient};
        if(motion)grid_.copyFaces({integral,j,cover});
        else grid_.copyFaces({j,cover});
    } else {
        if(cellMoments)grid_.require(valid,"Particle cellMoments needs finite interior rates and no exterior particle flux");
        if(motion)grid_.copyFaces({integral,j});
        else grid_.copyFaces({j});
    }
    if(motion)for(int c:grid_.owned)for(int d=0;d<2;++d) {
        const double before=d==first?volume.old[c]:volume.middle[c];
        const double after=d==first?volume.middle[c]:volume.next[c];
        const auto hi=d*n+c,lo=hi-grid_.stride[d];
        const double out=volume.sweep[hi]/grid_.weight(c),in=volume.sweep[lo]/grid_.weight(c);
        // 仅检验几次乘加与补偿归并的舍入尺度，不用残差调整任何一个面或格。
        const double scale=before+after+std::abs(out)+std::abs(in);
        const double roundoff=64.*(std::numeric_limits<double>::epsilon()*scale+
                                   std::numeric_limits<double>::denorm_min());
        if(!(std::abs((after-before)+(out-in))<=roundoff))valid=false;
    }
    grid_.require(valid,"Particle displacement requires zero exterior flux and separate occupancy balance in each sweep");
}
} // namespace SF::SolverAlgorithm
