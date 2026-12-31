/// @file SF_supportDisk.cpp
/// @brief 按实际面积把点占位重排为等面积圆盘，同配额搬运液体动量、可选的黏性分量与气液温度矩。
#include "SF_planarParticles.h"
#include "SF_geometricTransport.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include "methods/math/discrete/SF_symmetricPairing.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>

namespace SF::SolverAlgorithm {
namespace {
using Id=std::int64_t;
using Pair=std::array<double,2>;
using Sum=Math::CompensatedDot;

/// @brief 组持有者按规范格号排序的单元数据。所有来回路由的密度和份额仍按各自格面积计。
struct Member {
    int block;                   ///< 结果应送回的规范块。
    double b;                    ///< 交回前点体积占整格比例。
    Pair gasMomentum,u;          ///< 点动量密度与交接时的载流速度。
    double a=0.;                 ///< 圆盘截取的目标气量，含纯液或纯气格。
    Pair offset{};               ///< 初值以组首格为原点，返回圆心到格心的向量，以最小格宽 h₀ 为单位。
    Pair inGas{},inLiquid{};     ///< 流入气相动量密度与流入液相体积分数乘给体速度，液体密度在最后乘。
    double radius=0.,received=0.; ///< 目标圆半径 [h₀] 与按来源复核的原点占比。按来源时无目标圆的格不读半径。
    Pair targetGas{}; ///< 独立完成组内置换后的气相动量密度。
    double gasHeatChange=0.; ///< 各来源的气体温度矩净差之和 [K]。
    Pair delivered{},mixed{};    ///< 欧拉净动量变化和新混合速度。
    std::optional<double> temperature{}; ///< 有热方程时的交接前共同温度 [K]。
    Pair thermal{};              ///< 气液温度矩，先积流入，随后扣除本格流出。
    std::optional<Pair> viscous{}; ///< 前置交接时按需随载液传递的黏性增速，混合后改存其在新速度中的份额 [m/s]。
    Pair inViscous{};            ///< 与 inLiquid 同份液体携带的黏性增速矩 [m/s]。
    double weight=1.;            ///< 格面积 / h₀²。只在组内汇总时使用。
    Pair low{},high{};           ///< 显式矩形格两轴的低、高面坐标。求交与支撑检查共用同一圆心原点。
};
using Support=std::map<Id,Member>;

/// @brief 非本块的格也按完整登记面表定位。按规范格相同的乘除次序恢复 PlanarGrid::weight。
/// @param[in] id 以 x 轴最快递增的全局规范格号，不能作为组持有者的本块数组下标。
/// @param[in] first 当前行是否为本组最小格号，组内按格号升序调用。
/// @param[in,out] origin 首行写入本组最小格号的物理格心 [m]，其余行借读以避免大坐标上的一阶矩相消。
/// @param[in,out] p 填入原点相对格心与格面坐标 [h₀]、格面积 [h₀²]，不改动气液份额或动量。
/// @return 假表示格号越界或几何度量不可表示，调用者终止本组计算。
bool locateRectangle(const PlanarGrid& grid,Id id,bool first,Pair& origin,Member& p) {
    const auto& axes=*grid.model.planarFaces;
    Pair span{};
    for(int d=0;d<2;++d) {
        const auto& faces=axes[d];
        const Id k=d?id/grid.width:id%grid.width;
        if(k<0 || k>=Id(faces.size())-1)return false;
        span[d]=faces[k+1]-faces[k];
        const double mid=faces[k]+.5*span[d];
        if(first)origin[d]=mid;
        p.offset[d]=(mid-origin[d])/grid.h;
        p.low[d]=(faces[k]-origin[d])/grid.h;
        p.high[d]=(faces[k+1]-origin[d])/grid.h;
        if(!(std::isfinite(p.offset[d]) && p.low[d]<p.high[d]))return false;
    }
    p.weight=(span[0]*span[1])/(grid.h*grid.h);
    return p.weight>0. && std::isfinite(p.weight);
}

/// @brief 只在本组的唯一持有者执行。缺少任意圆盘内正面积格时拒绝，不修改圆半径或补边格。
bool coversDisk(const Support& group,Id width,double radius,bool rectangular) {
    // 正面积圆格必为四邻接连通。沿其边界查缺格，无须扫描整张网格或把圆外液体也路由过来。
    for(const auto& [id,row]:group)if(row.a>0.) {
        for(int axis=0;axis<2;++axis)for(int sign:{-1,1}) {
            if(rectangular) {
                // 开圆穿过真实面线段才需要对侧格。物理外侧没有格宽，不能用镜像矩形代替。
                const double x=sign<0?row.low[axis]:row.high[axis];
                const double y=std::max({0.,row.low[1-axis],-row.high[1-axis]});
                if(std::hypot(x,y)>=radius)continue;
            } else {
                const double x=std::max(0.,std::abs(row.offset[axis]+sign)-.5);
                const double y=std::max(0.,std::abs(row.offset[1-axis])-.5);
                if(std::hypot(x,y)>=radius)continue;
            }
            if(axis==0 && (id%width+sign<0 || id%width+sign>=width))return false;
            const auto adjacent=group.find(id+sign*(axis?width:1));
            if(adjacent==group.end() || !(adjacent->second.a>0.))return false;
        }
    }
    return true;
}

/// @brief 组内按体积独立抽取气体与液体给体。分别把两股流按接收需求分发。
/// @param[in] plus,minus 正、负气量变化的面积积分绝对值 [h₀²]，均须严格为正。
/// @param[in,out] group 写回单位本格面积的流入动量、可选黏性增速矩和温度矩，流出量由 remap 统一扣除。
void pooledInflow(Support& group,double plus,double minus) {
    Sum gas[2]{Sum(0.),Sum(0.)},liquid[2]{Sum(0.),Sum(0.)};
    Sum viscous[2]{Sum(0.),Sum(0.)};
    Sum gasTemperature(0.),liquidTemperature(0.);
    for(const auto& item:group) {
        const auto& p=item.second;
        // 供体按实际置换面积累计。下方接收时直接取本格份额差，结果仍是单位格面积上的量。
        const double dv=p.weight==1.?p.a-p.b:p.weight*(p.a-p.b);
        if(dv>0.)for(int d=0;d<2;++d) {
            liquid[d].addProduct(dv,p.u[d]);
            if(p.viscous)viscous[d].addProduct(dv,(*p.viscous)[d]);
        }
        if(dv<0.)for(int d=0;d<2;++d)gas[d].addProduct(-dv/p.b,p.gasMomentum[d]);
        if(p.temperature) {
            if(dv>0.)liquidTemperature.addProduct(dv,*p.temperature);
            if(dv<0.)gasTemperature.addProduct(-dv,*p.temperature);
        }
    }
    for(auto& item:group) {
        auto& p=item.second;
        const double dv=p.a-p.b;
        if(dv>0.)for(int d=0;d<2;++d)p.inGas[d]=(dv/plus)*gas[d].value();
        if(dv<0.)for(int d=0;d<2;++d) {
            p.inLiquid[d]=(-dv/minus)*liquid[d].value();
            if(p.viscous)p.inViscous[d]=(-dv/minus)*viscous[d].value();
        }
        if(p.temperature) {
            if(dv>0.)p.thermal[0]=(dv/plus)*gasTemperature.value();
            if(dv<0.)p.thermal[1]=(-dv/minus)*liquidTemperature.value();
        }
    }
}

/// @brief 同一条配对边上两股流方向相反。向格 i 归并上游液量与速度矩，向 j 归并上游点动量。
bool pairedInflow(Support& group,Id width,double plus,double minus,double tolerance) {
    struct Receipt {
        Member* row;
        Sum amount{0.},moment[2]{Sum(0.),Sum(0.)},temperature{0.};
        Sum viscous[2]{Sum(0.),Sum(0.)};
    };
    std::vector<Math::LatticeShare> donors,takers;
    std::vector<Receipt> liquid,gas;
    for(auto& [id,p]:group) {
        const double dv=p.a-p.b;
        if(dv<0.) {
            donors.push_back({id%width,id/width,-dv/minus});
            liquid.push_back({&p});
        }
        if(dv>0.) {
            takers.push_back({id%width,id/width,dv/plus});
            gas.push_back({&p});
        }
    }
    const auto plan=Math::symmetricNearestPairs(donors,takers);
    if(!plan)return false;
    for(const auto& edge:*plan) {
        auto& l=liquid[edge.source];
        auto& g=gas[edge.target];
        const auto& i=*l.row;
        const auto& j=*g.row;
        const double outgoing=i.b-i.a,back=j.a-j.b;
        const double share=(outgoing/i.b)*edge.fromSource;
        const double counter=back*edge.fromTarget;
        if(!(share>0. && counter>0. && outgoing*edge.fromSource>0.))return false;
        g.amount.addProduct(outgoing,edge.fromSource);
        l.amount.addProduct(back,edge.fromTarget);
        if(i.temperature) {
            g.temperature.addProduct(outgoing*edge.fromSource,*i.temperature);
            l.temperature.addProduct(counter,j.temperature.value());
        }
        for(int d=0;d<2;++d) {
            g.moment[d].addProduct(share,i.gasMomentum[d]);
            l.moment[d].addProduct(counter,j.u[d]);
            if(j.viscous)l.viscous[d].addProduct(counter,(*j.viscous)[d]);
        }
    }
    // 分别核对目标体积与反向流入体积。不能让组内误差在全组总量里互相抵消。
    for(const auto& receipt:liquid) {
        auto& p=*receipt.row;
        if(!(std::abs(receipt.amount.value()-(p.b-p.a))<=tolerance))return false;
        for(int d=0;d<2;++d) {
            p.inLiquid[d]=receipt.moment[d].value();
            if(p.viscous)p.inViscous[d]=receipt.viscous[d].value();
        }
        if(p.temperature)p.thermal[1]=receipt.temperature.value();
    }
    for(const auto& receipt:gas) {
        auto& p=*receipt.row;
        if(!(std::abs(receipt.amount.value()-(p.a-p.b))<=tolerance))return false;
        for(int d=0;d<2;++d)p.inGas[d]=receipt.moment[d].value();
        if(p.temperature)p.thermal[0]=receipt.temperature.value();
    }
    return true;
}

/// @brief 在单个气区的正占位格内按面积和一阶矩建立圆盘。正面积格必须完整存在。
bool fitDisk(const PlanarGrid& grid,Support& group) {
    const Id width=grid.width,first=group.begin()->first;
    const bool rectangular=grid.rectilinear();
    Pair origin{};
    Sum area(0.),mx(0.),my(0.);
    for(auto& [id,p]:group) {
        if(rectangular) {
            if(!locateRectangle(grid,id,id==first,origin,p))return false;
        } else p.offset={double(id%width-first%width),double(id/width-first/width)};
        const double amount=rectangular?p.weight*p.b:p.b;
        area.addProduct(p.weight,p.b);
        mx.addProduct(amount,p.offset[0]);my.addProduct(amount,p.offset[1]);
    }
    const double volume=area.value(),radius=std::sqrt(volume/std::acos(-1.));
    if(!(std::isfinite(radius) && radius>=1.))return false;
    const Pair centre{mx.value()/volume,my.value()/volume};
    if(!(std::isfinite(centre[0]) && std::isfinite(centre[1])))return false;
    for(auto& item:group) {
        auto& p=item.second;
        for(int d=0;d<2;++d)p.offset[d]-=centre[d];
        if(rectangular) {
            // 同一面两端使用同一个面坐标。分母与交面积核使用完全相同的边界，整格被覆盖时 a 恰为 1。
            for(int d=0;d<2;++d) {p.low[d]-=centre[d];p.high[d]-=centre[d];}
            const double box=(p.high[0]-p.low[0])*(p.high[1]-p.low[1]);
            if(!(box>0. && std::isfinite(box)))return false;
            p.a=Math::Geometry::circleRectangleArea(0.,0.,radius,p.low[0],p.high[0],p.low[1],p.high[1])/box;
        } else p.a=Math::Geometry::circleRectangleArea(-p.offset[0],-p.offset[1],radius,-.5,.5,-.5,.5);
        if(!(p.a>=0. && p.a<=1.))return false;
        p.radius=radius;
    }
    return coversDisk(group,width,radius,rectangular);
}

/// @brief 按本组的有符号面积差构造双向流入。气体沿自身分组，液体沿净差分组。
bool pairVolumes(Support& group,Id width,const FDM::ParticleInput::GasTransfer& policy) {
    Sum area(0.),target(0.),gain(0.),loss(0.);
    for(const auto& [id,p]:group) {
        area.addProduct(p.weight,p.b);
        target.addProduct(p.weight,p.a);
        // dV>0 的格送出等体积液体。dV<0 的格按其点气量的相同比例送出动量。
        const double dv=p.a-p.b;
        if(dv>0.)gain.addProduct(p.weight,dv);
        if(dv<0.)loss.addProduct(p.weight,-dv);
    }
    const double volume=area.value();
    const double plus=gain.value(),minus=loss.value();
    const double tol=128.*std::numeric_limits<double>::epsilon()*volume;
    if(!(std::abs(target.value()-volume)<=tol && std::abs(plus-minus)<=tol) ||
       (plus>0.)!=(minus>0.))return false;
    if(plus>0.) {
        if(policy.symmetricPairing) {
            if(!pairedInflow(group,width,plus,minus,tol))return false;
        } else pooledInflow(group,plus,minus);
    }
    return true;
}

/// @brief 同一格可以归还多个来源的点量，但单截线只允许一个目标圆在该格有正面积。
/// @details target 可与 source 为同一行。只改写目标气动量和净气体温度矩。
void receiveGas(Member& target,const Member& source) {
    const double dv=source.a-source.b;
    if(source.temperature)target.gasHeatChange+=dv<0.?dv*(*source.temperature):source.thermal[0];
    if(source.a>0.)for(int d=0;d<2;++d) {
        double mg=source.gasMomentum[d];
        if(dv<0.)mg*=source.a/source.b;
        if(dv>0.)mg+=source.inGas[d];
        target.targetGas[d]=mg;
    }
}

using Origins=std::map<std::size_t,Support>;

/// @brief 等体积气液互换。组内有多个来源时，先分别重排各自的气体，再按净差排液一次。
/// @return 假表示缺格、几何冲突或量值不满足约束。由调用者在所有分区一起报告。
bool remap(const PlanarGrid& grid,Support& group,Origins& sources,const FDM::ParticleInput::GasTransfer& policy) {
    if(grid.rectilinear() && policy.symmetricPairing)return false;
    if(!policy.byCapture) {
        if(!fitDisk(grid,group) || !pairVolumes(group,grid.width,policy))return false;
        for(auto& [id,p]:group)receiveGas(p,p);
    } else {
        if(sources.empty())return false;
        for(auto& [root,part]:sources) {
            if(!fitDisk(grid,part) || !pairVolumes(part,grid.width,policy))return false;
            for(const auto& [id,source]:part) {
                auto& row=group.at(id);
                row.weight=source.weight;
                row.received+=source.b;
                if(source.a>0.) {
                    if(row.a>0.)return false;
                    row.a=source.a;
                    row.radius=source.radius;
                    row.offset=source.offset;
                }
                receiveGas(row,source);
            }
        }
        for(const auto& [id,p]:group)
            if(!(std::abs(p.received-p.b)<=128.*std::numeric_limits<double>::epsilon()*p.b))return false;
        // 共用格只按最终 a 和总 b 置换液体。不能分别扣除所有气区的正增量。
        if(!pairVolumes(group,grid.width,policy))return false;
    }
    const double density=grid.model.liquid.rho;
    for(auto& item:group) {
        auto& p=item.second;
        const double dv=p.a-p.b;
        const double stay=1.-std::max(p.a,p.b);
        if(p.temperature) {
            p.thermal[0]=p.gasHeatChange;
            if(dv>0.)p.thermal[1]=-dv*(*p.temperature);
            if(!std::isfinite(p.thermal[0]) || !std::isfinite(p.thermal[1]))return false;
        }
        for(int d=0;d<2;++d) {
            const double mg=p.targetGas[d];
            const double incoming=p.inLiquid[d];
            const double outgoing=dv>0.?dv*p.u[d]:0.;
            p.delivered[d]=mg+density*(incoming-outgoing);
            // 先按留在本格的非负体积混合。近纯气时不从两项大液体动量的差恢复小余量。
            p.mixed[d]=(mg+density*(stay*p.u[d]+incoming))/grid.model.density(p.a);
            if(!std::isfinite(p.delivered[d]) || !std::isfinite(p.mixed[d]))return false;
            if(p.viscous) {
                // 已有点动量不含本步载流黏性。只混合留存和流入的两股液体，再除以同一载流质量。
                auto& change=(*p.viscous)[d];
                change=density*(stay*change+p.inViscous[d])/grid.model.density(p.a);
                if(!std::isfinite(change))return false;
            }
        }
    }
    return true;
}
} // namespace

std::vector<PlanarParticles::DiskCell> PlanarParticles::remapDisks(
        const GeometricTransport& geometry,const Array& velocity,const Array* temperature,const Array* viscous) {
    auto& exchange=*transfer_;
    const int n=grid_.total;
    grid_.copy("particle.releaseVolume",exchange.gas,1,1);
    const auto labels=geometry.gasLabels(exchange.gas,GeometricTransport::GasConnectivity::PositiveCells);
    std::map<Id,int> local;
    std::vector<Id> keys;
    for(int c:grid_.owned)if(exchange.gas[c]>0.) {
        const auto id=grid_.globalCell(c);
        local.emplace(id,c);
        if(id+1==labels[c])keys.push_back(labels[c]);
    }
    // 每组只公布一个最小格号。下标是稀疏表的序号，绝不把全局格号或点 ID 转为 double。
    std::sort(keys.begin(),keys.end());
    grid_.runtime.globalIdentifierUnion(keys);
    const auto index=[&](Id key) {
        return std::size_t(std::lower_bound(keys.begin(),keys.end(),key)-keys.begin());
    };
    Array owners(keys.size());
    bool valid=!keys.empty() && keys.size()<=std::size_t(std::numeric_limits<int>::max());
    for(const auto& [id,c]:local) {
        const auto k=index(labels[c]);
        if(k>=keys.size() || keys[k]!=labels[c])valid=false;
        else if(id+1==keys[k])owners[k]=double(grid_.block)+1.;
    }
    grid_.require(valid,"supportDisk requires one canonical cell and an exact sparse index for each returned support");
    grid_.runtime.globalSum(owners);
    std::vector<Id> ids;
    std::vector<int> destination;
    Array data;
    for(const auto& [id,c]:local) {
        const auto k=index(labels[c]);
        ids.push_back(id);
        destination.push_back(int(owners[k]-1.));
        data.insert(data.end(),{double(k),double(grid_.block),exchange.gas[c],exchange.momentum[c],
                               exchange.momentum[n+c],velocity[c],velocity[n+c]});
        if(temperature)data.push_back((*temperature)[c]);
        if(viscous)data.insert(data.end(),{(*viscous)[c],(*viscous)[n+c]});
    }
    const int inputWidth=(temperature?8:7)+(viscous?2:0),outputWidth=(temperature?10:8)+(viscous?2:0);
    grid_.runtime.routeEntities(destination,inputWidth,ids,data);
    std::map<std::size_t,Support> groups;
    for(std::size_t i=0;i<ids.size();++i) {
        const auto* row=data.data()+inputWidth*i;
        const auto k=std::size_t(row[0]);
        Member member{int(row[1]),row[2],{row[3],row[4]},{row[5],row[6]}};
        if(temperature)member.temperature=row[7];
        if(viscous)member.viscous=Pair{row[inputWidth-2],row[inputWidth-1]};
        if(k>=keys.size() || owners[k]!=double(grid_.block)+1. ||
           !groups[k].emplace(ids[i],member).second)valid=false;
    }
    ids.clear();data.clear();destination.clear();
    std::map<std::size_t,Origins> sources;
    if(input_.gasTransfer->byCapture) {
        // 第二份稀疏表只传单格内按来源拆分的贡献。原格号和组首点号从不编码成浮点数。
        std::vector<Id> roots;
        for(const auto& part:exchange.portions)roots.push_back(part.root);
        std::sort(roots.begin(),roots.end());
        roots.erase(std::unique(roots.begin(),roots.end()),roots.end());
        grid_.runtime.globalIdentifierUnion(roots);
        valid=valid && !roots.empty() && roots.size()<=std::size_t(std::numeric_limits<int>::max());
        for(const auto& p:pending_)if(std::binary_search(roots.begin(),roots.end(),p.captureRoot()))valid=false;
        Array membership(roots.size());
        for(const auto& part:exchange.portions) {
            const auto k=index(labels[part.cell]);
            const auto j=std::size_t(std::lower_bound(roots.begin(),roots.end(),part.root)-roots.begin());
            if(k>=keys.size() || j>=roots.size() || !(part.gas>0.)) {valid=false;continue;}
            if(membership[j]!=0. && membership[j]!=double(k+1))valid=false;
            membership[j]=double(k+1);
            ids.push_back(grid_.globalCell(part.cell));
            destination.push_back(int(owners[k]-1.));
            data.insert(data.end(),{double(k),double(j),part.gas,part.momentum[0],part.momentum[1]});
        }
        grid_.require(valid,"capturedComponent must return every record of an origin within one connected disk support");
        grid_.runtime.globalMaximum(membership);
        grid_.runtime.routeEntities(destination,5,ids,data);
        for(std::size_t i=0;i<ids.size();++i) {
            const auto* row=data.data()+5*i;
            const auto k=std::size_t(row[0]),j=std::size_t(row[1]);
            auto target=groups.find(k);
            if(j>=membership.size() || membership[j]!=double(k+1) || target==groups.end()) {valid=false;continue;}
            auto cell=target->second.find(ids[i]);
            if(cell==target->second.end()) {valid=false;continue;}
            auto part=cell->second;
            part.viscous.reset(); // 来源表只交付气相。黏性分量随共同排液组的净液量搬运一次。
            part.b=row[2];
            part.gasMomentum={row[3],row[4]};
            if(!sources[k][j].emplace(ids[i],part).second)valid=false;
        }
        grid_.require(valid,"capturedComponent needs a single connected liquid exchange and one row per origin and cell");
        ids.clear();data.clear();destination.clear();
    }
    for(auto& [k,group]:groups) {
        if(group.begin()->first+1!=keys[k]){valid=false;continue;}
        try {if(!remap(grid_,group,sources[k],*input_.gasTransfer)) {valid=false;continue;}}
        catch(const std::overflow_error&){valid=false;continue;}
        catch(const std::invalid_argument&){valid=false;continue;}
        for(const auto& [id,p]:group) {
            ids.push_back(id);destination.push_back(p.block);
            data.insert(data.end(),{p.a,p.delivered[0],p.delivered[1],p.mixed[0],p.mixed[1],
                                   p.offset[0],p.offset[1],p.radius});
            if(temperature)data.insert(data.end(),p.thermal.begin(),p.thermal.end());
            if(viscous)data.insert(data.end(),p.viscous->begin(),p.viscous->end());
        }
    }
    grid_.require(valid,"supportDisk needs complete support per disk, radius >= minimum spacing, at most one disk cutting each target cell and representable area-weighted gas/liquid pairing (pooled only on explicit planarFaces)");
    grid_.runtime.routeEntities(destination,outputWidth,ids,data);
    std::vector<DiskCell> result;
    result.reserve(local.size());
    for(std::size_t i=0;i<ids.size();++i) {
        const auto it=local.find(ids[i]);
        if(it==local.end()){valid=false;continue;}
        const auto* row=data.data()+outputWidth*i;
        result.push_back({it->second,row[0],{row[1],row[2]},{row[3],row[4]},{row[5],row[6]},row[7]});
        if(temperature)result.back().thermal={row[8],row[9]};
        if(viscous)result.back().viscous={row[outputWidth-2],row[outputWidth-1]};
        local.erase(it);
    }
    grid_.require(valid && local.empty(),"supportDisk requires exactly one mapped result for each released owner cell");
    return result;
}
} // namespace SF::SolverAlgorithm
