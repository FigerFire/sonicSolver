/// @file SF_particleGasTransfer.cpp
/// @brief 在投影端点按规范格交接气体及其动量。占位的唯一来源仍是点记录，气液截面由交接后的整格气量确定。
#include "SF_planarParticles.h"
#include "SF_geometricTransport.h"
#include "core/interfaces/SF_log.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include "SF_transferSchedule.h"
#include "SF_captureSupport.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <utility>

namespace SF::SolverAlgorithm {
namespace {
using Id=std::int64_t;
using Array=GeometricTransport::Array;
using Supports=std::map<Id,std::vector<int>>;

/// @brief 逐完整支撑求等面积圆直径 D/h。标签取最小格号加一或最小点号。
/// @details 阈值比较需要与分区无关的求和次序。identity 返回整型全局身份，amount 返回面积/h₀²。
///          按标签确定唯一的组持有者，按身份补偿累加，再发布每组唯一的一份结果。
template<class Identity,class Area>
std::vector<std::pair<Id,double>> groupDiameters(const PlanarGrid& grid,const Supports& groups,
                                                const Identity& identity,const Area& amount) {
    std::vector<Id> keys;
    for(const auto& item:groups)keys.push_back(item.first);
    grid.runtime.globalIdentifierUnion(keys);
    if(keys.empty() || keys.front()<0 || keys.size()>std::size_t(std::numeric_limits<int>::max()/2))
        throw std::runtime_error("Equivalent gas diameter needs nonnegative group labels in the sparse reduction range");
    const auto index=[&](Id key){return std::size_t(std::lower_bound(keys.begin(),keys.end(),key)-keys.begin());};
    // 每组根格所属块号加一，以及参与的块数。两列都只加整数，不归约浮点面积片段。
    Array directory(2*keys.size());
    for(const auto& [label,cells]:groups) {
        const auto k=index(label);
        for(int c:cells)if(identity(c)==label)directory[2*k]=1.+grid.block;
        directory[2*k+1]=1.;
    }
    grid.runtime.globalSum(directory);
    bool crosses=false;
    for(std::size_t k=0;k<keys.size();++k) {
        if(!(directory[2*k]>=1. && directory[2*k]-1.<=std::numeric_limits<int>::max() && directory[2*k+1]>=1.))
            throw std::runtime_error("Equivalent gas diameter requires a unique minimum identity in each group");
        crosses=crosses || directory[2*k+1]>1.;
    }

    std::vector<Id> ids;
    std::vector<int> destination;
    Array rows;
    for(const auto& [label,cells]:groups) {
        const auto k=index(label);
        for(int c:cells) {
            ids.push_back(identity(c));
            if(crosses)destination.push_back(int(directory[2*k]-1.));
            rows.insert(rows.end(),{double(k),amount(c)});
        }
    }
    if(crosses)grid.runtime.routeEntities(destination,2,ids,rows);
    std::vector<std::size_t> order(ids.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto i,auto j){return ids[i]<ids[j];});
    using Integral=GeometricTransport::GasIntegral;
    std::vector<Math::CompensatedDot> area(keys.size(),Math::CompensatedDot(0.));
    Id previous=-1;
    bool valid=true;
    for(auto i:order) {
        const double key=rows[2*i],f=rows[2*i+1];
        if(!(key>=0. && key<double(keys.size()) && key==std::floor(key) && f>0. && std::isfinite(f)) ||
           ids[i]<=previous) {valid=false;break;}
        const auto k=std::size_t(key);
        if(directory[2*k]!=1.+grid.block || (area[k].value()==0. && ids[i]!=keys[k])) {valid=false;break;}
        // 直接以 h² 为单位求面积。沿用气区积分的二进制尺度，避免极小正量除以 π 下溢。
        area[k].addProduct(Integral::scale,f);
        previous=ids[i];
    }
    grid.require(valid,"Equivalent gas diameter needs unique canonical rows ordered from each group root");
    Array diameter(keys.size());
    for(std::size_t k=0;k<keys.size();++k)if(directory[2*k]==1.+grid.block)
        diameter[k]=2.*std::sqrt(area[k].value()/std::acos(-1.))/Integral::rootScale;
    grid.runtime.globalSum(diameter);
    std::vector<std::pair<Id,double>> result;
    for(std::size_t k=0;k<keys.size();++k) {
        if(!(diameter[k]>0. && std::isfinite(diameter[k])))
            throw std::runtime_error("Equivalent gas support diameter must be positive and representable");
        result.emplace_back(keys[k],diameter[k]);
    }
    return result;
}

std::vector<std::pair<Id,double>> supportDiameters(const PlanarGrid& grid,const Array& fraction,
                                                    const Supports& groups) {
    return groupDiameters(grid,groups,[&](int c){return grid.globalCell(c)+1;},[&](int c){
        const double a=fraction[c];
        return a>0. && a<=1.?a*grid.weight(c):-1.;
    });
}

// 只查询规范格和第一层活动副本。边界判定还需要外一格的标签，网格绑定时已连角点发布三层。
// 分区线和入口、出口都不是固壁。内固体用网格已绑定的无滑移边界。
// 捕获会改变与外界相连的气区身份。保留对新捕获支撑的边界限制，已有点的纯液排液另行核验。
bool captureBoundaryAllowed(const PlanarGrid& grid,int c) {
    for(int side=0;side<4;++side)if(const auto* patch=grid.boundary(c,side))
        if(patch->opening() || patch->kind==PlanarGrid::Patch::Kind::Velocity)return false;
    return true;
}

bool wallCell(const PlanarGrid& grid,int c) {
    using Kind=PlanarGrid::Patch::Kind;
    for(int side=0;side<4;++side)if(const auto* patch=grid.boundary(c,side))
        if(patch->kind==Kind::NoSlip || patch->kind==Kind::Slip)return true;
    return false;
}

// 分向 PLIC 两次扫掠从一格最多到八邻格。CFL <= 1/2 时，正权重的点模板也至多扩展一圈。
// 两圈相交等价于原支撑的切比雪夫距离 <= 2。二次样条从格心捕获另占一圈。
// 掩码取自规范格，调用方先备好含角点的相应深度。越过固壁的近邻也纳入几何保留区。
bool withinLayers(const PlanarGrid& grid,const Array& fraction,int c,int layers) {
    for(int j=-layers;j<=layers;++j)for(int i=-layers;i<=layers;++i) {
        const int t=c+i+j*grid.stride[1];
        if(grid.active(t) && fraction[t]>0.)return true;
    }
    return false;
}

// 格心体积矩在正支撑的所有内面插值，可能比占位多触及一个面邻。把这一圈加到障碍侧，
// 与点侧的方形搜索取交。读已就绪的一层邻格，再发布搜索深度，避免直接读取第四层。
Array faceExclusion(const PlanarGrid& grid,const Array& seeds,int depth) {
    Array mask(grid.total);
    for(int c:grid.owned) {
        bool hit=seeds[c]>0.;
        for(int d=0;d<2;++d)for(int s:{-1,1}) {
            const int t=c+s*grid.stride[d];
            if(grid.active(t) && seeds[t]>0.)hit=true;
        }
        mask[c]=hit?1.:0.;
    }
    grid.copy("particle.faceExclusion",mask,1,depth);
    return mask;
}

// 保护带使用边界能够供气的支撑。预测动量交接时，定势电极尚未闭合；暂存入口在零电流时也能释放。
// 不能读取只为常速入口填充的向量来排除这些面。保护带不决定当步是否实际有气量进入。
bool maySupplyGas(const PlanarGrid::Face& face) {
    if(!face.patch || !(face.patch->gasFraction>0.))return false;
    return face.opening() || (face.patch->kind==PlanarGrid::Patch::Kind::Velocity &&
           (face.patch->variableFeed() || face.exterior*face.patch->velocity[face.axis]<0.));
}

// 可达集只回答下一物理步内某格是否可能出现解析气体。正面量必须来自有相库存的给体或物理入口。
// 一次非分向更新最多跨一张内面。分向更新可以先横后纵，故一次覆盖八邻格。此掩码绝不参与真实扫掠。
Array gasReach(const PlanarGrid& grid,const Array& seeds,bool includeBoundaries,int pointDepth) {
    Array mask(grid.total),next(grid.total);
    for(int c:grid.owned)mask[c]=seeds[c]>0.?1.:0.;
    const bool simultaneous=grid.model.unsplit();
    const int count=simultaneous?grid.model.sweepSubcycles:1;
    for(int k=0;k<count;++k) {
        if(simultaneous)grid.copyFaceCells({{"particle.gasReach",mask}});
        else grid.copy("particle.splitReach",mask,1,1);
        for(int c:grid.owned) {
            bool reached=mask[c]>0.;
            if(simultaneous) {
                for(int d=0;d<2;++d)for(int side:{-1,1}) {
                    const int t=c+side*grid.stride[d];
                    reached=reached || (grid.active(t) && mask[t]>0.);
                }
            } else reached=withinLayers(grid,mask,c,1);
            // 非分向第一次注入只抵达边界格。分向还可在另一轴再走一步，须另行扩展。
            next[c]=reached?1.:0.;
        }
        if(k==0 && includeBoundaries) {
            Array injected;
            if(!simultaneous)injected.resize(grid.total);
            for(const auto& face:grid.faces)if(maySupplyGas(face))
                (simultaneous?next:injected)[face.interior()]=1.;
            if(!simultaneous) {
                grid.copyFaceCells({{"particle.injectedGas",injected}});
                for(int c:grid.owned) {
                    if(injected[c])next[c]=1.;
                    for(int d=0;d<2;++d)for(int side:{-1,1}) {
                        const int t=c+side*grid.stride[d];
                        if(grid.active(t) && injected[t])next[c]=1.;
                    }
                }
            }
        }
        mask.swap(next);
    }
    // 点模板需要正方形含角点的邻区。非分向的 N 次传播始终只读一层面邻，不要求 N 层远程存储。
    grid.copy("particle.nextGas",mask,1,pointDepth);
    return mask;
}

// 位移至多半格，支撑最多向任意方向增长一格。二体合并的重定位另计一格。
// 捕获时二次样条从格心开始已占据九格，交回时输入本身就是实际占位支撑。
int driftLayers(const FDM::ParticleInput& input) {
    return input.binarySticking?2:1;
}

// 规范格只需要本格所属的正气量支撑。整数标签由网格拓扑 COPY，格数和不合格标记按组 SUM。
// 周期筛选不必为每个支撑计算周长、重心或曲率。一格不合格则整组留在网格上。
std::vector<Id> captureCells(const PlanarGrid& grid,const GeometricTransport& geometry,
                             const Array& change,const Array& liquidChange,const Array& occupied,const Array& velocity,
                             double maximum,const FDM::ParticleInput& input,
                             PlanarParticles::Transfer::Event& event,Array& distance,std::map<int,Id>& roots) {
    const auto& law=*input.gasTransfer;
    const auto& a=geometry.alpha;
    // 只读同一端点已就绪的支撑。整片格数和跨分区否决由几何连通图统一处理。
    const auto allowed=[&](int c) {
        if(!(a[c]<=maximum) || change[c]!=0.)return false;
        const int s=grid.stride[1];
        for(int j=-1;j<=1;++j)for(int i=-1;i<=1;++i) {
            const int t=c+i+j*s;
            if(!grid.active(t) || (i && j && a[t]>0. && a[c+i]==0. && a[c+j*s]==0.))return false;
            // 二次样条要把气量分给八邻格。已有点占位的区域不接收第二份重映射。
            if(input.quadratic() && (occupied[t]!=0. || (!liquidChange.empty() && liquidChange[t]!=0.)))return false;
            // 除格心矩插值外，样条导数落在正支撑内，帽函数的单侧导数还用到速度所指的轴向邻格。
            const bool positive=input.quadratic() || (!i && !j);
            const bool support=positive || (!j && i*velocity[c]>0.) || (!i && j*velocity[grid.total+c]>0.);
            if(support && !captureBoundaryAllowed(grid,t))return false;
            if(input.cellMoments() && positive)
                for(int d=0;d<2;++d)for(int sign:{-1,1}) {
                    const int neighbour=t+sign*grid.stride[d];
                    if(grid.active(neighbour) && !captureBoundaryAllowed(grid,neighbour))return false;
                }
            if(law.resolveAtWall && positive && wallCell(grid,t))return false;
        }
        return true;
    };
    Supports groups;
    using Connection=GeometricTransport::GasConnectivity;
    const auto connection=law.captureByAperture?Connection::Aperture:Connection::PositiveCells;
    std::size_t eligible=geometry.selectGasSupports(connection,law.captureCells,allowed,groups);
    if(!eligible)return {};

    if(law.captureMaxDiameterCells) {
        event.diameters=supportDiameters(grid,a,groups);
        if(event.diameters.size()!=eligible)throw std::runtime_error("Gas capture lost a candidate support before diameter selection");
        for(const auto& [label,d]:event.diameters)if(d>*law.captureMaxDiameterCells) {
            groups.erase(label);
            ++event.diameterRejected;
        }
        eligible-=event.diameterRejected;
        if(!eligible)return {};
    }

    // 来源可按真实开口区分。占位插值和沉积仍使用整格，不能从一个含不可捕获格的片区剥离其余部分。
    std::vector<Id> positive,source;
    const auto excludeJoint=[&]() {
        const auto veto=jointlyBlocked(grid.runtime,grid.owned,positive,[&](int c) {
            return source[c] && groups.count(source[c])?source[c]:Id(0);
        });
        if(veto.size()>eligible)throw std::runtime_error("Gas capture lost a PLIC group in the displacement veto");
        for(Id key:veto)groups.erase(key);
        eligible-=veto.size();
        event.jointRejected+=veto.size();
    };
    if(law.captureByAperture) {
        positive=geometry.gasLabels(a,Connection::PositiveCells);
        source.resize(a.size());
        for(const auto& [label,part]:groups)for(int c:part)source[c]=label;
        excludeJoint();
        if(!eligible)return {};
    }
    if(law.captureGapCells || law.separateSweeps() || input.cellMoments()) {
        // 试去掉本轮所有候选。余下的混合格未更改面积和方向，可以用它们的实际 PLIC 测距。
        // 若一组太近，整组恢复为解析气体。下一轮只会移除更多候选，最多检查初始候选组数轮。
        const double reach=law.captureGapCells?*law.captureGapCells*grid.h+.5*input.sphere->diameter:0.;
        const bool reserve=law.reserveSweep();
        const int movedDepth=(input.quadratic()?1:0)+(law.guardTransport()?driftLayers(input):1);
        Array remaining(a.size()),obstacle,near;
        if(reserve) {obstacle.resize(a.size());near.resize(a.size());}
        if(law.captureGapCells)distance.resize(a.size());
        while(eligible) {
            ++event.gapRounds;
            for(int c:grid.owned)remaining[c]=a[c];
            for(const auto& group:groups)for(int c:group.second)remaining[c]=0.;
            if(law.guardTransport()) {
                near=gasReach(grid,remaining,true,movedDepth);
                if(law.captureGapCells)grid.copy("particle.remainingGas",remaining,1,3);
            } else if(reserve) {
                // 本轮未取出的气体、已有占位及可能注入气体的端面均按下一步可能接近的源处理。
                // 这些临时标记不参与 PLIC 测距，亦不改变物理相分数。
                for(int c:grid.owned)obstacle[c]=(remaining[c]>0. || occupied[c]>0.)?1.:0.;
                for(const auto& face:grid.faces)if(maySupplyGas(face))obstacle[face.interior()]=1.;
                if(law.captureGapCells)grid.copy({{"particle.remainingGas",remaining},
                                                 {"particle.captureObstacle",obstacle}},3);
                else grid.copy("particle.captureObstacle",obstacle,1,3);
                // 在各规范格构造 N3，再 COPY 整个正支撑可能走到的一或两圈。
                // 先测 N3(A)，再查 N(1+s)(G) 是否相交，不读取第四、第五层远程格。
                for(int c:grid.owned)
                    near[c]=(withinLayers(grid,obstacle,c,3) || (law.resolveAtWall && wallCell(grid,c)))?1.:0.;
                grid.copy("particle.captureExclusion",near,1,movedDepth);
            } else grid.copy("particle.remainingGas",remaining,1,3);
            const bool expanded=reserve || law.guardTransport();
            // 未请求预测性保护时，仅核对本端点。格心帽函数正支撑为本格，二次样条为九格。
            const int depth=law.separateSweeps()?(expanded?movedDepth:movedDepth+1):(input.quadratic()?1:0);
            if(input.cellMoments())near=faceExclusion(grid,expanded?near:remaining,depth);
            std::vector<Id> blocked;
            bool valid=true;
            for(const auto& group:groups)for(int c:group.second) {
                if((law.separateSweeps() || input.cellMoments()) &&
                   withinLayers(grid,(expanded || input.cellMoments())?near:remaining,c,depth)) {
                    blocked.push_back(group.first);
                    break;
                }
                if(!law.captureGapCells)continue;
                const double d=geometry.pointDistance(remaining,c,{0.,0.});
                if(!std::isfinite(d) || d<0.)valid=false;
                distance[c]=d;
                if(d<=reach) {blocked.push_back(group.first);break;}
            }
            if(law.captureGapCells)grid.require(valid,"Gas capture needs a finite liquid-side PLIC distance after tentative removal");
            grid.runtime.globalIdentifierUnion(blocked);
            if(blocked.empty())break;
            if(blocked.size()>eligible)throw std::runtime_error("Gas capture rejected an unknown support");
            for(const auto id:blocked)groups.erase(id);
            eligible-=blocked.size();
            event.gapRejected+=blocked.size();
            if(law.captureByAperture && eligible)excludeJoint();
        }
        if(!eligible)return {};
    }

    event.captureGroups=eligible;
    // 只对齐本次创建的稀疏格号。记录的气量和速度由唯一持有者读取。
    std::vector<Id> cells;
    for(const auto& [label,part]:groups)for(int c:part) {
        cells.push_back(grid.globalCell(c));
        if(law.byCapture)roots.emplace(c,label-1);
    }
    std::sort(cells.begin(),cells.end());
    grid.runtime.globalIdentifierUnion(cells);
    return cells;
}
}

void PlanarParticles::selectReturns(const GeometricTransport& geometry,Transfer::Event& event,
                                    Array& distance,std::vector<unsigned char>& selected) const {
    const auto& law=*input_.gasTransfer;
    const auto& occupied=volume_->next;
    const auto host=[](const Record& p) {return p.at.host();};
    // 格号为本地槽位。这里分开数触发点和触发格，随后才用标签合并成气区。命中格不必是任何点的宿主。
    std::vector<int> hits;
    Array counts(5);
    if(law.releaseGapCells) {
        distance.reserve(pending_.size());
        for(const auto& p:pending_) {
            const int c=host(p);
            const double d=geometry.pointDistance(geometry.alpha,c,{p.at.offset[0],p.at.offset[1]});
            const double reach=*law.releaseGapCells*grid_.h+.5*diameter(p.units);
            if(!(d>=0. && std::isfinite(d) && occupied[c]>0. &&
                 reach<GeometricTransport::pointBand*grid_.h))counts[0]=1.;
            else if(d<=reach) {hits.push_back(c);counts[1]+=1.;}
            distance.push_back(d);
        }
    }
    const int depth=law.guardTransport()?driftLayers(input_):2;
    if(law.releaseMinFraction || law.resolveAtWall || law.separateSweeps()) {
        Array reach;
        if(law.guardTransport())reach=gasReach(grid_,geometry.alpha,true,depth);
        if(law.separateSweeps() && input_.cellMoments())
            reach=faceExclusion(grid_,law.guardTransport()?reach:geometry.alpha,depth);
        for(int c:grid_.owned)if(occupied[c]>0.) {
            const bool dense=law.releaseMinFraction && occupied[c]>=*law.releaseMinFraction;
            const bool wall=law.resolveAtWall && wallCell(grid_,c);
            const bool guard=law.separateSweeps() && withinLayers(grid_,reach.empty()?geometry.alpha:reach,c,depth);
            if(dense || wall || guard)hits.push_back(c);
            counts[2]+=dense;
            counts[3]+=wall;
            counts[4]+=guard;
        }
    }
    if(law.releaseGapCells || law.releaseMinFraction || law.resolveAtWall || law.separateSweeps())
        grid_.runtime.globalSum(counts);
    if(counts[0])throw std::runtime_error("Gas transfer gap needs a finite liquid-side distance, threshold plus actual radius below 3h and positive endpoint occupancy");
    event.gapHits=static_cast<std::size_t>(counts[1]);
    event.denseCells=static_cast<std::size_t>(counts[2]);
    event.wallCells=static_cast<std::size_t>(counts[3]);
    event.guardCells=static_cast<std::size_t>(counts[4]);
    if(!event.selective() && !law.releaseMinDiameterCells)return;
    // 两类张量积模板的正权重都与宿主四连通，整片交回保证没有一个格同时留下两种表示。
    const auto labels=geometry.gasLabels(occupied,GeometricTransport::GasConnectivity::PositiveCells);
    std::vector<Id> keys;
    if(law.releaseMinDiameterCells) {
        Supports groups;
        if(law.byCapture) {
            // 点形函数彼此重叠时，按体积格连通会虚增单泡直径。先按未混合的代表面积判定，
            // 再把命中的点扩展到整个正占位支撑，保证同一格不会同时发生交回和保留。
            for(std::size_t k=0;k<pending_.size();++k)groups[pending_[k].captureRoot()].push_back(int(k));
            event.diameters=groupDiameters(grid_,groups,[&](int k){return pending_[k].id;},
                [&](int k){return representedFraction(pending_[k]);});
            for(const auto& [root,d]:event.diameters)if(d>=*law.releaseMinDiameterCells) {
                if(auto group=groups.find(root);group!=groups.end())
                    for(int k:group->second)keys.push_back(labels[host(pending_[k])]);
                ++event.diameterHits;
            }
        } else {
            for(int c:grid_.owned)if(occupied[c]>0.)groups[labels[c]].push_back(c);
            event.diameters=supportDiameters(grid_,occupied,groups);
            for(const auto& [label,d]:event.diameters)if(d>=*law.releaseMinDiameterCells) {
                keys.push_back(label);
                ++event.diameterHits;
            }
        }
        if(!event.selective())return;
    }
    for(const int c:hits)keys.push_back(labels[c]);
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    grid_.runtime.globalIdentifierUnion(keys);
    if(keys.empty() || keys.front()<=0)throw std::runtime_error("Missing connected occupancy label at selective gas return");
    const auto marked=[&](int c){return std::binary_search(keys.begin(),keys.end(),labels[c]);};
    if(law.separateSweeps()) {
        // 被选中的点占位也会变成解析气体。按同一可达集继续交回其它受影响的完整支撑。
        // 全域只合并新增标签，旧标签单调保留，所以非空轮数不会多于正支撑数。
        Array returned(grid_.total);
        for(;;) {
            for(int c:grid_.owned)if(labels[c])returned[c]=marked(c)?1.:0.;
            Array reach;
            if(law.guardTransport())reach=gasReach(grid_,returned,false,depth);
            else grid_.copy("particle.returnedSupport",returned,1,depth);
            if(input_.cellMoments())reach=faceExclusion(grid_,law.guardTransport()?reach:returned,depth);
            std::vector<Id> added;
            for(int c:grid_.owned)if(labels[c] && !returned[c] &&
                withinLayers(grid_,reach.empty()?returned:reach,c,depth))
                added.push_back(labels[c]);
            std::sort(added.begin(),added.end());
            added.erase(std::unique(added.begin(),added.end()),added.end());
            grid_.runtime.globalIdentifierUnion(added);
            if(added.empty())break;
            const auto old=keys.size();
            keys.insert(keys.end(),added.begin(),added.end());
            std::inplace_merge(keys.begin(),keys.begin()+old,keys.end());
            ++event.closureRounds;
        }
    }
    for(const auto& p:pending_)selected.push_back(marked(host(p)));
}

bool PlanarParticles::transferGas(GeometricTransport& geometry,Array& velocity,double begin,double end,int step,
                                  const Array* temperature,Array* viscous) {
    auto& exchange=*transfer_;
    exchange.events.clear();
    exchange.portions.clear();
    exchange.liquid.clear();
    exchange.thermalMoments.clear();
    const auto& law=*input_.gasTransfer;
    const TransferSchedule when(law,begin,end,step);
    const bool capture=when.capture,release=when.release;
    Array distance;
    std::vector<unsigned char> selected;
    Transfer::Event returns;
    if(!release && population_ && (law.releaseGapCells || law.releaseMinFraction || law.releaseMinDiameterCells ||
                                   law.resolveAtWall || law.separateSweeps()))
        selectReturns(geometry,returns,distance,selected);
    const bool selective=returns.selective();
    if(!capture && !release && !selective)return false;
    // 旧的单次时刻契约禁止把两次指定事件合并。周期筛选则明确定义在当次交回之后。
    when.check(selective);

    auto& a=geometry.alpha;
    auto& volume=*volume_;
    const int n=grid_.total;
    const double rho=grid_.model.gas.rho;
    exchange.gas.assign(n,0.);exchange.momentum.assign(2*n,0.);exchange.kinetic.assign(n,0.);
    std::size_t live=population_-(merges_?merges_->count:0);
    const auto start=[&](bool take) -> Transfer::Event& {
        auto& event=take?exchange.events.emplace_back():exchange.events.emplace_back(std::move(returns));
        event.capture=take;
        event.before=event.after=live;
        return event;
    };
    const auto observe=[&](Transfer::Event& event,const Record& p) {
        event.ids.push_back(p.id);
        event.records.insert(event.records.end(),{p.x[0],p.x[1],p.v[0],p.v[1],representedFraction(p)});
        if(merges_)event.records.push_back(diameter(p.units));
        if(law.byCapture)event.records.push_back(double(p.groupOffset));
    };
    const auto recordCell=[&](Transfer::Event& event,int c,double a0,double b0,const Pair& u0,double b1) {
        event.cells.push_back(grid_.globalCell(c));
        event.changes.insert(event.changes.end(),{a0,b0,u0[0],u0[1],a[c],b1,velocity[c],velocity[n+c],
            exchange.gas[c],exchange.momentum[c],exchange.momentum[n+c],exchange.kinetic[c]});
        if(input_.quadratic() || law.supportDisk())event.changes.push_back(exchange.liquid.empty()?0.:exchange.liquid[c]);
        if(law.resolveAtWall)event.changes.push_back(wallCell(grid_,c)?1.:0.);
    };

    bool changed=false;
    std::map<int,Math::Geometry::Point2> radial;
    const auto apply=[&](const Transfer::Event& event,bool valid) {
        grid_.require(valid,"Gas exchange needs finite carrier momentum, pure liquid support, and exactly matched occupancy");
        if(event.after==event.before)return;
        live=event.after;
        // 若本端点还要筛选气区，必须先给新混合格建立截线。旧法向不能用于新生界面。
        const bool disk=law.supportDisk() && !event.capture;
        // 圆外有只接收液体的格。后续样条捕获的支撑也不能与这些格重叠。
        if(disk && capture && input_.quadratic())
            grid_.copy({{"volume.exchangedGas",a},{"volume.exchange",exchange.gas},{"volume.liquidExchange",exchange.liquid}},3);
        else grid_.copy({{"volume.exchangedGas",a},{"volume.exchange",exchange.gas}},3);
        // exchange.gas 是整个端点的有向变化。后续捕获另一组不会抹去交回正量，
        // 第二次恢复几何时仍用同一组圆心方向，不能改成对新生气格再次拟合。
        geometry.rebuildExchanged(exchange.gas,law.supportDisk()?&radial:nullptr);
        changed=true;
    };

    if(release || selective) {
        auto& event=start(false);
        if(live) {
            std::vector<Record> retained;
            const auto before=volume.next;
            if(selective) {
                std::size_t out=0;
                for(std::size_t k=0;k<pending_.size();++k) {
                    if(!selected[k]) {retained.push_back(pending_[k]);continue;}
                    observe(event,pending_[k]);
                    if(law.releaseGapCells)event.records.push_back(distance[k]);
                    pending_[out++]=pending_[k];
                }
                pending_.resize(out);
                event.after=std::size_t(grid_.runtime.globalSum(Id(retained.size())));
            } else {
                for(const auto& p:pending_)observe(event,p);
                event.after=0;
            }
            if(event.after>=event.before)throw std::runtime_error("Gas release has no matching positive occupancy records");
            // 从已迁移的端点重算 B w 和 B w V。清空候选占位前逐格核对被交还的 SUM。
            deposit(0,DepositStage::Released);
            pending_.swap(retained);
            if(event.after)deposit(0,DepositStage::Captured);
            bool valid=true;
            if(law.supportDisk()) {
                // 先按原支撑逐格核对移除量，再允许在支撑内部做几何重分配。
                for(int c:grid_.owned) {
                    const double b=exchange.gas[c];
                    valid=valid && before[c]==volume.next[c]+b &&
                        (b==0. || (b>0. && b<=volume.maximum && a[c]==0. && volume.next[c]==0.));
                }
                grid_.require(valid,"supportDisk requires disjoint positive returned occupancy in pure liquid");
                const auto cells=remapDisks(geometry,velocity,temperature,viscous);
                exchange.liquid.assign(n,0.);
                if(temperature)exchange.thermalMoments.assign(2*n,0.);
                for(const auto& row:cells) {
                    const int c=row.cell;
                    const double b=exchange.gas[c];
                    const Pair u0{velocity[c],velocity[n+c]};
                    const Pair source{exchange.momentum[c],exchange.momentum[n+c]};
                    a[c]=exchange.gas[c]=row.gas;
                    exchange.liquid[c]=b-row.gas;
                    if(temperature) {
                        exchange.thermalMoments[c]=row.thermal[0];
                        exchange.thermalMoments[n+c]=row.thermal[1];
                    }
                    for(int d=0;d<2;++d) {
                        velocity[d*n+c]=row.velocity[d];
                        exchange.momentum[d*n+c]=row.momentum[d];
                        if(viscous)(*viscous)[d*n+c]=row.viscous[d];
                    }
                    if(row.gas>0. && row.gas<1.)
                        radial.emplace(c,Math::Geometry::Point2{row.offset[0],row.offset[1]});
                    recordCell(event,c,0.,b,u0,0.);
                    event.changes.insert(event.changes.end(),{source[0],source[1],row.offset[0],row.offset[1],row.radius});
                }
            } else for(int c:grid_.owned) {
                if(before[c]!=volume.next[c]+exchange.gas[c])valid=false;
                if(exchange.gas[c]==0.)continue;
                const double b=exchange.gas[c];
                if(a[c]!=0. || volume.next[c]!=0. || !(b>0. && b<=volume.maximum)) {valid=false;continue;}
                const Pair u0{velocity[c],velocity[n+c]};
                const double oldDensity=grid_.model.carrierDensity(0.,b),after=grid_.model.density(b);
                a[c]=b;
                for(int d=0;d<2;++d) {
                    const int k=d*n+c;
                    velocity[k]=(oldDensity*velocity[k]+exchange.momentum[k])/after;
                    valid=valid && std::isfinite(velocity[k]);
                    // 点速度先于本步载流黏性冲量形成。交回只增加混合质量，不增加这份冲量。
                    if(viscous) {
                        (*viscous)[k]*=oldDensity/after;
                        valid=valid && std::isfinite((*viscous)[k]);
                    }
                }
                recordCell(event,c,0.,b,u0,0.);
            }
            apply(event,valid);
        }
    }

    if(capture) {
        auto& event=start(true);
        std::map<int,Id> roots;
        const auto cells=captureCells(grid_,geometry,exchange.gas,exchange.liquid,volume.next,velocity,
            law.captureMaxFraction.value_or(volume.maximum),input_,event,distance,roots);
        if(cells.size()>std::size_t(std::numeric_limits<int>::max())-live ||
           lastAssigned_>std::numeric_limits<Id>::max()-Id(cells.size()))
            throw std::runtime_error("Cannot assign distinct integer IDs to the selected gas quadrature records");
        if(!cells.empty()) {
            event.after+=cells.size();
            bool valid=true;
            for(int c:grid_.owned)if(a[c]>0.) {
                const auto cell=grid_.globalCell(c);
                const auto it=std::lower_bound(cells.begin(),cells.end(),cell);
                if(it==cells.end() || *it!=cell)continue;
                const Id id=lastAssigned_+1+Id(it-cells.begin());
                const Pair x=grid_.rectilinear()?Pair{grid_.x[c],grid_.y[c]}:
                        Pair{std::fma(double(cell%grid_.width),grid_.h,grid_.left),
                             std::fma(double(cell/grid_.width),grid_.h,grid_.bottom)};
                const Pair v{velocity[c],velocity[n+c]};
                const auto at=locate(x);
                // 所有格心求积点按宿主和相对格心偏移识别，允许格心位于插值矩形的高端。
                if(!at || at->owner!=grid_.block || at->host()!=c || at->offset!=Pair{} ||
                   volume.next[c]!=0. || exchange.gas[c]!=0.) {valid=false;continue;}
                // 保留原占比和它的面积单位。原位沉积时该单位与目标格面积逐位相同，避免先乘后除破坏交接恒等式。
                int offset=0;
                if(law.byCapture) {
                    const Id first=roots.at(c);
                    const auto root=std::lower_bound(cells.begin(),cells.end(),first);
                    if(root>it || *root!=first) {valid=false;continue;}
                    offset=int(it-root);
                }
                pending_.push_back({id,x,v,*at,a[c],grid_.weight(c),1,offset});
                const double massPerLength=lineMass(pending_.back());
                valid=valid && massPerLength>0. && std::isfinite(massPerLength);
                observe(event,pending_.back());
                if(law.captureGapCells)event.records.push_back(distance[c]);
                exchange.gas[c]=-a[c];
                const double mass=-rho*a[c];
                exchange.momentum[c]=mass*v[0];exchange.momentum[n+c]=mass*v[1];
                exchange.kinetic[c]=.5*mass*(v[0]*v[0]+v[1]*v[1]);
                a[c]=0.;
            }
            grid_.require(valid,"Gas capture requires an exact canonical centre, positive representable line mass and a disjoint cell");
            deposit(0,DepositStage::Captured);
            if(input_.quadratic()) {
                // 格心二次样条的 3×3 权重是对称的。q_i 初始气量变成 (Wq)_i 的点占位。
                // 由邻格 j 到 i 的液量 W_ij(q_i-q_j) 与气体转移相反，取交接时上游液体的载流速度。
                Array before=velocity,beforeViscous;
                if(viscous) {
                    // 预测速度及其中的黏性增速取同一版给体，不能让已写回的接收格污染下一次取样。
                    beforeViscous=*viscous;
                    grid_.copy({{"particle.gasChange",exchange.gas},{"particle.beforeMapping",before,2},
                                {"particle.beforeViscous",beforeViscous,2}},1);
                } else grid_.copy({{"particle.gasChange",exchange.gas},{"particle.beforeMapping",before,2}},1);
                // 同一端点的圆盘交回可能已留下液体重映射，捕获只更新不相交的格。
                if(exchange.liquid.empty())exchange.liquid.assign(n,0.);
                if(temperature && exchange.thermalMoments.empty())exchange.thermalMoments.assign(2*n,0.);
                const auto gas=[&](int c){return exchange.gas[c]<0.?-exchange.gas[c]:0.;};
                const auto weights=Math::QuadraticSpline(0,0.).weights;
                const double liquid=grid_.model.liquid.rho;
                for(int c:grid_.owned) {
                    const double q=gas(c);
                    const Pair u0{before[c],before[n+c]};
                    double incoming=0.,outgoing=0.;
                    Pair incomingMomentum{},incomingViscous{};
                    bool touched=q>0.;
                    for(int y=-1;y<=1;++y)for(int x=-1;x<=1;++x)if(x || y) {
                        const int t=c+x+y*grid_.stride[1];
                        if(!grid_.active(t))continue;
                        const double other=gas(t);
                        if(other==0. && q==0.)continue;
                        touched=true;
                        const double w=weights[x+1]*weights[y+1];
                        const double v=w*(q-other);
                        if(q!=other && v==0.)valid=false;
                        if(temperature) {
                            // 本格点把整份气量按样条分散，同时接收邻点的气量。液体仅走二者的净反向差额。
                            const auto& t0=*temperature;
                            exchange.thermalMoments[c]+=w*(other*t0[t]-q*t0[c]);
                            exchange.thermalMoments[n+c]+=v*(v>0.?t0[t]:t0[c]);
                        }
                        if(v>0.) {
                            incoming+=v;
                            for(int d=0;d<2;++d) {
                                incomingMomentum[d]+=v*before[d*n+t];
                                if(viscous)incomingViscous[d]+=v*beforeViscous[d*n+t];
                            }
                        } else outgoing-=v;
                    }
                    if(!touched)continue;
                    const double b=volume.next[c];
                    const double left=(1.-q)-outgoing;
                    const double gain=incoming-outgoing;
                    const double err=64.*(std::numeric_limits<double>::epsilon()*(q+b+incoming+outgoing)+
                                           std::numeric_limits<double>::denorm_min());
                    valid=valid && a[c]==0. && exchange.gas[c]<=0. && b>0. && left>=0. &&
                          std::abs(q-b-gain)<=err;
                    exchange.liquid[c]=gain;
                    for(int d=0;d<2;++d) {
                        const int k=d*n+c;
                        exchange.momentum[k]+=liquid*(incomingMomentum[d]-outgoing*u0[d]);
                        velocity[k]=(left*u0[d]+incomingMomentum[d])/(1.-b);
                        valid=valid && std::isfinite(velocity[k]) && std::isfinite(exchange.momentum[k]);
                        if(viscous) {
                            (*viscous)[k]=(left*beforeViscous[k]+incomingViscous[d])/(1.-b);
                            valid=valid && std::isfinite((*viscous)[k]);
                        }
                    }
                    recordCell(event,c,q,0.,u0,b);
                }
            } else for(int c:grid_.owned)if(exchange.gas[c]<0.) {
                if(volume.next[c]!=-exchange.gas[c])valid=false;
                recordCell(event,c,-exchange.gas[c],0.,{velocity[c],velocity[n+c]},volume.next[c]);
            }
            apply(event,valid);
        }
    }
    return changed;
}

void PlanarParticles::publishTransfer(const Transfer::Event& batch,int step,double time) const {
    const auto& policy=*input_.gasTransfer;
    const bool clearance=batch.capture && policy.captureGapCells.has_value();
    const bool measured=clearance || (batch.selective() && policy.releaseGapCells);
    const bool empty=batch.before==batch.after;
    auto ids=batch.ids;
    auto data=batch.records;
    const int distanceColumn=(merges_ || policy.byCapture)?6:5;
    const int width=distanceColumn+int(measured);
    // 计数来自同一份全局候选。无转换的周期仍报告一次筛选，只须验证各块确实没有输出。
    if(empty)grid_.require(ids.empty() && data.empty() && batch.cells.empty() && batch.changes.empty(),
                           "Empty gas event has local records or cell changes");
    else grid_.runtime.routeEntities(std::vector<int>(ids.size(),-1),width,ids,data);
    std::vector<std::size_t> order(ids.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto i,auto j){return ids[i]<ids[j];});
    bool valid=true;
    if(SF::logFromThisProcess()) {
        valid=ids.size()==(batch.capture?batch.after-batch.before:batch.before-batch.after);
        for(std::size_t k=1;k<order.size();++k)valid=valid && ids[order[k-1]]!=ids[order[k]];
    }
    if(!empty)grid_.require(valid,"Gas transfer counts do not match unique endpoint records");
    auto cells=batch.cells;
    auto changes=batch.changes;
    const bool liquid=input_.quadratic() || policy.supportDisk();
    const bool disk=policy.supportDisk() && !batch.capture;
    const int fields=12+int(liquid)+int(policy.resolveAtWall)+(disk?5:0);
    if(!empty)grid_.runtime.routeEntities(std::vector<int>(cells.size(),-1),fields,cells,changes);
    std::vector<std::size_t> cellOrder(cells.size());
    std::iota(cellOrder.begin(),cellOrder.end(),std::size_t(0));
    std::sort(cellOrder.begin(),cellOrder.end(),[&](auto i,auto j){return cells[i]<cells[j];});
    if(SF::logFromThisProcess()) {
        valid=cells.empty()==ids.empty();
        for(std::size_t k=1;k<cellOrder.size();++k)valid=valid && cells[cellOrder[k-1]]!=cells[cellOrder[k]];
    }
    if(!empty)grid_.require(valid,"Duplicate or missing canonical cells in gas transfer");
    if(!SF::logFromThisProcess())return;
    std::ostringstream line;
    line<<std::setprecision(17)<<"step="<<step<<" time="<<time
        <<" action="<<(batch.capture?"capture":"release")<<" before="<<batch.before
        <<" after="<<batch.after<<" records="<<order.size()<<" cells="<<cells.size()
        <<" reason=";
    if(batch.selective()) {
        if(batch.gapHits)line<<"plicGap";
        if(batch.denseCells)line<<(batch.gapHits?"+occupancy":"occupancy");
        if(batch.wallCells)line<<((batch.gapHits || batch.denseCells)?"+wallSupport":"wallSupport");
        if(batch.guardCells) {
            if(batch.gapHits || batch.denseCells || batch.wallCells)line<<"+";
            line<<(policy.guardTransport()?"transportStencil":"splitSweep");
        }
        if(batch.diameterHits)line<<((batch.gapHits || batch.denseCells || batch.wallCells || batch.guardCells)?
                                    "+diameter":"diameter");
        if(policy.releaseMinDiameterCells)line<<" diameterHits="<<batch.diameterHits;
        if(policy.releaseMinFraction || policy.resolveAtWall || policy.separateSweeps())
            line<<" gapHits="<<batch.gapHits<<" denseCells="<<batch.denseCells;
        if(policy.resolveAtWall)line<<" wallCells="<<batch.wallCells;
        if(policy.separateSweeps())line<<" guardCells="<<batch.guardCells<<" closureRounds="<<batch.closureRounds;
    } else if(batch.capture && policy.capturePeriod)line<<"period";
    else line<<(batch.capture && policy.captureIntervalSteps?"interval":"time");
    if(clearance || (batch.capture && policy.separateSweeps()))line<<" gapRounds="<<batch.gapRounds<<" gapRejected="<<batch.gapRejected;
    if(batch.capture && policy.captureMaxDiameterCells)line<<" diameterRejected="<<batch.diameterRejected;
    if(batch.capture && policy.captureByAperture)
        line<<" captureGroups="<<batch.captureGroups<<" jointRejected="<<batch.jointRejected;
    SF::broadcast("GasTransfer ",line.str());
    for(const auto& [label,d]:batch.diameters) {
        const double limit=batch.capture?*policy.captureMaxDiameterCells:*policy.releaseMinDiameterCells;
        std::ostringstream item;
        item<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" action="<<(batch.capture?"capture":"release")
            <<" label="<<label<<" diameterH="<<d<<" limitH="<<limit
            <<" thresholdMet="<<int(batch.capture?d<=limit:d>=limit);
        if(policy.byCapture && !batch.capture)item<<" captureRoot="<<label;
        SF::broadcast("GasSupportSize ",item.str());
    }
    for(auto k:order) {
        const auto* row=data.data()+width*k;
        std::ostringstream item;
        item<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" id="<<ids[k]
            <<" x="<<row[0]<<" y="<<row[1]<<" vx="<<row[2]<<" vy="<<row[3]
            <<" representedFraction="<<row[4]<<" area="<<row[4]*(grid_.h*grid_.h);
        if(merges_)item<<" diameter="<<row[5];
        if(policy.byCapture)item<<" captureRoot="<<ids[k]-Id(row[5]);
        if(measured) {
            const double d=row[distanceColumn],radius=.5*(merges_?row[5]:input_.sphere->diameter);
            const bool near=d<GeometricTransport::pointBand*grid_.h;
            item<<" inBand="<<int(near);
            if(near)item<<" plicDistance="<<d<<" plicGap="<<d-radius;
            if(clearance)item<<" cleared="<<int(d>*policy.captureGapCells*grid_.h+radius);
            else item<<" triggered="<<int(d<=*policy.releaseGapCells*grid_.h+radius);
        }
        SF::broadcast("GasPoint ",item.str());
    }
    for(auto k:cellOrder) {
        const auto* row=changes.data()+fields*k;
        std::ostringstream item;
        item<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" cell="<<cells[k]
            <<" alpha0="<<row[0]<<" beta0="<<row[1]<<" ux0="<<row[2]<<" uy0="<<row[3]
            <<" alpha1="<<row[4]<<" beta1="<<row[5]<<" ux1="<<row[6]<<" uy1="<<row[7]
            <<" delta="<<row[8]<<" mx="<<row[9]<<" my="<<row[10]<<" kinetic="<<row[11];
        if(liquid)item<<" liquidDelta="<<row[12];
        if(batch.selective() && policy.releaseMinFraction)
            item<<" occupancyHit="<<int(row[1]>=*policy.releaseMinFraction);
        if(policy.resolveAtWall)item<<" wallCell="<<int(row[12+int(liquid)]);
        if(disk)item<<" sourceMx="<<row[fields-5]<<" sourceMy="<<row[fields-4];
        if(disk && (!policy.byCapture || row[fields-1]>0.))item<<" diskDxH="<<row[fields-3]<<" diskDyH="<<row[fields-2]<<" diskRadiusH="<<row[fields-1];
        SF::broadcast("GasTransferCell ",item.str());
    }
}
} // namespace SF::SolverAlgorithm
