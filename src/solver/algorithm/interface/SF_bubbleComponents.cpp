/// @file SF_bubbleComponents.cpp
/// @brief 由面交集或正气量支撑建立并行标签。按 PLIC 面交集积分面积、一阶矩、质量和单流体动量。
#include "SF_geometricTransport.h"
#include "SF_interfaceSamples.h"
#include "SF_planarRegions.h"
#include "core/interfaces/SF_log.h"
#include "methods/math/geometry/SF_planarCut.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <utility>
#include <cstdint>
#include <map>
#include <limits>
#include <string>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace SF::SolverAlgorithm {
namespace {
using Math::Geometry::PlanarCut;
using Math::Geometry::Point2;
using Kind=FDM::InterfacePatch::Kind;
// 日志持有者不一定持有被采样的格。只按规范格号索引注册面，保留共享面上原样发布的 h₀² 单位。
// q、气量、液量除以 areaRatio 才是相对这行控制体的比例。相邻格的这一个除数可以不同。
void sampleMetrics(std::ostream& out,const PlanarGrid& grid,std::int64_t cell) {
    if(!grid.rectilinear())return;
    const auto& faces=*grid.model.planarFaces;
    const auto i=cell%grid.width,j=cell/grid.width;
    const double dx=faces[0][i+1]-faces[0][i],dy=faces[1][j+1]-faces[1][j];
    out<<" dx="<<dx<<" dy="<<dy<<" h0="<<grid.h<<" areaRatio="<<(dx*dy)/(grid.h*grid.h);
}

struct Moments {
    double area=0.,x=0.,y=0.,u=0.,v=0.;
    double wall=0.,open=0.;
    int cells=0;
    bool adjacent=false;
};

} // namespace

bool GeometricTransport::gasConnected(const Array& a,GasConnectivity connection,int c,int t,int axis,int sign) const {
    return a[t]>0. && (connection==GasConnectivity::PositiveCells ||
           gasSection(a,c,axis,sign).overlaps(gasSection(a,t,axis,-sign)));
}

std::vector<std::int64_t> GeometricTransport::gasLabels(const Array& a,GasConnectivity connection) const {
    const auto present=[&](int c){return a[c]>0.;};
    const auto connected=[&](int c,int t,int axis,int sign) {return gasConnected(a,connection,c,t,axis,sign);};
    PlanarRegions graph(grid_,present,connected);
    graph.propagate();
    return std::move(graph.labels);
}

std::size_t GeometricTransport::selectGasSupports(GasConnectivity connection,int maxCells,
                                                  const std::function<bool(int)>& allowed,
                                                  std::map<std::int64_t,std::vector<int>>& groups) const {
    using Id=std::int64_t;
    const auto present=[&](int c){return alpha[c]>0.;};
    PlanarRegions graph(grid_,present,[&](int c,int t,int d,int side){return gasConnected(alpha,connection,c,t,d,side);});
    groups.clear();
    // 一个本地片是全域支撑的子集。已经超量或包含任一不合格格子的本地片，合并后一定仍不合格。
    struct Fragment {int cells=0;bool admissible=true,crosses=false;};
    std::map<int,Fragment> parts;
    for(int c:grid_.owned)if(graph.parent[c]>=0) {
        auto& part=parts[graph.parent[c]];
        ++part.cells;
        if(part.admissible && (part.cells>maxCells || !allowed(c)))part.admissible=false;
    }
    for(const auto& edge:graph.shared)parts.at(graph.parent[edge.first]).crosses=true;
    // 各块必须作出相同决定。0 无可行片，1 可行片均完整位于一块，2 至少一片须联合判定。
    auto& runtime=grid_.runtime;
    Id scope=0;
    for(const auto& entry:parts)if(entry.second.admissible)
        scope=std::max(scope,entry.second.crosses?Id(2):Id(1));
    if(runtime.distributed())scope=runtime.globalMaximum(scope);
    if(scope==0)return 0;
    if(scope==1) {
        for(int c:grid_.owned) {
            const int root=graph.parent[c];
            if(root>=0 && parts.at(root).admissible)groups[graph.labels[root]].push_back(c);
        }
        const auto local=Id(groups.size());
        return static_cast<std::size_t>(runtime.distributed()?runtime.globalSum(local):local);
    }

    // 有可行片跨块时，最小标签必须穿过所有片，包括不合格片。不能截去它们之后再分组。
    graph.propagate();
    Labels keys;
    for(const auto& [root,part]:parts)if(part.admissible)keys.push_back(graph.labels[root]);
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    runtime.globalIdentifierUnion(keys);
    if(keys.size()>std::size_t(std::numeric_limits<int>::max()/2))
        throw std::runtime_error("Gas capture support count exceeds the reduction range");
    // 全域键只需含至少一个可行片。该键下所有片均贡献格数和否决，包含绕经远端后回到本块的多片。
    Array counts(2*keys.size());
    for(const auto& [root,part]:parts) {
        const auto id=graph.labels[root];
        const auto it=std::lower_bound(keys.begin(),keys.end(),id);
        if(it==keys.end() || *it!=id)continue;
        const auto k=it-keys.begin();
        counts[2*k]+=part.cells;
        if(!part.admissible)counts[2*k+1]=1.;
    }
    runtime.globalSum(counts);
    std::size_t accepted=0;
    for(std::size_t i=0;i<keys.size();++i)
        if(counts[2*i]<=maxCells && counts[2*i+1]==0.)keys[accepted++]=keys[i];
    keys.resize(accepted);
    if(accepted)for(int c:grid_.owned) {
        const auto id=graph.labels[c];
        if(id && std::binary_search(keys.begin(),keys.end(),id))groups[id].push_back(c);
    }
    return accepted;
}

std::ostream& operator<<(std::ostream& out,GeometricTransport::GasIntegral value) {
    using Integral=GeometricTransport::GasIntegral;
    const double v=value.scaled;
    if(v==0. || std::abs(v)>=std::numeric_limits<double>::min()*Integral::scale)
        return out<<v/Integral::scale;
    // 例如正覆盖率 1e-316 对 1e-4 m 网格仍有正面积。先把十进制指数移出，
    // 在正规数范围打印尾数，再调整文本指数。禁止让 1e-324 m² 先在 double 中变成零。
    std::ostringstream mantissa;
    mantissa<<std::scientific<<std::setprecision(16)<<v*(1.e150/Integral::scale);
    const auto text=mantissa.str();
    const auto e=text.find('e');
    return out<<text.substr(0,e)<<'e'<<std::stoi(text.substr(e+1))-150;
}

void GeometricTransport::GasRegion::writeMoments(std::ostream& out,double rho,bool radius) const {
    out<<" area="<<GasIntegral{scaledArea}<<" mass="<<GasIntegral{rho*scaledArea}
       <<" xc="<<scaledX/scaledArea<<" yc="<<scaledY/scaledArea;
    if(radius)out<<" radius="<<std::sqrt(scaledArea/3.14159265358979323846)/GasIntegral::rootScale;
    out<<" ux="<<scaledU/scaledArea<<" uy="<<scaledV/scaledArea
       <<" mx="<<GasIntegral{rho*scaledU}<<" my="<<GasIntegral{rho*scaledV};
}

GeometricTransport::GasFrame GeometricTransport::measureGas(const Array& a,const Array& velocity,
                                                              GasConnectivity connection) const {
    const int n=grid_.total;
    auto& runtime=grid_.runtime;
    GasFrame frame;
    frame.labels=gasLabels(a,connection);
    const auto& labels=frame.labels;
    std::map<std::int64_t,Moments> local;
    for(int c:grid_.owned)if(labels[c]>0) {
        auto& m=local[labels[c]];
        // 统计的量纲积分可能小于最后一个可表示的正 double。固定二进制尺度对所有行和分区一致。
        const auto moment=a[c]==1.?Point2{0.,0.}:PlanarCut(normal_[c],normal_[n+c],a[c]).firstMoment(GasIntegral::scale);
        const double dx=grid_.span(c,0),dy=grid_.span(c,1);
        const double area=(GasIntegral::scale*a[c])*dx*dy;
        m.area+=area;
        m.x+=grid_.x[c]*area+dx*dy*dx*moment.x;
        m.y+=grid_.y[c]*area+dx*dy*dy*moment.y;
        m.u+=velocity[c]*area;
        m.v+=velocity[n+c]*area;
        ++m.cells;
        for(int side=0;side<4;++side)if(const auto* b=grid_.boundary(c,side)) {
            const auto interval=gasSection(a,c,side/2,side%2?1:-1);
            const double length=grid_.span(c,1-side/2)*interval.covered;
            if(b->kind==Kind::NoSlip || b->kind==Kind::Slip)m.wall+=length;
            else m.open+=length;
        }
    }
    // 转成有限面积泡时，两个 PLIC 气区可能占相邻格但在共同面没有正长交集。
    // 这类狭缝只保留普通 VOF。相邻判断只用已复制的轴向整数标识。
    const bool partition=connection==GasConnectivity::Aperture && grid_.model.resolvedParcels &&
                           grid_.model.resolvedParcels->connectivity==connection;
    if(partition)for(int c:grid_.owned)if(labels[c]) {
        auto& m=local.at(labels[c]);
        for(int d=0;d<2;++d)for(int sign:{-1,1}) {
            const auto other=labels[c+sign*grid_.stride[d]];
            if(other && other!=labels[c])m.adjacent=true;
        }
    }
    // 先 SUM 所有积分量，再求质心、等效圆半径及平均速度。
    std::vector<std::int64_t> keys;
    keys.reserve(local.size());
    for(const auto& item:local)keys.push_back(item.first);
    runtime.globalIdentifierUnion(keys);
    std::vector<double> values;
    const std::size_t stride=partition?9:8;
    if(keys.size()>std::size_t(std::numeric_limits<int>::max())/stride)
        throw std::runtime_error("Too many gas moments for one distributed sum");
    values.reserve(stride*keys.size());
    auto it=local.begin();
    for(const auto key:keys) {
        const Moments m=(it!=local.end() && it->first==key)?(it++)->second:Moments{};
        values.insert(values.end(),{m.area,m.x,m.y,m.u,m.v,m.wall,m.open,double(m.cells)});
        if(partition)values.push_back(m.adjacent?1.:0.);
    }
    if(!values.empty())runtime.globalSum(values);
    frame.regions.reserve(keys.size());
    for(std::size_t i=0;i<keys.size();++i) {
        const double* row=values.data()+stride*i;
        if(!(row[0]>0. && row[7]>=1. && row[7]<0x1p53) ||
           !std::all_of(row,row+stride,[](double x){return std::isfinite(x);}))
        {
            std::ostringstream error;
            error<<std::setprecision(17)<<"Invalid connected PLIC gas region label="<<keys[i]
                 <<" scaledArea="<<row[0]<<" cells="<<row[7]<<" h="<<grid_.h
                 <<". Require positive area, positive count and finite moments at integral scale 2^256";
            throw std::runtime_error(error.str());
        }
        frame.regions.push_back({keys[i],row[0],row[1],row[2],row[3],row[4],row[5],row[6],
                                 std::int64_t(row[7]),partition && row[8]>0.});
    }
    return frame;
}

void GeometricTransport::publishSplitNormals(int step,double time) {
    if(!sampleSplit_)return;
    const auto order=sampleOrder(grid_.runtime,splitKeys_,splitSamples_,splitColumns);
    constexpr const char* columns[]={"firstWall","secondWall","a0","aMid","aEnd","nx0","ny0",
        "nxRaw","nyRaw","nxMid","nyMid","q0Lo","q0Hi","g0Lo","g0Hi","q1Lo","q1Hi","g1Lo","g1Hi","used","pureGasMask"};
    static_assert(std::size(columns)==splitColumns);
    for(auto index:order) {
        const auto key=splitKeys_[index];
        const auto* p=splitSamples_.data()+index*splitColumns;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" cell="<<key/2<<" first="<<key%2;
        for(int k=0;k<splitColumns;++k) {
            if((k==5 || k==6) && (p[2]==0. || p[2]==1.))continue;
            line<<" "<<columns[k]<<"="<<p[k];
        }
        sampleMetrics(line,grid_,key/2);
        SF::broadcast("SplitNormal ",line.str());
    }
}

void GeometricTransport::publishWallSweeps(int step,double time) {
    if(!sampleWalls_)return;
    const int shear=massMoment.empty()?14:16;
    const int columns=shear+(shearMass.empty()?0:2)+(shearMoment.empty()?0:2);
    const auto order=sampleOrder(grid_.runtime,wallKeys_,wallSamples_,columns);
    // 面号随坐标正向。气相分数和法向取本次分向扫掠的给体状态，不能从步末几何反推。
    for(auto index:order) {
        const auto key=wallKeys_[index];
        const auto* p=wallSamples_.data()+index*columns;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" cell="<<key/2<<" axis="<<key%2
            <<" wall="<<int(p[0])<<" initial="<<p[1]<<" before="<<p[2]<<" after="<<p[3];
        if(grid_.model.linearTransport())line<<" fractionSlope="<<p[4];
        else if(p[2]>0. && p[2]<1.)line<<" nx="<<p[4]<<" ny="<<p[5];
        line<<" qLo="<<p[6]<<" qHi="<<p[7]<<" gasLo="<<p[8]<<" gasHi="<<p[9]
            <<" liquidLo="<<p[10]<<" liquidHi="<<p[11]<<" massLo="<<p[12]<<" massHi="<<p[13];
        if(!massMoment.empty())line<<" momentLo="<<p[14]<<" momentHi="<<p[15];
        if(!shearMass.empty())line<<" shearLo="<<p[shear]<<" shearHi="<<p[shear+1];
        if(!shearMoment.empty())line<<" shearMomentLo="<<p[shear+2]<<" shearMomentHi="<<p[shear+3];
        sampleMetrics(line,grid_,key/2);
        SF::broadcast("WallSweep ",line.str());
    }
}

void GeometricTransport::publishOpeningFlux(const Array& speed,const Array& velocity,
                                             int step,double time,double dt) const {
    // 压力开口的流向由相容投影决定。格心速度只作对照，不能据此反推边界延拓。
    const bool swept=dt>0.;
    if(swept && step%*grid_.model.openingSampleInterval!=0)return;
    const int columns=swept?8:5;
    Labels keys;
    Array values;
    for(const auto& face:grid_.faces)if(face.opening()) {
        const int c=face.interior(),d=face.axis,f=face.slot,s=face.exterior;
        const double normal=s*speed[f];
        keys.push_back(4*grid_.globalCell(c)+2*d+(s>0));
        values.insert(values.end(),{grid_.span(c,1-d),normal,s*velocity[d*grid_.total+c],
                                    velocity[(1-d)*grid_.total+c],double(face.patch->fixesTangent(normal))});
        if(swept) {
            // 带时间积分的相量由上一个端点的投影速度驱动。正号始终朝域外。
            const double area=s*grid_.h*grid_.h;
            values.insert(values.end(),{area*gas_[f],area*liquid_[f],area*massFlux[f]});
        }
    }
    if(!swept) {
        const auto n=static_cast<std::int64_t>(keys.size());
        if((grid_.runtime.distributed()?grid_.runtime.globalSum(n):n)==0)
            throw std::invalid_argument("openingFluxSamples requires active pressure or totalPressureRgh faces");
    }
    const auto order=sampleOrder(grid_.runtime,keys,values,columns);
    for(auto i:order) {
        const auto* p=values.data()+i*columns;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" cell="<<keys[i]/4
            <<" axis="<<keys[i]/2%2<<" side="<<((keys[i]%2)?1:-1)
            <<" span="<<p[0]<<" faceOut="<<p[1]<<" cellOut="<<p[2]
            <<" cellTangent="<<p[3]<<" fixesTangent="<<p[4];
        if(swept)line<<" dt="<<dt<<" gasOut="<<p[5]<<" liquidOut="<<p[6]<<" massOut="<<p[7];
        SF::broadcast("OpeningFlux ",line.str());
    }
}

void GeometricTransport::publishSweepSamples(int step,double time) {
    const auto& m=grid_.model;
    const auto& interval=departure_?m.departureSampleInterval:m.correctionSampleInterval;
    if(!interval || (step!=1 && step%*interval!=0))return;
    const int stride=massMoment.empty()?4:5;
    const bool moving=correction_ && !correction_->motion.empty();
    const bool signedMoment=m.signedPhaseSweeps() && !massMoment.empty();
    const int columns=departure_?7+4*stride:correction_->columns()+4*int(signedMoment);
    for(std::size_t sub=0;sub<sweepRows_.size();++sub) {
        auto& w=sweepRows_[sub];
        const auto order=sampleOrder(grid_.runtime,w.keys,w.samples,columns);
        for(auto i:order) {
            const auto* p=w.samples.data()+i*columns;
            std::ostringstream line;
            line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" cell="<<w.keys[i];
            if(integral_)line<<" subcycle="<<sub+1<<" subcycles="<<m.sweepSubcycles;
            line<<" old="<<p[0]<<" end="<<p[1];
            if(departure_) {
                line<<" nx="<<p[2]<<" ny="<<p[3]
                    <<" retainedX="<<p[4]<<" retainedY="<<p[5]<<" defect="<<p[6];
                sampleMetrics(line,grid_,w.keys[i]);
                p+=7;
                for(char side:{'W','E','S','N'}) {
                    line<<" out"<<side<<"="<<p[0]<<" gas"<<side<<"="<<p[1]
                        <<" liquid"<<side<<"="<<p[2]<<" mass"<<side<<"="<<p[3];
                    if(!massMoment.empty())line<<" moment"<<side<<"="<<p[4];
                    p+=stride;
                }
                SF::broadcast("Departure ",line.str());
            } else {
                if(correction_->accepted.empty())line<<" factor="<<p[2];
                else line<<" limiterPasses="<<m.limiterPasses<<" lastGasLoss="<<p[2]
                         <<" lastGasGain="<<p[moving?6:3];
                sampleMetrics(line,grid_,w.keys[i]);
                if(moving && p[0]>0. && p[0]<1.)
                    line<<" nx="<<p[3]<<" ny="<<p[4]<<" motion="<<p[5];
                p+=3;
                if(moving)p+=3;
                if(!correction_->accepted.empty())++p;
                if(m.faceOutflow()) {
                    line<<" envelopeGasLoss="<<p[0]<<" envelopeGasGain="<<p[1];
                    p+=2;
                }
                for(char side:{'W','E','S','N'}) {
                    line<<" q"<<side<<"="<<p[0]<<" other"<<side<<"="<<p[1]<<" width"<<side<<"="<<p[2];
                    p+=3;
                    if(!moving)line<<" normal"<<side<<"="<<*p++;
                    line<<" target"<<side<<"="<<p[0]<<" gas"<<side<<"="<<p[1]
                        <<" liquid"<<side<<"="<<p[2]<<" mass"<<side<<"="<<p[3];
                    p+=4;
                    if(signedMoment)line<<" moment"<<side<<"="<<*p++;
                }
                SF::broadcast("FluxCorrection ",line.str());
            }
        }
    }
    if(!integral_)return;
    auto& rows=integral_->rows;
    const int width=4+4*(stride-1);
    const auto order=sampleOrder(grid_.runtime,rows.keys,rows.samples,width);
    for(auto i:order) {
        const auto* p=rows.samples.data()+i*width;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" cell="<<rows.keys[i]
            <<" subcycles="<<m.sweepSubcycles<<" old="<<p[0]<<" end="<<p[1]
            <<" liquidCount="<<p[2]<<" referenceDensity="<<p[3];
        sampleMetrics(line,grid_,rows.keys[i]);
        p+=4;
        for(char side:{'W','E','S','N'}) {
            line<<" gas"<<side<<"="<<p[0]<<" liquid"<<side<<"="<<p[1]<<" mass"<<side<<"="<<p[2];
            if(!massMoment.empty())line<<" moment"<<side<<"="<<p[3];
            p+=stride-1;
        }
        SF::broadcast("SweepIntegral ",line.str());
    }
}

void GeometricTransport::publishBubbleComponents(const GasFrame& frame,int step,double time) const {
    if(!SF::logFromThisProcess())return;
    std::ostringstream log;
    log<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" count="<<frame.regions.size();
    SF::broadcast("GasComponents ",log.str());
    for(const auto& m:frame.regions) {
        const double rho=grid_.model.gas.rho;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" label="<<m.label
            <<" cells="<<m.cells;
        m.writeMoments(line,rho,true);
        line<<" wall="<<m.wall<<" opening="<<m.opening;
        SF::broadcast("GasComponent ",line.str());
    }
}

GeometricTransport::Labels GeometricTransport::sweptRegions(const Labels& before,const Labels& after,
                                                               const Array* change) const {
    const int n=grid_.total;
    // 分向扫掠还须保留只在中间态含气的格。非分向只有两个端点，穿越格由实际非零面量识别。
    const bool split=!grid_.model.unsplit();
    const auto present=[&](int c) {
        if(before[c] || after[c] || (split && intermediate[c]>0.) || (change && (*change)[c]!=0.))return true;
        for(int d=0;d<2;++d)if(gas_[d*n+c]!=0. || gas_[d*n+c-grid_.stride[d]]!=0.)return true;
        return false;
    };
    const auto connected=[&](int c,int t,int d,int sign) {
        return (before[c]>0 && before[c]==before[t]) || (after[c]>0 && after[c]==after[t])
            || gas_[d*n+(sign>0?c:t)]!=0.;
    };
    PlanarRegions graph(grid_,present,connected);
    graph.propagate();
    return std::move(graph.labels);
}

void GeometricTransport::publishGasBudget(const Array& initial,const Labels& before,
                                         const Labels& after,const Labels& group,const Array* change,
                                         int step,double time) const {
    using Id=std::int64_t;
    auto& runtime=grid_.runtime;
    const double reference=GasIntegral::scale*grid_.h*grid_.h;
    // 每个组都是一张闭合的离散气量收支表。内部面严格使用原来两向的气体条带，不能从混合质量反算。
    std::map<Id,std::size_t> index;
    for(int c:grid_.owned)if(group[c])index.emplace(group[c],0);
    std::vector<Id> keys;
    for(const auto& entry:index)keys.push_back(entry.first);
    runtime.globalIdentifierUnion(keys);
    if(keys.size()>std::size_t(std::numeric_limits<int>::max()))
        throw std::runtime_error("Too many time-connected gas regions for compact sampling");
    for(std::size_t i=0;i<keys.size();++i)index[keys[i]]=i;
    // 事件表在各区同时生效。复用同一次 SUM，未发生事件的步保持原来八列。
    const int columns=change?11:8;
    Array sums(columns*keys.size()+1);
    std::vector<Id> roots;
    Array slots;
    for(int c:grid_.owned)if(group[c]) {
        const auto i=index.at(group[c]);
        auto* b=sums.data()+columns*i;
        const double cell=GasIntegral::scale*grid_.span(c,0)*grid_.span(c,1);
        b[0]+=initial[c]*cell;
        b[1]+=alpha[c]*cell;
        const Id id=grid_.globalCell(c);
        // 根格只出现一次。低位 0/1 表明是步首/步末，真实标签留在 64 位整数通道。
        if(before[c]==id+1) {roots.push_back(2*id);slots.push_back(double(i));}
        if(after[c]==id+1) {roots.push_back(2*id+1);slots.push_back(double(i));}
        double net=0.;
        for(int d=0;d<2;++d)for(int sign:{-1,1}) {
            const int t=c+sign*grid_.stride[d];
            const double out=gasOut(c,d,sign)*reference;
            net+=out;
            if(out==0.)continue;
            if(grid_.active(t)) {
                if(group[t]!=group[c])sums.back()=1.;
                if(sign>0)b[6]+=std::abs(out);
            } else if(out>0.)b[3]+=out;
            else b[2]-=out;
        }
        // 同一端点先交回后捕获，新交回的格不再捕获。各格只有一种符号。
        const double source=change?(*change)[c]*cell:0.;
        if(source!=0.) {
            if(source>0.)b[8]+=source;
            else b[9]-=source;
            ++b[10];
        }
        const double defect=(alpha[c]-initial[c])*cell+net-source;
        b[4]+=defect;
        b[5]+=std::abs(defect);
        ++b[7];
    }
    runtime.globalSum(sums);
    if(sums.back()!=0. || !std::all_of(sums.begin(),sums.end(),[](double v){return std::isfinite(v);}))
        throw std::runtime_error("Unpaired internal gas sweep or non-finite area in a one-step gas budget");

    // 只向日志持有者发送成员的标识与行下标。积分和连通判定已在分布式网格上完成。
    if(runtime.distributed())runtime.routeEntities(std::vector<int>(roots.size(),-1),1,roots,slots);
    std::vector<std::array<std::vector<Id>,2>> members;
    bool valid=true;
    if(SF::logFromThisProcess()) {
        members.resize(keys.size());
        for(std::size_t j=0;j<roots.size();++j) {
            if(!(slots[j]>=0. && slots[j]<double(keys.size()) && slots[j]==std::floor(slots[j]))) {
                valid=false;break;
            }
            members[std::size_t(slots[j])][roots[j]%2].push_back(roots[j]/2+1);
        }
        for(std::size_t i=0;i<keys.size();++i)for(int side:{0,1}) {
            auto& labels=members[i][side];
            std::sort(labels.begin(),labels.end());
            valid=valid && (labels.empty()==(sums[columns*i+side]==0.))
                && std::adjacent_find(labels.begin(),labels.end())==labels.end();
        }
    }
    grid_.require(valid,"Missing, repeated or invalid gas component in one-step budget");
    if(!SF::logFromThisProcess())return;
    std::ostringstream header;
    header<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" count="<<keys.size();
    SF::broadcast("GasBudgets ",header.str());
    for(std::size_t i=0;i<keys.size();++i) {
        const auto* b=sums.data()+columns*i;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" region="<<keys[i]<<" cells="<<b[7];
        for(int side:{0,1}) {
            const auto& labels=members[i][side];
            line<<(side==0?" before=":" after=");
            if(labels.empty())line<<'-';
            for(std::size_t j=0;j<labels.size();++j)line<<(j?",":"")<<labels[j];
        }
        line<<" oldArea="<<GasIntegral{b[0]}<<" newArea="<<GasIntegral{b[1]}
            <<" gasIn="<<GasIntegral{b[2]}<<" gasOut="<<GasIntegral{b[3]}
            <<" defect="<<GasIntegral{b[4]}<<" defectL1="<<GasIntegral{b[5]}<<" internalSweep="<<GasIntegral{b[6]};
        if(change)line<<" fromPoints="<<GasIntegral{b[8]}<<" toPoints="<<GasIntegral{b[9]}
                      <<" transferCells="<<b[10];
        SF::broadcast("GasBudget ",line.str());
    }
}

} // namespace SF::SolverAlgorithm
