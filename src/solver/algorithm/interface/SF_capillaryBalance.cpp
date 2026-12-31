/// @file SF_capillaryBalance.cpp
/// @brief 毛细压差的空间平衡。提供闭合支撑合力与力矩约束，以及完整内回路的环量修正。
#include "SF_planarMomentum.h"
#include "methods/math/discrete/SF_cellLoops.h"
#include "methods/math/discrete/SF_counterSweep.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace SF::SolverAlgorithm {
namespace {
using Id=std::int64_t;
/// @brief 一次面力装配的局部索引。id=2*(低端格号)+方向，域内唯一，与分块无关。
struct LoadedFace {
    Id id;
    std::size_t group;
    int slot;
    double weight;
};
/// @brief 每个规范内面独立提交的项。禁止在发送前按块压成部分和。
struct MomentTerm {
    Id id;
    std::size_t group;
    double weight,pressure;
};
/// @brief 两个方向的加权中心、平均压差和公共转动系数，分别用 h、Pa、Pa 为单位。
struct Multipliers {
    double centre[2]{},mean[2]{},rotation=0.;
    bool ready=false;
};
/// @brief 构造正规方程时的中间矩，装配结束后不再影响物理场。
struct Moments {
    double measure[2]{},weighted[2]{},force[2]{},inertia=0.,couple=0.,torque=0.;
};
// x 向合力的力臂为 −y，y 向为 +x。用两格的整数行列号求差，免去坐标相减的舍入误差。
double lever(Id face,Id root,Id width) {
    return face%2==0?double((root-1)/width-(face/2)/width):
                     double((face/2)%width-(root-1)%width);
}
}

void PlanarMomentum::balanceCirculation(const GeometricTransport& geometry) {
    const auto& a=geometry.alpha;
    // C 只作用于真实内面的闭合回路。先把规范面送到低端格持有者，再以该格东、北两条边为一行复制。
    // 这一步要读斜对角的边，只有物理面两侧的 COPY 并不够。
    if(grid_.model.usesCapillaryLoops()) {
        grid_.copyFaces({{"volume.capillaryJump",capillary_}});
        grid_.copy("volume.capillaryEdges",capillary_,3,1);
    }
    const int n=grid_.total,s=grid_.stride[1];
    const Math::CellLoops plane{1,s};
    const auto active=[&](int c){return grid_.active(c);};
    // P 取相邻四角的平均，W=h₀²/A。缺角在拓扑上删行，两次平均都保持同一个 1/4。
    if(grid_.model.usesCapillaryLoops()) {
        for(int c:grid_.owned)
            meanCirculation_[c]=plane.mean(c,capillary_.data(),capillary_.data()+n,active)/grid_.weight(c);
        if(grid_.model.capillaryBalance==FDM::ImmiscibleInput::CapillaryBalance::SubcellCirculation)
            for(int c:grid_.owned)meanCirculation_[c]*=Math::CellLoops::subcellWeight(a[c]);
    } else std::fill(meanCirculation_.begin(),meanCirculation_.end(),0.);
    if(grid_.model.pairedExchange()) {
        // 未限幅切向交换的功配对。先将规范面长乘曲率差聚回两端，再由同一回路的转置返回有向面。
        for(int c:grid_.owned)if(a[c]>0. && a[c]<1.) {
            const auto tangent=geometry.exchangeDirection(c);
            double result=0.;
            for(int d=0;d<2;++d)for(int side:{-1,1}) {
                const int t=c+side*grid_.stride[d];
                if(!grid_.active(t) || !(a[t]>0. && a[t]<1.))continue;
                const double w=Math::CounterSweep<4>::weight(a[c],a[t],true);
                result+=side*w*tangent[d]*(grid_.span(c,1-d)/grid_.h)*(geometry.curvature[t]-geometry.curvature[c]);
            }
            meanCirculation_[c]-=12.*grid_.model.sigma*result;
        }
    }
    grid_.copy("volume.meanCirculation",meanCirculation_,1,2);
    // Cᵀ 把每个角按四条边的有向符号返回。Δn/L 将回路系数还原成面压差。
    // 即使该面自身 α 无跳跃也会收到相邻环量的贡献。原始面数组的最后一次读取已在上面的格心循环完成。
    for(const auto& face:grid_.faces)if(!face.patch) {
        const int l=face.lower,d=face.axis;
        const double change=plane.transpose(l,d==0,meanCirculation_.data(),active);
        const double metric=grid_.rectilinear()?grid_.spacing(l,face.upper,d)/grid_.span(l,1-d):1.;
        capillary_[face.slot]+=metric*(change/12.);
    }
}

void PlanarMomentum::balanceClosed(const GeometricTransport& geometry,double dt) {
    balance_={};
    // 力矩的支撑和面载荷必须取同一个指示量。只有格心阶跃才需构造独立的标记列。
    // 联通标签读取规范实体及其一层面邻区，原始 alpha 在几何更新后这些值已就绪。
    Array sharp;
    if(grid_.model.surfaceTension==FDM::ImmiscibleInput::SurfaceTension::BalancedJump) {
        sharp.resize(grid_.total);
        for(int c:grid_.local)for(int s:grid_.stride)for(int t:{c-s,c,c+s})
            if(grid_.active(t))sharp[t]=grid_.model.capillaryIndicator(geometry.alpha[t]);
    }
    const auto& a=sharp.empty()?geometry.alpha:sharp;
    const double h=grid_.h;
    auto& runtime=grid_.runtime;
    // 相邻指示量为正的格即使没有重合的 PLIC 气段，共用面也只有一个压差，必须在同一支撑内处理。
    const auto label=geometry.gasLabels(a,GeometricTransport::GasConnectivity::PositiveCells);
    std::map<Id,std::size_t> index;
    for(int c:grid_.owned)if(label[c]>0)index.emplace(label[c],0);
    std::vector<Id> keys;
    for(const auto& entry:index)keys.push_back(entry.first);
    runtime.globalIdentifierUnion(keys);
    const auto n=keys.size();
    if(!n)return;
    if(n>std::size_t(std::numeric_limits<int>::max()))
        throw std::runtime_error("Too many active gas supports for ordered capillary assembly");
    for(std::size_t i=0;i<n;++i)index[keys[i]]=i;

    // 这里只 SUM 可精确表示的计数。分类、根块身份、面压差和约束系数均不作浮点归约。
    constexpr Id radix=Id(1)<<32;
    std::vector<Id> roots;
    std::vector<int> owners(n,-1);
    // 计数四列依次是正气量格、边界相邻面、根格和不在根块上的受力面。
    Array counts(4*n+1);
    for(int c:grid_.owned)if(label[c]>0) {
        const auto group=index.at(label[c]);
        ++counts[4*group];
        if(label[c]==grid_.globalCell(c)+1) {
            ++counts[4*group+2];
            owners[group]=grid_.block;
            roots.push_back(Id(group)*radix+grid_.block);
        }
    }
    std::vector<LoadedFace> loaded;
    for(const auto& face:grid_.faces) {
        if(face.patch) {
            const auto key=label[face.interior()];
            if(key>0)++counts[4*index.at(key)+1];
            else if(a[face.interior()]>0.)counts.back()=1.;
            continue;
        }
        const int l=face.lower,r=face.upper;
        const bool trace=grid_.model.curvatureTransfer==FDM::ImmiscibleInput::CurvatureTransfer::FaceTrace;
        if(a[l]==a[r] && (!trace || a[l]==0. || a[l]==1.))continue;
        const Id key=std::max(label[l],label[r]);
        double w=std::abs(grid_.model.capillaryDifference(geometry.alpha[l],geometry.alpha[r]));
        if(trace) {
            // 对两个有向势增量 u、v，|u|+|v|=max(|u+v|,|u-v|)。总跳跃可能为零而两段各有载荷。
            const double skew=geometry.capillaryTraceSkew(l,r,face.axis);
            w=std::max(w,std::abs(skew));
            if(w==0. && std::isfinite(skew))continue;
        }
        if(key<=0 || (a[l]>0. && label[l]!=key) || (a[r]>0. && label[r]!=key)
           || !(w>0. && std::isfinite(w)) || !std::isfinite(capillary_[face.slot])) {
            counts.back()=1.;
            continue;
        }
        const auto i=index.at(key);
        if(owners[i]!=grid_.block)++counts[4*i+3];
        loaded.push_back({2*grid_.globalCell(l)+face.axis,i,face.slot,w});
    }
    runtime.globalSum(counts);
    if(counts.back()!=0.)throw std::runtime_error("Invalid pressure, measure or support label for closedSupport");
    const auto boundary=[&](std::size_t i){return counts[4*i+1]>0.;};
    // 这里的面数只含需要进入约束的内域支撑。
    for(std::size_t i=0;i<n;++i) {
        if(counts[4*i+2]!=1.)throw std::runtime_error("Gas support does not have exactly one root cell");
        if(boundary(i))++balance_.boundary;
        else {
            ++balance_.interior;
            balance_.remoteFaces+=std::size_t(counts[4*i+3]);
        }
    }
    if(!balance_.interior)return;
    const bool remote=balance_.remoteFaces!=0;
    // 只有内域支撑的某张受力面确实异地时才需要根块表和双向路由。
    // 分支取全局计数，空发送者与实际贡献者必须走相同路径。
    if(remote) {
        std::sort(roots.begin(),roots.end());
        runtime.globalIdentifierUnion(roots);
        if(roots.size()!=n)throw std::runtime_error("Gas support does not have exactly one root block");
        for(std::size_t i=0;i<n;++i) {
            if(roots[i]/radix!=Id(i) || roots[i]%radix>std::numeric_limits<int>::max())
                throw std::runtime_error("Invalid root block for a gas support");
            owners[i]=int(roots[i]%radix);
        }
    }

    std::vector<MomentTerm> terms;
    std::vector<int> destinations;
    std::vector<Id> ids;
    Array values;
    // 面号始终走整数通道。组下标和源块号都在有符号 32 位范围，可无损放入记录分量。
    for(const auto& f:loaded)if(!boundary(f.group)) {
        const int owner=owners[f.group];
        if(owner==grid_.block)terms.push_back({f.id,f.group,f.weight,capillary_[f.slot]});
        else {
            ids.push_back(f.id);
            destinations.push_back(owner);
            values.insert(values.end(),{double(f.group),double(grid_.block),f.weight,capillary_[f.slot]});
        }
    }
    bool valid=true;
    std::set<std::pair<std::size_t,int>> readers;
    if(remote) {
        runtime.routeEntities(destinations,4,ids,values);
        for(std::size_t j=0;j<ids.size();++j) {
            const double* v=values.data()+4*j;
            if(!(v[0]>=0. && v[0]<double(n) && v[0]==std::floor(v[0])
               && v[1]>=0. && v[1]<=std::numeric_limits<int>::max() && v[1]==std::floor(v[1])
               && v[2]>0. && std::isfinite(v[2]) && std::isfinite(v[3]))) {valid=false;break;}
            const auto i=std::size_t(v[0]);
            if(boundary(i) || owners[i]!=grid_.block || int(v[1])==grid_.block) {valid=false;break;}
            readers.emplace(i,int(v[1]));
            terms.push_back({ids[j],i,v[2],v[3]});
        }
    }
    std::sort(terms.begin(),terms.end(),[](const auto& l,const auto& r){return l.id<r.id;});
    std::vector<Moments> moments(n);
    std::vector<Multipliers> coefficients(n);
    Id previous=-1;
    for(const auto& f:terms) {
        if(f.id<=previous)valid=false;
        previous=f.id;
        auto& m=moments[f.group];
        const int d=int(f.id%2);
        m.measure[d]+=f.weight;
        m.weighted[d]+=f.weight*lever(f.id,keys[f.group],grid_.width);
        m.force[d]+=f.pressure;
    }
    for(std::size_t i=0;i<n;++i)if(!boundary(i) && owners[i]==grid_.block) {
        const auto& m=moments[i];
        auto& b=coefficients[i];
        for(int d=0;d<2;++d) {
            if(!(m.measure[d]>0. && std::isfinite(m.measure[d]))) {valid=false;continue;}
            b.centre[d]=m.weighted[d]/m.measure[d];
            b.mean[d]=m.force[d]/m.measure[d];
            valid=valid && std::isfinite(b.centre[d]) && std::isfinite(b.mean[d]);
        }
    }
    const bool translationValid=valid;

    // 中心化后按同一顺序累加二阶矩，避免相减两个大数。只有支撑根持有者求解。
    if(translationValid)for(const auto& f:terms) {
        const double arm=lever(f.id,keys[f.group],grid_.width);
        const double r=arm-coefficients[f.group].centre[f.id%2];
        auto& m=moments[f.group];
        m.inertia+=f.weight*r*r;
        m.couple+=r*f.pressure;
        m.torque+=arm*f.pressure;
    }
    if(translationValid)for(std::size_t i=0;i<n;++i)if(!boundary(i) && owners[i]==grid_.block) {
        const auto& m=moments[i];
        auto& b=coefficients[i];
        if(counts[4*i]==1.) {
            // 一个格的四条力线全通过原点，第三条约束恒等于零。
            valid=valid && m.inertia==0. && m.couple==0. && m.torque==0.;
        } else if(m.inertia>0. && std::isfinite(m.inertia)) {
            b.rotation=m.couple/m.inertia;
            valid=valid && std::isfinite(b.rotation);
        } else valid=false;
        b.ready=true;
    }
    // 两轮矩之间没有异地依赖。出错的持有者不求未定义的转动系数，所有分区在复制前一起拒绝。
    const double error=!translationValid?2.:valid?0.:1.;
    const double failure=runtime.distributed()?runtime.globalMaximum(error):error;
    if(failure==2.)throw std::runtime_error("Invalid routed face, repeated face ID or missing force direction in closedSupport");
    if(failure==1.)throw std::runtime_error("Invalid or singular rotational constraint in closedSupport");

    // 只向有该组规范面的块 COPY 一份系数。每个面仍由原持有者计算唯一的面力。
    if(remote) {
        ids.clear();destinations.clear();values.clear();
        for(const auto& reader:readers) {
            const auto& b=coefficients[reader.first];
            ids.push_back(Id(reader.first));
            destinations.push_back(reader.second);
            values.insert(values.end(),{b.centre[0],b.centre[1],b.mean[0],b.mean[1],b.rotation});
        }
        runtime.routeEntities(destinations,5,ids,values);
        for(std::size_t j=0;j<ids.size();++j) {
            const auto i=std::size_t(ids[j]);
            if(i>=n || boundary(i) || coefficients[i].ready) {valid=false;break;}
            const double* v=values.data()+5*j;
            coefficients[i]={{v[0],v[1]},{v[2],v[3]},v[4],true};
        }
        for(const auto& f:loaded)if(!boundary(f.group) && !coefficients[f.group].ready)valid=false;
        grid_.require(valid,"Missing or duplicate capillary multipliers at a canonical face");
    }

    // 核算向量不参与物理预测。只修正尚未发布的候选，保留上次已投影面速度与原始几何。
    Array audit(7*n);
    for(std::size_t i=0;i<n;++i)if(!boundary(i) && owners[i]==grid_.block) {
        audit[7*i+4]=moments[i].force[0];
        audit[7*i+5]=moments[i].force[1];
        audit[7*i+6]=moments[i].torque;
    }
    for(const auto& face:loaded)if(!boundary(face.group)) {
        const auto& b=coefficients[face.group];
        const int d=int(face.id%2),f=face.slot;
        const double arm=lever(face.id,keys[face.group],grid_.width),r=arm-b.centre[d];
        double& p=capillary_[f];
        const double before=p;
        p-=face.weight*(b.mean[d]+r*b.rotation);
        // 比容响应的预测已包含平衡的静水压差，不可再次按自由落体增速重置。
        if(grid_.model.inverseResponse() || grid_.model.viscousDiagonal())predicted_[f]+=response_[f]*(p-before);
        else predicted_[f]=base_[f]+dt*grid_.model.gravity[d]+response_[f]*p;
        double* sum=audit.data()+7*face.group;
        sum[d]+=p;
        sum[2]+=arm*p;
        sum[3]+=(p-before)*(p-before);
    }
    runtime.globalSum(audit);
    for(double value:audit)if(!std::isfinite(value))
        throw std::runtime_error("Non-finite force moment in closedSupport capillarity");
    for(std::size_t i=0;i<n;++i) {
        const double* row=audit.data()+7*i;
        balance_.forceBefore=std::max(balance_.forceBefore,h*std::hypot(row[4],row[5]));
        balance_.torqueBefore=std::max(balance_.torqueBefore,h*h*std::abs(row[6]));
        balance_.forceAfter=std::max(balance_.forceAfter,h*std::hypot(row[0],row[1]));
        balance_.torqueAfter=std::max(balance_.torqueAfter,h*h*std::abs(row[2]));
        balance_.change=std::max(balance_.change,std::sqrt(row[3]));
    }
}
} // namespace SF::SolverAlgorithm
