/// @file SF_spatialBalance.cpp
/// @brief 在规范面压差上约束每个闭合三维毛细支撑的合力与力矩，保持压力响应与物性不变。
#include "SF_volumeSpace.h"
#include "solver/algorithm/pressure/SF_cartesianRegions.h"
#include "methods/math/discrete/SF_binary64Sum.h"
#include "methods/math/discrete/SF_smallSPD.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace SF::SolverAlgorithm {
namespace {
using Vec=std::array<double,3>;
using Mat=std::array<Vec,3>;
using Index=std::array<int,3>;
using Id=std::int64_t;
struct Load {
    std::size_t slot;
    int axis;
    Vec arm; ///< (面心−组参考格心) × 正向单位矢，长度以 h 为单位。沿法向半格不影响结果。
    double weight;
};
struct Support {
    Index root;
    std::array<bool,3> rotation{};
    std::vector<Load> loads;
    std::vector<int> mixed;
    Mat centre{};
    Vec translation{},spin{};
    bool open=false;
};

/// 每个闭合组的本地面只累加一次，按全域同序分批 SUM，单批内存不随气泡总数增长。
template<std::size_t N,class Accumulate,class Finish>
void groupSums(FDM::IExecutionRuntime& runtime,std::vector<Support>& groups,
               Accumulate accumulate,Finish finish) {
    std::vector<double> buffer,digits;
    for(std::size_t base=0;base<groups.size();base+=32) {
        const auto end=std::min(base+32,groups.size());
        buffer.clear();
        for(auto j=base;j<end;++j)if(!groups[j].open) {
            std::array<Math::Binary64Sum,N> sums{};
            accumulate(groups[j],sums);
            for(const auto& sum:sums) {
                sum.encode(digits);
                buffer.insert(buffer.end(),digits.begin(),digits.end());
            }
        }
        if(buffer.empty())continue;
        runtime.globalSum(buffer);
        auto it=buffer.begin();
        for(auto j=base;j<end;++j)if(!groups[j].open) {
            std::array<double,N> result;
            for(double& x:result) {
                std::copy_n(it,digits.size(),digits.begin());
                it+=digits.size();
                x=Math::Binary64Sum::decode(digits);
            }
            finish(groups[j],result);
        }
    }
}

Vec centred(const Load& f,const Mat& centre) {
    Vec arm=f.arm;
    for(int k=0;k<3;++k)arm[k]-=centre[f.axis][k];
    return arm;
}
} // namespace

void SpatialVolume::balanceClosed(const Array& a,const Array* paired) {
    const auto positive=[&](int c){return model_.capillaryIndicator(a[c])>0.;};
    CartesianRegions regions(mesh_,a_.blockId,runtime_,grid_.owned,-1,
        [&](int c){return grid_.natural[c];},positive,
        [&](int,int t,int,int){return grid_.active[t] && positive(t);});
    regions.propagate();
    const auto& label=regions.labels;
    std::vector<Id> keys;
    for(int c:grid_.owned)if(label[c]==grid_.natural[c]+1)keys.push_back(label[c]);
    std::sort(keys.begin(),keys.end());
    runtime_.globalIdentifierUnion(keys);
    if(keys.empty())return;
    const auto group=[&](int c) {
        const auto it=std::lower_bound(keys.begin(),keys.end(),label[c]);
        if(it==keys.end() || *it!=label[c])throw std::runtime_error("Missing positive 3D capillary region owner");
        return std::size_t(it-keys.begin());
    };
    std::vector<Support> groups(keys.size());
    Array span(4*keys.size());
    for(std::size_t j=0;j<keys.size();++j) {
        Id q=keys[j]-1;
        for(int d=0;d<3;++d) {
            groups[j].root[d]=int(q%grid_.size[d]);
            q/=grid_.size[d];
        }
    }
    for(int c:grid_.owned)if(label[c]) {
        const auto j=group(c);
        const auto x=index(c);
        for(int d=0;d<3;++d) {
            if(x[d]!=groups[j].root[d])span[4*j+d]=1.;
            if(!grid_.active[c-grid_.stride[d]] || !grid_.active[c+grid_.stride[d]])span[4*j+3]=1.;
        }
        if(paired && mixed(a[c]))groups[j].mixed.push_back(c);
    }
    runtime_.globalMaximum(span);
    for(std::size_t j=0;j<keys.size();++j) {
        auto& g=groups[j];
        g.open=span[4*j+3]!=0.;
        if(g.open) {++ledger_.boundaryGroups;continue;}
        ++ledger_.closedGroups;
        // 正支撑的每条格线都有非零端跳。沿轴 d 转动能做功，当且仅当某个横向坐标有跨度。
        int active=0;
        for(int d=0;d<3;++d) {
            g.rotation[d]=span[4*j+(d+1)%3] || span[4*j+(d+2)%3];
            active+=g.rotation[d];
        }
        if(!active)++ledger_.singleGroups;
        if(active==2)++ledger_.lineGroups;
    }
    if(!ledger_.closedGroups)return;
    for(const auto& f:projection_.faces())if(!f.exterior) {
        const double w=std::abs(model_.capillaryDifference(a[f.lower],a[f.upper]));
        if(w==0.)continue;
        const int c=positive(f.lower)?f.lower:f.upper;
        auto& g=groups[group(c)];
        if(g.open)continue;
        const int d=f.axis,u=(d+1)%3,v=(d+2)%3;
        const auto x=index(c);
        Vec arm{};
        arm[u]=x[v]-g.root[v];
        arm[v]=g.root[u]-x[u];
        g.loads.push_back({f.slot,d,arm,w});
    }
    groupSums<13>(runtime_,groups,[&](const Support& g,auto& sum) {
        sum[12].add(double(g.loads.size()));
        for(const auto& f:g.loads) {
            const int d=f.axis;
            sum[d].add(f.weight);
            sum[d+3].add(capillary_[f.slot]);
            for(int k=0;k<2;++k)sum[6+2*d+k].add(f.weight*f.arm[(d+1+k)%3]);
        }
    },[&](Support& g,const auto& s) {
        ledger_.closedFaces+=s[12];
        ledger_.closedForce0=std::max(ledger_.closedForce0,h_*h_*std::hypot(s[3],s[4],s[5]));
        for(int d=0;d<3;++d) {
            if(!(s[d]>0.))throw std::runtime_error("Closed 3D capillary support needs a positive face measure on each axis");
            g.translation[d]=s[3+d]/s[d];
            for(int k=0;k<2;++k)g.centre[d][(d+1+k)%3]=s[6+2*d+k]/s[d];
        }
    });
    // 内部混合格恰有四条完整方回路。每条环量的合力为零，关于法轴的矩为 2。
    // 由此可在 CᵀPᵀ/12 真正回面前将配对项的矩分给来源组，即使两个组的回路重叠。
    const auto addTorque=[&](const Support& g,Math::Binary64Sum* sum) {
        if(paired)for(int c:g.mixed)for(int d=0;d<3;++d)
            sum[(d+2)%3].add((*paired)[d*n_+c]/6.);
    };
    const double volume=h_*h_*h_;
    groupSums<12>(runtime_,groups,[&](const Support& g,auto& sum) {
        for(const auto& f:g.loads) {
            const auto b=centred(f,g.centre);
            for(int d=0;d<3;++d) {
                for(int k=0;k<=d;++k)sum[d*(d+1)/2+k].add(f.weight*b[d]*b[k]);
                sum[6+d].add(b[d]*capillary_[f.slot]);
                sum[9+d].add(f.arm[d]*capillary_[f.slot]);
            }
        }
        addTorque(g,sum.data()+6);
        addTorque(g,sum.data()+9);
    },[&](Support& g,const auto& s) {
        Mat inertia{};
        Vec moment{};
        for(int d=0;d<3;++d) {
            for(int k=0;k<=d;++k)inertia[d][k]=s[d*(d+1)/2+k];
            moment[d]=s[6+d];
            if(!g.rotation[d] && moment[d]!=0.)
                throw std::runtime_error("3D capillary torque has no transverse lever arm");
        }
        g.spin=Math::solveSmallSPD(inertia,moment,g.rotation);
        ledger_.closedTorque0=std::max(ledger_.closedTorque0,volume*std::hypot(s[9],s[10],s[11]));
    });
    double peak=0.;
    groupSums<6>(runtime_,groups,[&](const Support& g,auto& sum) {
        for(const auto& f:g.loads) {
            const auto b=centred(f,g.centre);
            double multiplier=g.translation[f.axis];
            for(int k=0;k<3;++k)multiplier=std::fma(b[k],g.spin[k],multiplier);
            double& jump=capillary_[f.slot];
            const double before=jump;
            jump=std::fma(-f.weight,multiplier,before);
            peak=std::max(peak,std::abs(jump-before));
            sum[f.axis].add(jump);
            for(int k=0;k<3;++k)sum[k+3].add(f.arm[k]*jump);
        }
        addTorque(g,sum.data()+3);
    },[&](const Support&,const auto& s) {
        ledger_.closedForce1=std::max(ledger_.closedForce1,h_*h_*std::hypot(s[0],s[1],s[2]));
        ledger_.closedTorque1=std::max(ledger_.closedTorque1,volume*std::hypot(s[3],s[4],s[5]));
    });
    ledger_.jumpCorrectionMax=runtime_.globalMaximum(peak);
}
} // namespace SF::SolverAlgorithm
