/// @file SF_cartesianBox.cpp
/// @brief 按全域规范格、外面和坐标建立三维直角网格度量，核对六向邻格及共享副本。
#include "SF_cartesianBox.h"
#include "SF_cartesianRegions.h"
#include "core/state/SF_stateBundle.h"
#include "core/field/SF_field.h"
#include "core/interfaces/SF_executionRuntime.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace SF::SolverAlgorithm {
int CartesianBox::patch(const Field& mesh,int c,int axis,int side) const {
    if(internalPatch) {
        int ijk[3];
        mesh.getIJK(c,ijk[0],ijk[1],ijk[2]);
        const int next=offset[axis]+ijk[axis]-mesh.NG()+side;
        if(next>=0 && next<size[axis])return *internalPatch;
    }
    return 2*axis+(side>0);
}

// 轴格数由全域规范格与负端外面数量确定。分区切线上的坐标舍入差不能被当成一层格距。
CartesianBox cartesianBox(Field& mesh,int block,FDM::IExecutionRuntime& runtime,bool keepTopology,
                          const std::string& cellSet,std::optional<int> internalPatch) {
    const auto require=[&](bool valid,const char* message) {
        if(runtime.globalMinimum(valid?1.:0.)<.5)throw std::runtime_error(message);
    };
    using Widths=std::array<double,3>;
    const int g=mesh.NG();
    const std::array<int,3> n{mesh.NX(),mesh.NY(),mesh.NZ()};
    require(g>0 && mesh.periodic.axis<0 && n[0]>0 && n[1]>0 && n[2]>0,
            "Cartesian box binding requires nonperiodic Cartesian cells and at least one halo layer.");
    CartesianBox grid;
    grid.stride={1,mesh.MX(),mesh.MX()*mesh.MY()};
    const bool distributed=runtime.distributed();
    auto& lo=grid.origin;
    Widths hi,tol;
    lo.fill(std::numeric_limits<double>::max());
    hi.fill(std::numeric_limits<double>::lowest());
    bool valid=true;
    std::vector<std::int64_t> id(mesh.TotalSize(),-1);
    for(int k=g;k<g+n[2];++k)for(int j=g;j<g+n[1];++j)for(int i=g;i<g+n[0];++i) {
        const int c=mesh.getIdx(i,j,k);
        grid.local.push_back(c);
        if(distributed && !mesh.isGlobalDofOwner(i,j,k))continue;
        grid.owned.push_back(c);
        id[c]=0;
        const Widths x{mesh.X(i,j,k),mesh.Y(i,j,k),mesh.Z(i,j,k)};
        for(int d=0;d<3;++d) {
            valid=valid && std::isfinite(x[d]);
            lo[d]=std::min(lo[d],x[d]);
            hi[d]=std::max(hi[d],x[d]);
        }
    }
    require(valid && !grid.owned.empty(),"Each Cartesian partition needs owned cells with finite coordinates.");
    grid.count=runtime.globalSum(std::int64_t(grid.owned.size()));
    // 仅交换活动标志，不读取外层坐标。真正的物理外层保持 -1，单格薄分区也可判别相邻层。
    runtime.synchronizeIdentifiers(mesh,block,id);
    std::array<std::int64_t,3> lowFaces{};
    for(int c:grid.owned)for(int d=0;d<3;++d)
        if(id[c-grid.stride[d]]<0)++lowFaces[d];
    const Widths start{mesh.X(g,g,g),mesh.Y(g,g,g),mesh.Z(g,g,g)};
    auto& size=grid.size;
    auto& offset=grid.offset;
    // 同一批有限坐标已就绪。负下界和上界统一作逐列 MAX，格数仍用整数求和。
    std::vector<double> bounds{-lo[0],-lo[1],-lo[2],hi[0],hi[1],hi[2]};
    runtime.globalMaximum(bounds);
    for(int d=0;d<3;++d) {
        lo[d]=-bounds[d];
        hi[d]=bounds[3+d];
        const auto faces=runtime.globalSum(lowFaces[d]);
        if(faces<=0 || grid.count%faces!=0 || grid.count/faces<2 ||
           grid.count/faces>std::numeric_limits<int>::max()){valid=false;continue;}
        size[d]=int(grid.count/faces);
        const double h=grid.width[d]=(hi[d]-lo[d])/(size[d]-1);
        tol[d]=128.*std::numeric_limits<double>::epsilon()*std::max({std::abs(lo[d]),std::abs(hi[d]),h});
        if(!std::isfinite(h) || !(tol[d]<.5*h)){valid=false;continue;}
        const double first=std::round((start[d]-lo[d])/h);
        if(!(first>=0. && first<=size[d]-n[d])){valid=false;continue;}
        offset[d]=int(first);
    }
    require(valid,"Each Cartesian axis needs at least two distinct global cell centres and a resolvable positive spacing.");
    grid.h0=*std::min_element(grid.width.begin(),grid.width.end());
    for(int d=0;d<3;++d) {
        const double area=grid.width[(d+1)%3]*grid.width[(d+2)%3];
        grid.area[d]=area;
        valid=valid && area>0. && std::isfinite(area);
    }
    grid.volume=grid.area[0]*grid.width[0];
    valid=valid && grid.volume>0. && std::isfinite(grid.volume);

    for(int c:grid.local) {
        int i,j,k;
        mesh.getIJK(c,i,j,k);
        const Widths x{mesh.X(i,j,k),mesh.Y(i,j,k),mesh.Z(i,j,k)};
        const int a[]{i-g,j-g,k-g};
        for(int d=0;d<3;++d)
            valid=valid && std::abs(x[d]-std::fma(grid.width[d],offset[d]+a[d],lo[d]))<=tol[d];
    }
    const std::array<std::int64_t,3> jump{1,size[0],std::int64_t(size[0])*size[1]};
    require(valid && grid.count%size[2]==0 && grid.count/size[2]==jump[2],
            "Inconsistent Cartesian grid: cell centres, ownership or volume do not form one uniformly spaced Cartesian box.");

    // 暂借自然格号核对邻区方向和六个实边界。它只证明拓扑与坐标相符，不作为线性代数行号。
    const auto index=[&](int c) {
        int i,j,k;
        mesh.getIJK(c,i,j,k);
        return (offset[0]+(i-g))+jump[1]*(offset[1]+(j-g))+jump[2]*(offset[2]+(k-g));
    };
    std::fill(id.begin(),id.end(),-1);
    for(int c:grid.owned)id[c]=index(c);
    runtime.synchronizeIdentifiers(mesh,block,id);
    for(int c:grid.local)valid=valid && id[c]==index(c);
    for(int c:grid.owned)for(int d=0;d<3;++d) {
        const auto axisIndex=id[c]/jump[d]%size[d];
        valid=valid && id[c-grid.stride[d]]==(axisIndex==0?-1:id[c]-jump[d])
                    && id[c+grid.stride[d]]==(axisIndex==size[d]-1?-1:id[c]+jump[d]);
    }
    require(valid,"Cartesian COPY neighbourhood disagrees with Cartesian cell positions or the six physical sides.");
    if(!cellSet.empty()) {
        // 度量和自然格号必须在完整盒上建立。先区分实体与孔，再构造活动标量行，不能按活动面数反推格距。
        const auto set=mesh.getAllSets().find(cellSet);
        require(g>=3 && set!=mesh.getAllSets().end(),"3D volume binding requires the named cellSet and three halo layers.");
        auto& active=grid.active;
        active.assign(mesh.TotalSize(),0);
        for(int c:set->second) {
            if(c<0 || c>=mesh.TotalSize())valid=false;
            else active[c]=1;
        }
        const auto absent=[&](int c){return !active[c];};
        const auto holes=std::count_if(grid.owned.begin(),grid.owned.end(),absent);
        const auto excluded=runtime.globalSum(std::int64_t(holes));
        require(valid && (!excluded || (internalPatch && *internalPatch>=0 && *internalPatch<6)),
                "3D volume.sweep needs a valid cellSet and internalWall naming a noSlip boundary for excluded cells.");
        std::vector<double> marks;
        if(excluded) {
            grid.internalPatch=internalPatch;
            // 1 为活动格，2 为已知的非活动格，0 只表示尚未到达。不能把缺失的跨块副本当作固壁。
            marks.resize(mesh.TotalSize());
            for(int c:grid.owned)marks[c]=active[c]?1.:2.;
            if(distributed) {
                auto view=State::workspaceView("cartesian.cellSet",block,mesh,marks,1,State::ExchangeKind::BoxState);
                view.boxDepth=3;
                runtime.synchronizeTransient({view});
            }
        }
        for(int k=g-3;k<g+n[2]+3;++k)for(int j=g-3;j<g+n[1]+3;++j)for(int i=g-3;i<g+n[0]+3;++i) {
            const int c=mesh.getIdx(i,j,k);
            const int x=offset[0]+i-g,y=offset[1]+j-g,z=offset[2]+k-g;
            const bool box=x>=0 && x<size[0] && y>=0 && y<size[1] && z>=0 && z<size[2];
            if(excluded && box)valid=valid && (marks[c]==1. || marks[c]==2.);
            const bool fluid=box && (!excluded || marks[c]==1.);
            if(i>=g && i<g+n[0] && j>=g && j<g+n[1] && k>=g && k<g+n[2])
                valid=valid && (active[c]!=0)==fluid;
            active[c]=fluid;
        }
        require(valid,"3D cellSet disagrees on a shared cell or the three-layer box COPY lacks an interior label.");
        if(excluded) {
            auto filter=[&](std::vector<int>& rows) {
                rows.erase(std::remove_if(rows.begin(),rows.end(),absent),rows.end());
            };
            filter(grid.owned);
            filter(grid.local);
            grid.count-=excluded;
            require(!grid.owned.empty(),"Masked pressure projection needs at least one active owned row per partition.");
            // 现有压力系统只有一份全域参考。不能把互不相连的 Neumann 腔室交给同一参考行。
            CartesianRegions regions(mesh,block,runtime,grid.owned,-1,
                [&](int c){return id[c];},[&](int c){return active[c]!=0;},
                [&](int,int t,int,int){return active[t]!=0;});
            regions.propagate();
            std::int64_t roots=0;
            for(int c:grid.owned)if(regions.labels[c]==id[c]+1)++roots;
            if(runtime.globalSum(roots)!=1)
                throw std::runtime_error("Masked pressure projection needs one face-connected fluid region with a single pressure gauge.");
        }
    }
    if(keepTopology)grid.natural=std::move(id);
    return grid;
}
} // namespace SF::SolverAlgorithm
