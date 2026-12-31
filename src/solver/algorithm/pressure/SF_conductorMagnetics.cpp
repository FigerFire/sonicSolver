/// @file SF_conductorMagnetics.cpp
/// @brief 常磁导率导体的三维磁静力约束。由规范电流求面磁矢势，用唯一棱旋度闭合安培、磁通和能量收支。
#include "SF_conductorCurrent.h"
#include "SF_faceProjection.h"
#include "core/config/types/SF_electric.h"
#include "core/interfaces/SF_log.h"
#include "core/state/SF_stateBundle.h"
#include "methods/math/frame/SF_vector.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace SF::SolverAlgorithm {
namespace {
using Array=std::vector<double>;
using Parameters=FDM::ElectricInput::SelfField;
using Projection=Pressure::FaceProjection;
using Math::Vector3;

void require(FDM::IExecutionRuntime& runtime,bool valid,const char* message) {
    if(runtime.globalMinimum(valid?1.:0.)<.5)throw std::runtime_error(message);
}

enum {Magnetic,Current,Gauge,ForceX,ForceY,ForceZ};

// 以 d 向正面为槽的主位置，s=0 是负面、s=1 是正面。两侧量都按正轴定向。
std::size_t face(const CartesianBox& grid,std::size_t n,int c,int d,int s) {
    return d*n+c-(s?0:grid.stride[d]);
}

// 三个面对均值各有一个法向 Neumann 方向。三个半差全为 Dirichlet，复用同一行图和分解。
// 对每组变换，常系数交错拉普拉斯与取均值或半差严格交换，不需要插值 J 或另设散度清理。
Array solveFaces(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const CartesianBox& grid,
                 const Array& current,const Parameters& self,std::array<std::unique_ptr<Projection>,4>& sessions,
                 bool flow,double& maxPair,double& maxResidual) {
    const std::size_t n=mesh.TotalSize();
    auto ratios=grid.width;
    for(double& h:ratios)h/=grid.h0;
    Array zero(3*n),response(3*n),source(n),corrected,solution(n),means(3*n),potential(3*n);
    bool valid=true;
    for(int family=0;family<=3;++family) {
        const bool difference=family==3;
        // 各族边界与自由度分量不同。流动时保留同一族的矩阵会话，单次固定导体算完即释放。
        auto& handle=sessions[family];
        if(!handle)handle=std::make_unique<Projection>(mesh,block,runtime,grid.owned,self.linear,
            LinearAlgebra::GlobalDofSpace::MagneticProjection,-1,0.,ratios,family,
            flow?State::ExchangeKind::BoxState:State::ExchangeKind::State);
        auto& projection=*handle;
        for(const auto& f:projection.faces()) {
            const bool fixedFlux=f.exterior && family==f.axis;
            const double r=fixedFlux?0.:(f.exterior?2.:1.)/(self.permeability*grid.width[f.axis]);
            valid=valid && (fixedFlux || (r>0. && std::isfinite(r)));
            response[f.slot]=r;
        }
        require(runtime,valid,"Magnetic projection needs a representable positive inverse permeability over each active distance.");
        runtime.synchronizeTransient({State::workspaceView("magnetic.response",block,mesh,response,3,
                                     State::ExchangeKind::CanonicalFaceCoefficient,State::FieldLocation::Face)});
        for(int d=difference?0:family;d<(difference?3:family+1);++d) {
            for(int c:grid.owned) {
                const double high=current[face(grid,n,c,d,1)],low=current[face(grid,n,c,d,0)];
                source[c]=.5*high+(difference?-.5:.5)*low;
                solution[c]=difference?0.:self.initial[d];
            }
            const double residual=projection.solve(zero,response,solution,corrected,{},
                                                   Projection::VolumeSource{source,grid.h0})/grid.h0;
            valid=valid && std::isfinite(residual);
            maxResidual=std::max(maxResidual,residual);
            if(!difference) {
                std::copy(solution.begin(),solution.end(),means.begin()+d*n);
                continue;
            }
            // 规范面只取低侧格的 a+b，负端外面才取高侧格的 a-b。另一预测仅检验配对误差。
            for(const auto& f:projection.faces())if(f.axis==d) {
                const double value=f.exterior<0?means[d*n+f.upper]-solution[f.upper]:
                                                means[d*n+f.lower]+solution[f.lower];
                potential[f.slot]=value;
                valid=valid && std::isfinite(value);
                if(!f.exterior) {
                    const double defect=value-(means[d*n+f.upper]-solution[f.upper]);
                    valid=valid && std::isfinite(defect);
                    maxPair=std::max(maxPair,std::abs(defect));
                }
            }
        }
        if(!flow)handle.reset();
    }
    require(runtime,valid,"Non-finite transformed magnetic balance, face potential or paired reconstruction.");
    runtime.synchronizeTransient({State::workspaceView("magnetic.facePotential",block,mesh,potential,3,
                                 State::ExchangeKind::CanonicalFaceFlux,State::FieldLocation::Face)});
    return potential;
}

// 棱沿 d，另外两个标号依次对应 (d+1)%3、(d+2)%3 的低端 0 或高端 1。
std::size_t edge(std::size_t n,int c,int d,int u,int v) {
    return (4*d+2*u+v)*n+c;
}

// 面上切向 A 和边界法向 B 都为零。在壁面到最近采样点的半格上直接取正向差分。
double derivative(const CartesianBox& grid,int c,int axis,int high,const double* centre) {
    const int shift=(high?1:-1)*grid.stride[axis];
    const double change=grid.natural[c+shift]<0?-2.*(*centre):centre[shift]-*centre;
    return (high?change:-change)/grid.width[axis];
}

Array curlOnEdges(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                  const CartesianBox& grid,const Array& potential) {
    const std::size_t n=mesh.TotalSize();
    // 一次格 COPY 给每个正交邻居全部六面。每条棱由横向两轴同时偏低的格持有，低壁处取域内格。
    Array sides(6*n),edges(12*n);
    for(int c:grid.owned)for(int d=0;d<3;++d)for(int s=0;s<2;++s)
        sides[(2*d+s)*n+c]=potential[face(grid,n,c,d,s)];
    runtime.synchronizeTransient({State::workspaceView("magnetic.sides",block,mesh,sides,6)});
    const auto copy=[&](){runtime.synchronizeTransient({State::workspaceView("magnetic.edges",block,mesh,edges,12)});};
    for(int c:grid.owned)for(int d=0;d<3;++d) {
        const int j=(d+1)%3,k=(d+2)%3;
        for(int u=grid.natural[c-grid.stride[j]]>=0;u<2;++u)
            for(int v=grid.natural[c-grid.stride[k]]>=0;v<2;++v)
                edges[edge(n,c,d,u,v)]=derivative(grid,c,j,u,&sides[(2*k+v)*n+c])
                                      -derivative(grid,c,k,v,&sides[(2*j+u)*n+c]);
    }
    // 分两次正交转送同一个数值，使四块交界也不依赖对角 halo。第三次发布供顶点散度读取。
    copy();
    for(int c:grid.owned)for(int d=0;d<3;++d) {
        const int j=(d+1)%3,k=(d+2)%3,lower=c-grid.stride[j];
        if(grid.natural[lower]>=0)for(int v=grid.natural[c-grid.stride[k]]>=0;v<2;++v)
            edges[edge(n,c,d,0,v)]=edges[edge(n,lower,d,1,v)];
    }
    copy();
    for(int c:grid.owned)for(int d=0;d<3;++d) {
        const int lower=c-grid.stride[(d+2)%3];
        if(grid.natural[lower]>=0)for(int u=0;u<2;++u)
            edges[edge(n,c,d,u,0)]=edges[edge(n,lower,d,u,1)];
    }
    copy();
    return edges;
}

// 可选的小网格证据。只由规范格发出，使用与输出文件顺序、分区编号均无关的全域自然格号。
void publishSamples(FDM::IExecutionRuntime& runtime,const CartesianBox& grid,std::size_t n,
                    const Array& current,const Array& potential,const Array& edges,int step,double time,bool flow) {
    constexpr int width=24;
    std::vector<std::int64_t> keys;
    Array data;
    for(int c:grid.owned) {
        keys.push_back(grid.natural[c]);
        for(const auto* values:{&current,&potential})
            for(int d=0;d<3;++d)for(int s=0;s<2;++s)data.push_back((*values)[face(grid,n,c,d,s)]);
        for(int e=0;e<12;++e)data.push_back(edges[e*n+c]);
    }
    if(runtime.distributed())runtime.routeEntities(std::vector<int>(keys.size(),-1),width,keys,data);
    if(!SF::logFromThisProcess())return;
    std::vector<std::size_t> order(keys.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto a,auto b){return keys[a]<keys[b];});
    for(auto i:order) {
        std::ostringstream s;
        const double* p=data.data()+width*i;
        s<<std::setprecision(17);
        if(flow)s<<"step="<<step<<" time="<<time<<" ";
        s<<"cell="<<keys[i];
        for(char name:{'J','A'})for(int d=0;d<3;++d)for(char side:{'m','p'})
            s<<" "<<name<<d<<side<<"="<<*p++;
        for(int d=0;d<3;++d)for(int u=0;u<2;++u)for(int v=0;v<2;++v)
            s<<" B"<<d<<u<<v<<"="<<*p++;
        SF::broadcast("StaggeredMagnetic ",s.str());
    }
}
} // namespace

SpatialMagnetic::SpatialMagnetic(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                                     const FDM::ElectricInput& input,const CartesianBox& grid)
    :mesh_(mesh),block_(block),runtime_(runtime),input_(input),grid_(grid) {
    require(runtime_,input.selfField && !grid.owned.empty() && grid.natural.size()==std::size_t(mesh.TotalSize()),
            "Magnetic balance needs a self-field model and the complete 3D topology of the same current projection.");
}

void SpatialMagnetic::solve(const Array& current) {
    ready_=false;
    auto& runtime=runtime_;
    const auto& grid=grid_;
    const std::size_t n=mesh_.TotalSize();
    require(runtime,current.size()==3*n,"Magnetic balance needs all three oriented currents from the same charge solve.");
    const auto& self=*input_.selfField;
    const double mu=self.permeability;
    double maxPair=0.,maxResidual=0.;
    auto potential=solveFaces(mesh_,block_,runtime,grid,current,self,sessions_,!input_.conductor,maxPair,maxResidual);
    auto edges=curlOnEdges(mesh_,block_,runtime,grid,potential);

    // 与原面算子相容的加权内积。每个 J·A 面向相邻格各分一半，每条 B² 棱各分四分之一。
    auto& sums=sums_;
    sums.assign(6,0.);
    auto& products=products_;
    products.resize(10*n);
    double maxDivA=0.,maxDivB=0.,maxAmpere=0.;
    bool valid=true;
    for(int c:grid.owned) {
        Vector3 jCell,b;
        double divA=0.,magnetic=0.,work=0.;
        for(int d=0;d<3;++d) {
            const int j=(d+1)%3,k=(d+2)%3;
            const auto low=face(grid,n,c,d,0),high=face(grid,n,c,d,1);
            jCell[d]=.5*current[low]+.5*current[high];
            products[d*n+c]=.5*potential[low]+.5*potential[high];
            divA+=(potential[high]-potential[low])/grid.width[d];
            b[d]=0.;
            for(int u=0;u<2;++u)for(int v=0;v<2;++v) {
                const double field=edges[edge(n,c,d,u,v)];
                b[d]+=.25*field;
                magnetic+=.125*(field/mu)*field;
            }
            products[(3+d)*n+c]=b[d];
            for(int s=0;s<2;++s) {
                const auto f=s?high:low;
                work+=.25*potential[f]*current[f];
                if(!s && grid.natural[c-grid.stride[d]]>=0)continue; // 内面残差只由低侧格报告一次。
                const double curl=(edges[edge(n,c,k,s,1)]-edges[edge(n,c,k,s,0)])/grid.width[j]
                                 -(edges[edge(n,c,j,1,s)]-edges[edge(n,c,j,0,s)])/grid.width[k];
                const double error=curl/mu-current[f];
                valid=valid && std::isfinite(error);
                maxAmpere=std::max(maxAmpere,std::abs(error));
            }
        }
        maxDivA=std::max(maxDivA,std::abs(divA));
        for(int x=grid.natural[c-grid.stride[0]]>=0;x<2;++x)
            for(int y=grid.natural[c-grid.stride[1]]>=0;y<2;++y)
                for(int z=grid.natural[c-grid.stride[2]]>=0;z<2;++z) {
                    const double divB=derivative(grid,c,0,x,&edges[edge(n,c,0,y,z)])
                                     +derivative(grid,c,1,y,&edges[edge(n,c,1,z,x)])
                                     +derivative(grid,c,2,z,&edges[edge(n,c,2,x,y)]);
                    valid=valid && std::isfinite(divB);
                    maxDivB=std::max(maxDivB,std::abs(divB));
                }
        const Vector3 force=Math::cross(jCell,b);
        for(int d=0;d<3;++d) {
            products[(6+d)*n+c]=force[d];
            sums[ForceX+d]+=grid.volume*force[d];
        }
        products[9*n+c]=magnetic;
        sums[Magnetic]+=grid.volume*magnetic;
        sums[Current]+=grid.volume*work;
        sums[Gauge]+=.5*grid.volume*(divA/mu)*divA;
        for(int i=0;i<10;++i)valid=valid && std::isfinite(products[i*n+c]);
    }
    valid=runtime.globalSumWithValidity(sums,valid);
    for(double value:sums)valid=valid && std::isfinite(value);
    const double defect=sums[Current]-sums[Magnetic]-sums[Gauge];
    if(!valid || !std::isfinite(defect))
        throw std::runtime_error("Non-finite self-field, divergence, Ampere error, force or magnetic energy.");
    // 面配对差只供末尾的预算报告，等顶点、格心和安培误差全部就绪后共享一次 MAX。
    maxima_={maxPair,maxDivA,maxDivB,maxAmpere,maxResidual};
    runtime.globalMaximum(maxima_);
    auto published=State::workspaceView("magnetic.products",block_,mesh_,products,10,
        input_.conductor?State::ExchangeKind::State:State::ExchangeKind::BoxState);
    if(!input_.conductor)published.boxDepth=1;
    runtime.synchronizeTransient({published});
    if(self.staggeredSamples) {
        faces_=std::move(potential);
        edges_=std::move(edges);
    }
    ready_=true;
}

double SpatialMagnetic::induction(int cell,int axis) const {
    const int n=mesh_.TotalSize();
    if(!ready_ || cell<0 || cell>=n || axis<0 || axis>2)
        throw std::logic_error("3D motional current needs a solved self-field on this cell and axis");
    return products_[(3+axis)*std::size_t(n)+cell];
}

void SpatialMagnetic::publish(State::StateBundle& state,const Array& current,int step,double time) const {
    if(!ready_)throw std::logic_error("Cannot publish an unsolved magnetic endpoint");
    auto& mesh=mesh_;
    auto& runtime=runtime_;
    const int block=block_;
    const auto& grid=grid_;
    const std::size_t n=mesh.TotalSize();
    const auto& self=*input_.selfField;
    const auto& products=products_;
    const auto& sums=sums_;
    const double defect=sums[Current]-sums[Magnetic]-sums[Gauge];
    const auto maxPair=maxima_[0],maxDivA=maxima_[1],maxDivB=maxima_[2],maxAmpere=maxima_[3],maxResidual=maxima_[4];

    // 所有输出视图就绪后才发布。自场与外场分开，端点候选在提交前不写回。
    std::array<State::DistributedFieldView*,4> output{};
    const char* names[]={"magneticVectorPotential","selfMagneticInduction","selfLorentzForce","magneticEnergyDensity"};
    for(int i=0;i<4;++i)
        for(auto* v:state.distributed.select(names[i],State::HaloSyncStage::None))
            if(v->blockId==block && v->geometry==&mesh && v->location==State::FieldLocation::Cell &&
               v->components==(i==3?1:3) && v->write)output[i]=v;
    require(runtime,std::all_of(output.begin(),output.end(),[](auto* v){return v!=nullptr;}),
            "Magnetic balance requires registered vector potential, self-induction, self-force and scalar magnetic energy density.");
    for(int c:grid.local)for(int i=0;i<4;++i)for(int d=0;d<output[i]->components;++d)
        output[i]->write(c,d,products[(3*i+d)*n+c]);
    for(auto* v:output)state.distributed.markModified(v->name,block);
    if(self.staggeredSamples)publishSamples(runtime,grid,n,current,faces_,edges_,step,time,!input_.conductor);
    if(SF::logFromThisProcess()) {
        std::ostringstream s;
        s<<std::setprecision(17);
        if(!input_.conductor)s<<"step="<<step<<" time="<<time<<" ";
        s<<"cells="<<grid.count<<" maxDivA="<<maxDivA<<" maxDivB="<<maxDivB
         <<" maxAmpere="<<maxAmpere<<" maxPair="<<maxPair<<" maxProjection="<<maxResidual
         <<" magneticEnergy="<<sums[Magnetic]<<" currentEnergy="<<sums[Current]
         <<" gaugeEnergy="<<sums[Gauge]<<" energyDefect="<<defect
         <<" forceX="<<sums[ForceX]<<" forceY="<<sums[ForceY]<<" forceZ="<<sums[ForceZ];
        SF::broadcast("SelfField ",s.str());
    }
}
void solveConductorMagnetics(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const FDM::ElectricInput& input,
                             const ConductorFaces& grid,State::StateBundle& state) {
    SpatialMagnetic magnetic(mesh,block,runtime,input,grid);
    magnetic.solve(grid.current);
    magnetic.publish(state,grid.current,0,0.);
}
} // namespace SF::SolverAlgorithm
