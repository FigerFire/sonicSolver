/// @file SF_conductorHeat.cpp
/// @brief 以电荷约束已发布的体焦耳热为源，在给定导体上求稳态温度、傅里叶热流和分侧功率。
#include "SF_conductorCurrent.h"
#include "SF_faceProjection.h"
#include "core/config/types/SF_electric.h"
#include "core/interfaces/SF_log.h"
#include "core/state/SF_stateBundle.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace SF::SolverAlgorithm {
namespace {
using Array=std::vector<double>;
using Heat=FDM::ElectricInput::HeatConduction;

void require(FDM::IExecutionRuntime& runtime,bool valid,const char* message) {
    if(runtime.globalMinimum(valid?1.:0.)<.5)throw std::runtime_error(message);
}

// 以最低热浴温度为原点，避免用绝对温标相减求小温差。已知端温度在预测通量中只计一次。
double project(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const Heat& heat,
               const ConductorFaces& grid,double origin,const Array& source,
               Pressure::FaceProjection& projection,Array& theta,Array& flux) {
    Array predicted(3*theta.size()),response(3*theta.size());
    bool valid=true;
    for(const auto& f:projection.faces()) {
        const double h=grid.width[f.axis];
        double g=heat.thermalConductivity/h;
        if(f.exterior) {
            const auto& bath=heat.boundary[2*f.axis+(f.exterior>0)];
            if(!bath)continue; // 绝热的物理面直接给零通量，预测量和响应均为零。
            // 单位面积上的半格导热热阻和表面对流热阻串联。固定壁温时没有外层热阻。
            const double resistance=.5*h/heat.thermalConductivity+
                (bath->heatTransferCoefficient?1. / *bath->heatTransferCoefficient:0.);
            if(!(resistance>0. && std::isfinite(resistance))){valid=false;continue;}
            g=1./resistance;
            predicted[f.slot]=-f.exterior*g*(bath->temperature-origin);
        }
        response[f.slot]=g;
        valid=valid && g>0. && std::isfinite(g) && std::isfinite(predicted[f.slot]);
    }
    require(runtime,valid,"Steady conduction requires a finite thermal driving flux and a representable positive face conductance.");
    runtime.synchronizeTransient({
        State::workspaceView("conduction.predicted",block,mesh,predicted,3,
                             State::ExchangeKind::CanonicalFaceFlux,State::FieldLocation::Face),
        State::workspaceView("conduction.response",block,mesh,response,3,
                             State::ExchangeKind::CanonicalFaceCoefficient,State::FieldLocation::Face)});
    return projection.solve(predicted,response,theta,flux,{},
                             Pressure::FaceProjection::VolumeSource{source,grid.h0})/grid.h0;
}
} // namespace

void solveConductorHeat(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const FDM::ElectricInput& input,
                        const ConductorFaces& grid,State::StateBundle& state) {
    const auto view=[&](const char* name,int components)->State::DistributedFieldView* {
        for(auto* v:state.distributed.select(name,State::HaloSyncStage::None))
            if(v->blockId==block && v->geometry==&mesh && v->location==State::FieldLocation::Cell &&
               v->components==components)return v;
        return nullptr;
    };
    const auto* heating=view("jouleHeating",1);
    auto* temperature=view("T",1);
    auto* heatFlux=view("heatFlux",3);
    require(runtime,input.conductor && input.conductor->heatConduction && !grid.owned.empty() &&
            heating && heating->read && temperature && temperature->write && heatFlux && heatFlux->write,
            "Steady conduction needs the accepted conductor grid, readable jouleHeating and registered T and heatFlux outputs.");
    const auto& heat=*input.conductor->heatConduction;
    double origin=std::numeric_limits<double>::infinity();
    for(const auto& bath:heat.boundary)if(bath)origin=std::min(origin,bath->temperature);
    const std::size_t n=mesh.TotalSize();
    Array source(n),theta(n),flux;
    bool valid=origin>0. && std::isfinite(origin) && std::isfinite(heat.initial-origin);
    for(int c:grid.owned) {
        source[c]=heating->read(c,0);
        theta[c]=heat.initial-origin;
        valid=valid && source[c]>=0. && std::isfinite(source[c]);
    }
    require(runtime,valid,"Steady conduction requires a positive thermal bath, finite initial temperature difference and finite nonnegative bulk Joule power.");
    auto ratios=grid.width;
    for(double& h:ratios)h/=grid.h0;
    Pressure::FaceProjection projection(mesh,block,runtime,grid.owned,heat.linear,
        LinearAlgebra::GlobalDofSpace::Temperature,-1,0.,ratios);
    const double balance=project(mesh,block,runtime,heat,grid,origin,source,projection,theta,flux);

    // 积分只计规范格和规范外面。初始输入与下游都不另存六面热通量，格心矢量只供输出。
    enum {Left,Right,Bottom,Top,Front,Back,Source};
    Array sums(Source+1),cellFlux(3*n);
    for(int c:grid.owned) {
        const double t=origin+theta[c];
        valid=valid && t>0. && std::isfinite(t);
        sums[Source]+=grid.volume*source[c];
        for(int d=0;d<3;++d) {
            const auto high=d*n+c;
            cellFlux[high]=.5*flux[high]+.5*flux[high-grid.stride[d]];
            valid=valid && std::isfinite(cellFlux[high]);
        }
    }
    for(const auto& f:projection.faces())if(f.exterior) {
        const int side=2*f.axis+(f.exterior>0);
        const double outward=f.exterior*grid.area[f.axis]*flux[f.slot];
        sums[side]+=outward;
        valid=valid && (heat.boundary[side] || flux[f.slot]==0.);
    }
    valid=runtime.globalSumWithValidity(sums,valid && std::isfinite(balance));
    const double out=std::accumulate(sums.begin(),sums.begin()+Source,0.);
    const double defect=out-sums[Source];
    if(!valid || !std::isfinite(defect))
        throw std::runtime_error("Invalid conductor temperature, insulating heat flux or thermal power balance.");
    runtime.synchronizeTransient({State::workspaceView("conduction.cellFlux",block,mesh,cellFlux,3)});
    for(int c:grid.local) {
        temperature->write(c,0,origin+theta[c]);
        for(int d=0;d<3;++d)heatFlux->write(c,d,cellFlux[d*n+c]);
    }
    state.distributed.markModified(temperature->name,block);
    state.distributed.markModified(heatFlux->name,block);
    if(SF::logFromThisProcess()) {
        std::ostringstream s;
        s<<std::setprecision(17)<<"cells="<<grid.count<<" maxBalance="<<balance
         <<" sourcePower="<<sums[Source]<<" outwardPower="<<out<<" powerDefect="<<defect
         <<" left="<<sums[Left]<<" right="<<sums[Right]<<" bottom="<<sums[Bottom]<<" top="<<sums[Top]
         <<" front="<<sums[Front]<<" back="<<sums[Back]
         <<" temperatureIterations="<<projection.iterations()<<" solverResidual="<<projection.solverResidual();
        if(const auto rounded=projection.roundedResidual())s<<" roundedResidual="<<*rounded;
        projection.writeEquationTransfers(s);
        SF::broadcast("ConductorHeat ",s.str());
    }
}
} // namespace SF::SolverAlgorithm
