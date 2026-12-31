/// @file SF_onceStep.cpp
/// @brief 在单块原有数组上完成一次 RAS 双标量原位更新和边界、闭合刷新。

#include "SF_transportBinding.h"
#include "solver/boundary/SF_scalarBoundary.h"
#include "methods/numerics/structured/SF_faceGeometry.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace SF::SolverAlgorithm {
namespace {

[[noreturn]] void invalidTransport(const char* reason,int i,int j,int k) {
    throw std::runtime_error(std::string("legacyOnceStep RAS ")+reason+" at ("+
        std::to_string(i)+","+std::to_string(j)+","+std::to_string(k)+").");
}

/// @brief 共用一套正交面度量计算两条 div(Γ grad φ)，尚未除以中心密度。
/// @details 权重由本点闭合提供。μ_t 取扫描前的数组，φ 取实时邻点，两式计算完成前不改状态。
std::array<double,2> pairDiffusion(const Field& flow,const FDM::OnceStepTransportData& data,
                                   const FDM::TransportCellClosure& cell,int i,int j,int k) {
    const double inverseVolume=std::abs(flow.Jac(i,j,k));
    if(!std::isfinite(inverseVolume) || inverseVolume<=0.)
        invalidTransport("requires a finite nonzero inverse cell Jacobian",i,j,k);
    for(double weight:cell.diffusionWeight)
        if(!std::isfinite(weight) || weight<=0.)
            invalidTransport("requires finite positive scalar diffusion weights",i,j,k);

    // k–ε 仅取 μ_t/σ，SST 取 μ+σμ_t。两式的标量权重不同，但都读同一端点的物性。
    auto coefficients=[&](int a,int b,int c) {
        const double eddy=(*data.eddyViscosity)[flow.getIdx(a,b,c)];
        const double molecular=data.molecularDiffusion
            ? flow.molecularViscosity(a,b,c,data.molecularViscosity) : 0.;
        if(!std::isfinite(eddy) || eddy<0. || !std::isfinite(molecular) || molecular<0.)
            invalidTransport("requires finite nonnegative dynamic viscosities",a,b,c);
        return std::array<double,2>{molecular+cell.diffusionWeight[0]*eddy,
                                    molecular+cell.diffusionWeight[1]*eddy};
    };

    const auto center=coefficients(i,j,k);
    const int p=flow.getIdx(i,j,k);
    std::array<double,2> result{};
    for(auto d:{Math::XI,Math::ETA,Math::ZETA}) {
        if(!Math::isDirectionActive(d)) continue;
        int di,dj,dk;
        Math::dirOffset(d,di,dj,dk);
        const double minus=Math::orthogonalDiffusionMetric(flow,i-di,j-dj,k-dk,d);
        const double plus=Math::orthogonalDiffusionMetric(flow,i,j,k,d);
        const int l=flow.getIdx(i-di,j-dj,k-dk),r=flow.getIdx(i+di,j+dj,k+dk);
        const auto left=coefficients(i-di,j-dj,k-dk);
        const auto right=coefficients(i+di,j+dj,k+dk);
        for(int n=0;n<2;++n) {
            // 壁面外推的虚点可以是负数，按给定样本求差，不在离散中修改样本。
            const auto& phi=*data.variables[n];
            const double fluxL=.5*(left[n]+center[n])*minus*(phi[p]-phi[l]);
            const double fluxR=.5*(center[n]+right[n])*plus*(phi[r]-phi[p]);
            result[n]+=(fluxR-fluxL)*inverseVolume;
        }
    }
    for(double value:result)
        if(!std::isfinite(value))
            invalidTransport("produced non-finite scalar diffusion from the current stencil",i,j,k);
    return result;
}

} // namespace

void applyTransportBoundary(const Field& field,FDM::ITransportModel& model) {
    auto data=model.onceStepTransport();
    if (data.variables[0]) {
        for(int n=0;n<2;++n) {
            if(!data.variables[n] || !data.boundary[n] || data.variables[n]->size()!=static_cast<size_t>(field.TotalSize()))
                throw std::runtime_error("Once-step transport boundary backing is incomplete.");
            Boundary::applyTransportScalarBoundary(field,*data.boundary[n],*data.variables[n]);
        }
    }
    if(data.variables[0] && field.periodic.axis>=0)
        for(auto* value:data.variables) field.copyPeriodicScalar(*value);
    model.applyBoundary(field);
}
void updateOnceStepTransport(const Field& field,FDM::ITransportModel& model,double dt) {
    auto data=model.onceStepTransport();
    if(!std::isfinite(dt) || dt<=0 || !data.variables[0] || !data.variables[1] || !data.eddyViscosity || !data.cellClosure
        || data.variables[0]->size()!=static_cast<size_t>(field.TotalSize())
        || data.variables[1]->size()!=data.variables[0]->size() || data.eddyViscosity->size()!=data.variables[0]->size())
        throw std::runtime_error("Once-step transport requires valid dt, original arrays and a cell closure.");
    const int ng=field.NG();
    if(ng<1) throw std::runtime_error("legacyOnceStep RAS requires one prepared neighbour layer.");
    for(double floor:data.floors)
        if(!std::isfinite(floor) || floor<0.)
            throw std::runtime_error("legacyOnceStep RAS scalar floors must be finite and nonnegative.");
    // 每个节点都能读到按 k/j/i 顺序已经更新的邻点。此处不能替换成冻结标量的整场右端。
    for(int k=ng;k<ng+field.NZ();++k)for(int j=ng;j<ng+field.NY();++j)for(int i=ng;i<ng+field.NX();++i) {
        if(field.periodic.axis>=0 && PeriodicAxis::Index{i,j,k}[field.periodic.axis]==field.periodic.last) continue;
        if(field.CellFlag(i,j,k)!=FLUID_CELL)continue;
        const double density=field(i,j,k,RHO);
        if(!std::isfinite(density) || density<=0.)
            invalidTransport("requires positive finite flow density",i,j,k);
        auto cell=data.cellClosure(field,i,j,k);
        if(cell.density!=density)
            invalidTransport("closure density differs from the physical density",i,j,k);
        const auto diffusion=pairDiffusion(field,data,cell,i,j,k);
        cell.source[0]+=diffusion[0]/cell.density;
        if(data.molecularDiffusion) cell.source[1]+=(diffusion[1]+cell.crossDiffusion)/cell.density;
        else cell.source[1]+=diffusion[1]/cell.density;

        const int index=field.getIdx(i,j,k);
        std::array<double,2> next;
        for(int n=0;n<2;++n) {
            next[n]=cell.values[n]+dt*cell.source[n];
            if(!std::isfinite(next[n]))
                invalidTransport("produced a non-finite scalar before the model floor",i,j,k);
        }
        for(int n=0;n<2;++n)
            (*data.variables[n])[index]=std::max(next[n],data.floors[n]);
        // 周期末端是首点副本，最后一个独立节点需要立即看到更新后的首点。
        auto x=PeriodicAxis::Index{i,j,k};
        if(field.periodic.axis>=0 && x[field.periodic.axis]==field.periodic.first) {
            x[field.periodic.axis]=field.periodic.last;
            for(auto* variable:data.variables)
                (*variable)[field.getIdx(x[0],x[1],x[2])]=(*variable)[index];
        }
    }
    applyTransportBoundary(field,model);model.refreshClosure(field);
}
}
