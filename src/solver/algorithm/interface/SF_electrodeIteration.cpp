/// @file SF_electrodeIteration.cpp
/// @brief 逐面消去产气质量通量，统一检查静电方向和动生电流不动点，按步首电荷核算气量。
#include "SF_volumeInterval.h"
#include "methods/math/discrete/SF_linearRelaxation.h"
#include "core/interfaces/SF_executionRuntime.h"
#include "core/interfaces/SF_log.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace SF::SolverAlgorithm {

double VolumeInterval::mappedSpeed(int axis,int exterior,double current,bool& valid) const {
    // 规范面存正轴分量。转成流体外向的 Jn 后对 WHAT 作局部消元，返回时再转回正轴。
    const auto side=2*axis+(exterior>0);
    const auto& relation=gasInlets_[side].value();
    return exterior*relation.normal(exterior*current,valid);
}

void VolumeInterval::bindFeedFace(FeedFace face,double area) {
    const auto& law=gasInlets_[face.side()].value();
    if(!law.storage) {
        feedFaces_.push_back(face);
        return;
    }
    const double initial=law.storage->initialMassPerArea;
    bool valid=true;
    face.next=face.exterior*law.speed(law.release(initial,valid),valid);
    // 初值和常数已经过公式编译器在所有分区的同一检查。
    if(!valid)throw std::logic_error("Invalid compiled initial electrode release");
    storedFaces_.push_back({face,area,initial,initial});
}

double VolumeInterval::surfaceStepLimit() const {
    double dt=limit_.maxDeltaT;
    if(storedFeed_)for(const auto& law:gasInlets_)
        if(law && law->storage)dt=std::min(dt,law->storage->residenceTime);
    return dt;
}

void VolumeInterval::checkSurfaceCurrent(const Array& current) const {
    bool valid=true;
    for(const auto& entry:storedFaces_) {
        const auto& face=entry.face;
        gasInlets_[face.side()]->production(face.exterior*current[face.slot],valid);
    }
    if(runtime_.globalMinimum(valid?1.:0.)<.5)
        throw std::runtime_error("surfaceStorage needs a representable production rate with cathodic J.n >= 0 or anodic J.n <= 0 on every electrode face");
}

void VolumeInterval::advanceSurface(const Array& current) {
    const double dt=state_.dt;
    bool valid=dt>0. && std::isfinite(dt);
    for(auto& entry:storedFaces_) {
        auto& face=entry.face;
        const auto& law=gasInlets_[face.side()].value();
        const double tau=law.storage->residenceTime;
        const double source=law.production(face.exterior*current[face.slot],valid);
        const double out=law.release(entry.inventory,valid);
        // 同一条显式式子。dt 接近 tau 时用 tau-dt 形成非负余量，避免相近大数相减。
        entry.pending=Math::linearLossEuler(entry.inventory,source,out,dt,tau);
        face.next=face.exterior*law.speed(law.release(entry.pending,valid),valid);
        valid=valid && dt<=tau && entry.pending>=0. && std::isfinite(entry.pending) &&
              (source==0. || dt*source>0.) && (out==0. || dt*out>0.) &&
              (entry.pending>0. || (source==0. && (entry.inventory==0. || dt==tau)));
    }
    if(runtime_.globalMinimum(valid?1.:0.)<.5)
        throw std::runtime_error("surfaceStorage needs 0 < dt <= residenceTime, admissible current, representable nonnegative mass and release at each face");
}

void VolumeInterval::commitSurface() {
    for(auto& entry:storedFaces_)entry.inventory=entry.pending;
}

void VolumeInterval::appendFeedBudget(Array& sums,std::size_t side,double gas) const {
    sums.push_back(gas);
    const auto& law=gasInlets_[side].value();
    if(!law.storage)return;
    double start=0.,end=0.,released=0.;
    const double tau=law.storage->residenceTime;
    for(const auto& entry:storedFaces_)if(entry.face.side()==side) {
        start+=entry.area*entry.inventory;
        end+=entry.area*entry.pending;
        released+=entry.area*(entry.inventory/tau)*state_.dt;
    }
    sums.insert(sums.end(),{start,end,released});
}

void VolumeInterval::writeFaradaicBalance(std::ostream& out,std::size_t side,double amps,
                                           const Array& sums,std::size_t& offset) const {
    const auto& law=gasInlets_.at(side).value();
    // 扫入体积是有限体积通量给出的独立读数，不能从端电荷或面库存反填。
    const double charge=amps*state_.dt;
    const double gas=sums.at(offset++),mass=gas*model_.gas.rho;
    const double generated=law.mass(charge);
    out<<" electrodeCharge"<<side<<'='<<charge<<" gasFeed"<<side<<'='<<gas<<" feedMass"<<side<<'='<<mass;
    double change=0.;
    if(law.storage) {
        const double start=sums.at(offset++),end=sums.at(offset++),released=sums.at(offset++);
        change=end-start;
        out<<" generatedMass"<<side<<'='<<generated<<" storedStart"<<side<<'='<<start<<" storedEnd"<<side<<'='<<end
           <<" releasedMass"<<side<<'='<<released<<" storageDefect"<<side<<'='<<(change+released)-generated
           <<" deliveryDefect"<<side<<'='<<mass-released;
    }
    out<<" faradaicDefect"<<side<<'='<<(mass+change)-generated;
}

bool VolumeInterval::electrodeConverged(const Array& current,const Array& speed,const Array& base,
                                         bool initial,int count,double& first) {
    const auto& scheme=*feedCoupling_->electrodeIteration;
    const auto& yield=feedCoupling_->relativeSupplyTolerance;
    // 只访问本区持有的气口。即使本区没有电极，收敛判据仍必须与所有其他分区完全一致。
    bool valid=true;
    Array norms(yield?5:4);
    for(auto& face:feedFaces_) {
        const auto f=face.slot;
        const double mapped=mappedSpeed(face.axis,face.exterior,current[f],valid);
        face.next=mapped;
        valid=valid && std::isfinite(speed[f]) && speed[f]==base[f];
        const double residual=std::abs(mapped-speed[f]);
        norms[0]=std::max(norms[0],residual);
        norms[1]=std::max(norms[1],std::abs(mapped));
        // 零电流必须对应精确关闭。非零面以本次电流所要求的产率为分母，面积、密度和步长约去。
        if((speed[f]==0.)!=(mapped==0.))norms[3]=1.;
        if(yield && mapped!=0.)norms[4]=std::max(norms[4],residual/std::abs(mapped));
    }
    if(!valid)norms[2]=1.;
    runtime_.globalMaximum(norms);
    const double tolerance=scheme.absoluteTolerance+scheme.relativeTolerance*norms[1];
    if(count==1)first=norms[0];
    const std::string where=model_.spatial()?"3D electrodeIteration":"Planar electrodeIteration";
    if(norms[2]!=0. || !std::isfinite(tolerance) || !std::isfinite(norms[0]))
        throw std::runtime_error(where+" needs finite prescribed speeds and cathodic J.n >= 0 or anodic J.n <= 0 on each voltage-fed face in every iterate");
    if(yield && !std::isfinite(norms[4]))
        throw std::runtime_error(where+" relative gas production residual exceeds the representable range");
    const bool converged=norms[0]<=tolerance && norms[3]==0. && (!yield || norms[4]<=*yield);
    if(converged || count==scheme.maxIterations) {
        const auto step=initial?state_.step:state_.step+1;
        const double time=initial?state_.time:state_.time+state_.dt;
        std::ostringstream s;
        s<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" iterations="<<count<<" firstResidual="<<first
         <<" speedResidual="<<norms[0]<<" speedScale="<<norms[1]<<" speedTolerance="<<tolerance
         <<" zeroMismatch="<<norms[3];
        if(yield)s<<" relativeSupplyResidual="<<norms[4]<<" relativeSupplyTolerance="<<*yield;
        if(!converged)throw std::runtime_error(where+" did not converge (m/s) "+s.str()+
            ". No pressure, charge or gas endpoint accepted.");
        if(SF::logFromThisProcess())SF::broadcast(model_.spatial()?"Electrode3D ":"Electrode ",s.str());
        return true;
    }
    // 只对下一次法速初猜松弛。压力解、收支和通过验收的速度都不得用映射值回填。
    for(auto& face:feedFaces_) {
        const double mapped=face.next,applied=speed[face.slot],w=scheme.relaxation;
        const double u=mapped==0. || w==1.?mapped:w>.5?std::fma(1.-w,applied-mapped,mapped):
                                                       std::fma(w,mapped-applied,applied);
        valid=valid && std::isfinite(u) && (u!=0. || mapped==0.);
        face.next=u;
    }
    if(runtime_.globalMinimum(valid?1.:0.)<.5)
        throw std::runtime_error(where+" needs a representable under-relaxed inlet speed");
    return false;
}

} // namespace SF::SolverAlgorithm
