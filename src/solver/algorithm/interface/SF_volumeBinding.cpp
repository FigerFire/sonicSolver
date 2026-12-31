/// @file SF_volumeBinding.cpp
/// @brief 把界面和面投影操作接到统一物理区间。候选值通过投影后一次发布，无独立时间循环。
#include "solver/system/SF_volumeProjection.h"
#include "solver/algorithm/SF_equationBinding.h"
#include "solver/system/SF_numericalSystem.h"
#include "solver/system/SF_runtimeRequirements.h"
#include "methods/math/discrete/SF_upwindStep.h"
#include "core/interfaces/SF_log.h"
#include "SF_planarMomentum.h"
#include "SF_volumeSpace.h"
#include "SF_planarElectric.h"
#include "solver/algorithm/pressure/SF_conductorCurrent.h"
#include "SF_planarAxialMagnetics.h"
#include "SF_planarThermal.h"
#include "SF_planarParticles.h"
#include "SF_resolvedParcels.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace SF::SolverAlgorithm {
namespace {
void writePressureSolve(std::ostream& out,const Pressure::FaceProjection& projection) {
    out<<" pressureIterations="<<projection.iterations()<<" solverResidual="<<projection.solverResidual();
    if(const auto rounded=projection.roundedResidual())out<<" roundedResidual="<<*rounded;
    projection.writeEquationTransfers(out);
}

State::DistributedFieldView& current(const EquationBindingInput& input,const std::string& name) {
    return equationField(input.views,{name},input.state.singlePatch(),true,true);
}
}

VolumeInterval::VolumeInterval(const EquationBindingInput& input)
    :state_(input.state),runtime_(*input.services.executionRuntime),model_(*input.numerical.immiscible),
     limit_(input.numerical.dt),advectsDistance_(System::requiresOperation(input.requirements,"distance.advect")),
     transferPredictor_(System::requiresOperation(input.requirements,"particle.transferPredictor")),
     feedCoupling_(input.numerical.electric && input.numerical.electric->electrodeIteration?
                                            input.numerical.electric.get():nullptr),
     currentFeedback_(model_.hasCurrentFeedback()),storedFeed_(model_.hasSurfaceStorage()),
     gasInlets_(input.numerical.gasInlets),a_(current(input,"alpha")),u_(current(input,"U")),
     p_(current(input,"p")),rho_(current(input,"rho")),mu_(current(input,"mu")),rhoU_(current(input,"rhoU")),
     distance_(current(input,"distance")),curvature_(current(input,"curvature")),
     cutNormal_(input.numerical.immiscible->publishesCutNormal()?&current(input,"plicNormal"):nullptr),
     heightWeight_(input.numerical.immiscible->usesHeight()?&current(input,"heightWeight"):nullptr) {
    const auto& mesh=state_.singlePatch();
    const bool volume=model_.spatial();
    const auto count=volume?std::size_t(mesh.TotalSize()):std::size_t(mesh.MX())*mesh.MY();
    old_.resize(count);
    pressure_.resize(count);
    velocity_.resize((volume?3:2)*count);
    candidate_.resize(velocity_.size());
}

void VolumeInterval::requireAccepted() const {
    if(version_!=Version::Accepted)throw std::runtime_error("Volume proposal with uncommitted workspace");
    // 本端点的切面、投影面速和旧值副本必须共同失效。仅重新发送两个格心量无法修复外部改写。
    if(state_.distributed.generation(a_.name,a_.blockId)!=alphaGeneration_ ||
       state_.distributed.generation(u_.name,u_.blockId)!=velocityGeneration_)
        throw std::runtime_error("Volume proposal requires accepted alpha and U matching the cut geometry and projected faces");
}

void VolumeInterval::rememberAccepted() {
    alphaGeneration_=state_.distributed.generation(a_.name,a_.blockId);
    velocityGeneration_=state_.distributed.generation(u_.name,u_.blockId);
}

void VolumeInterval::check(Version v,const char* op) const {
    stamp_.require(state_,op);
    if(version_!=v)throw std::runtime_error(std::string(op)+" requires the preceding volume workspace");
}

std::size_t VolumeInterval::appendSections(Array& sums,double measure,const Array* pointSweep) const {
    const auto offset=sums.size();
    const std::size_t columns=pointSweep?7:5;
    sums.reserve(offset+columns*sections_.size());
    for(const auto& section:sections_) {
        std::array<double,7> row{};
        const auto split=[&](int i,double v) {
            if(v>0.)row[i]+=v;
            else row[i+1]-=v;
        };
        // 同一面各子段先相消。截面上不同面之间的逆向输运则保留为两列。
        for(const auto& f:section) {
            split(0,f.gas);
            split(2,f.liquid);
            row[4]+=f.mass;
            if(pointSweep)split(5,(*pointSweep)[f.slot]);
        }
        for(std::size_t i=0;i<columns;++i)sums.push_back(row[i]*measure);
    }
    return offset;
}

void VolumeInterval::writeSections(const Array& sums,std::size_t offset,bool displaced) const {
    for(const auto& cut:model_.fluxSections) {
        const auto* flux=sums.data()+offset;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<state_.step+1<<" time="<<state_.time+state_.dt
            <<" name="<<cut.name
            <<" gasPlus="<<flux[0]<<" gasMinus="<<flux[1]<<" liquidPlus="<<flux[2]
            <<" liquidMinus="<<flux[3]<<" mass="<<flux[4];
        if(displaced)line<<" particlePlus="<<flux[5]<<" particleMinus="<<flux[6];
        SF::broadcast(model_.spatial()?"SectionFlux3D ":"SectionFlux ",line.str());
        offset+=displaced?7:5;
    }
}

void VolumeInterval::snapshot() {
    stamp_.open(state_,"volume");
    version_=Version::Old;
}

/// @brief 两层空向、同一物理平面的空间工作区。专有扩展只在相应方程激活时绑定。
class PlanarVolume final : public VolumeInterval {
    View* shearRate_; ///< 可选接受端格心剪切率 [s⁻¹]，物理存储随模型注册。
    PlanarGrid grid_;
    GeometricTransport geometry_;
    GeometricTransport::InterfaceLengths startLength_,projectedLength_; ///< 采样区间步首和末轮投影时的局部长度。
    std::unique_ptr<PlanarParticles> particles_;
    const PlanarGrid::Displacement* volume_=nullptr; ///< 借用点相在当前区间的占位与排液面量。
    using Response=FDM::ParticleInput::Response;
    Response response_=Response::OldSample; ///< 点相区间响应在绑定时确定。共用时钟给出最终 dt。
    View* beta_=nullptr; ///< 启用排液时向物理场发布占位，不从该场构造第二份粒子记录。
    View* conversion_=nullptr; ///< 已接受端点向欧拉气体交付的整格份额。未发生交接的时间步为零。
    const PlanarParticles::Transfer* transfer_=nullptr; ///< 借用本次候选的交接气量与冲量。
    PlanarMomentum momentum_;
    std::unique_ptr<PlanarElectric> electric_;
    void setStoredInlets() {
        for(const auto& item:storedFaces_) {
            const auto& f=item.face;
            momentum_.prescribeInlet(f.axis,f.cell,f.slot,f.next);
        }
    }
    std::array<double,4> spentCurrent_{}; ///< 本次扫掠实际使用的步首端电流 [A/m]，按外法线计。
    void prepareElectrode(const Array& alpha,const Array* beta) {
        const auto& flux=electric_->projectInlet(alpha,beta);
        bool valid=true;
        for(const auto& face:feedFaces_)
            momentum_.prescribeInlet(face.axis,face.cell,face.slot,mappedSpeed(face.axis,face.exterior,flux[face.slot],valid));
        grid_.require(valid,"Planar faradaicInlet solved current needs cathodic J.n >= 0 or anodic J.n <= 0 on every feed face and a representable gas velocity");
    }
    Array electrodeTrial_; ///< 仅重装应力时另存试算速度，避免覆盖前次压力候选与校正差。
    int projectionDepth() const {
        return std::max(momentum_.convectionDepth(),particles_?particles_->projectedDepth():1);
    }
    void closeElectrode(bool initial) {
        const auto* beta=volume_?(initial?&volume_->old:&volume_->next):nullptr;
        Array impulse(initial?grid_.total:0);
        auto& trial=electrodeTrial_.empty()?candidate_:electrodeTrial_;
        double first=0.;
        for(int count=1;;++count) {
            // 初始面投影不改变给定格心值。以后用刚投影的本征速度重算动生电压。
            if(!initial)momentum_.recoverProjection(pressure_,nullptr,trial,geometry_,state_.dt,1);
            electric_->solve(initial?old_:geometry_.alpha,initial?velocity_:trial,momentum_.fluidSpeed(),beta);
            if(electrodeConverged(electric_->faceCurrent(),momentum_.speed(),momentum_.baseSpeed(),
                                  initial,count,first))break;
            for(const auto& face:feedFaces_)
                momentum_.prescribeInlet(face.axis,face.cell,face.slot,face.next);
            momentum_.reproject(initial?impulse:pressure_,initial);
        }
        // 未通过的试算不给对角迭代、统计或功任何增量。最后的面速已同时满足压力和供气。
        if(!initial) {
            momentum_.recoverProjection(pressure_,&velocity_,candidate_,geometry_,state_.dt,projectionDepth());
            if(momentum_.projectionWork())projectedLength_=geometry_.interfaceLengths(geometry_.alpha);
        }
        momentum_.copyInlet();
        momentum_.commitInlet();
    }
    std::unique_ptr<PlanarAxialMagnetics> magnetic_;
    std::unique_ptr<PlanarThermal> thermal_;
    View* temperature_=nullptr; ///< 本次接受前一直是步首物理值，只有 publishTemperature 写回。
    View* electricVelocity_=nullptr;
    View* induction_=nullptr;
    View *potential_=nullptr,*conductivity_=nullptr,*currentDensity_=nullptr,*joule_=nullptr,*lorentz_=nullptr;
    std::unique_ptr<ResolvedParcels> parcels_;
    using Connection=GeometricTransport::GasConnectivity;
    // 两种连通关系使用不同的根号。只有判据相同时，收支和占位才能共用端点和时间图。
    struct GasHistory {
        GeometricTransport::GasFrame previous,pending;
        GeometricTransport::Labels groups;
        void advance(bool keep) {
            if(keep)previous=std::move(pending);
            else previous={};
        }
    };
    GasHistory aperture_,support_;
    bool usesSupport() const {
        return parcels_ && grid_.model.resolvedParcels->connectivity==Connection::PositiveCells;
    }
    GasHistory& inventory() {return usesSupport()?support_:aperture_;}
    // 交接向量可跨步复用。只有这一步的事件就绪后，才允许发布或计入收支。
    const Array* gasChange() const {
        return transfer_ && transfer_->active()?&transfer_->gas:nullptr;
    }
    bool sampleComponents() const {
        const auto& output=grid_.model.components;
        return output && output->samples(state_.step+1,state_.time+state_.dt);
    }
    void read() {
        requireAccepted();
        if(parcels_)parcels_->read(old_,a_);
        else for(int c:grid_.owned)old_[c]=a_.read(grid_.fieldCell(c),0);
        for(int c:grid_.owned) {
            pressure_[c]=p_.read(grid_.fieldCell(c),0);
            for(int d=0;d<2;++d)velocity_[d*grid_.total+c]=u_.read(grid_.fieldCell(c),d);
        }
        if(volume_) {
            bool same=true;
            for(int c:grid_.owned)if(beta_->read(grid_.fieldCell(c),0)!=volume_->old[c])same=false;
            grid_.require(same,"Published particleFraction differs from the last accepted particle positions");
        }
    }
    void publish(const Array& alpha,const Array& velocity,const Array* occupied) {
        if(shearRate_) {
            momentum_.prepareRheology(velocity);
            for(int c:grid_.local)for(int k:grid_.fieldCells(c))shearRate_->write(k,0,momentum_.shearRate(c));
            state_.distributed.markModified(shearRate_->name,shearRate_->blockId);
        }
        const auto* change=gasChange();
        for(int c:grid_.local)for(int k:grid_.fieldCells(c)) {
            const double rho=occupied?grid_.model.carrierDensity(alpha[c],(*occupied)[c]):grid_.model.density(alpha[c]);
            if(occupied)beta_->write(k,0,(*occupied)[c]);
            if(conversion_)conversion_->write(k,0,change?(*change)[c]:0.);
            a_.write(k,0,alpha[c]);
            p_.write(k,0,pressure_[c]);
            rho_.write(k,0,rho);
            mu_.write(k,0,momentum_.phaseViscosity(c).mixture(alpha[c]));
            distance_.write(k,0,geometry_.distance[c]);
            curvature_.write(k,0,geometry_.curvature[c]);
            for(int d=0;d<2;++d) {
                u_.write(k,d,velocity[d*grid_.total+c]);
                rhoU_.write(k,d,rho*velocity[d*grid_.total+c]);
            }
            u_.write(k,2,0.);rhoU_.write(k,2,0.);
        }
        for(const View* v:{&u_,&p_,&a_,&rho_,&mu_,&rhoU_,&distance_})
            state_.distributed.markModified(v->name,v->blockId);
        if(conversion_)state_.distributed.markModified(conversion_->name,conversion_->blockId);
        if(occupied)state_.distributed.markModified(beta_->name,beta_->blockId);
        if(heightWeight_) {
            for(int c:grid_.local)for(int k:grid_.fieldCells(c))
                heightWeight_->write(k,0,geometry_.heightWeight[c]);
            state_.distributed.markModified(heightWeight_->name,heightWeight_->blockId);
        }
        if(cutNormal_) {
            const auto& normals=geometry_.cutNormals();
            for(int c:grid_.local)for(int k:grid_.fieldCells(c)) {
                // 纯格没有内部截线。输出格式以零向量标明无截线，不能作为跨格曲率法向。
                const bool mixed=alpha[c]>0. && alpha[c]<1.;
                cutNormal_->write(k,0,mixed?normals[c]:0.);
                cutNormal_->write(k,1,mixed?normals[c+grid_.total]:0.);
                cutNormal_->write(k,2,0.);
            }
            state_.distributed.markModified(cutNormal_->name,cutNormal_->blockId);
        }
        state_.distributed.markModified(curvature_.name,curvature_.blockId);
        rememberAccepted();
    }
    void publishTemperature() {
        for(int c:grid_.local)for(int k:grid_.fieldCells(c))
            temperature_->write(k,0,thermal_->temperature(c));
        state_.distributed.markModified(temperature_->name,temperature_->blockId);
    }
    // 初值与端点都使用一次解，输出绝对势。面电流及下一次要用的定向力副本留在求解工作区。
    void publishElectric(int step,double time) {
        for(int c:grid_.local)for(int k:grid_.fieldCells(c)) {
            potential_->write(k,0,electric_->potential(c));
            conductivity_->write(k,0,electric_->conductivity(c));
            joule_->write(k,0,electric_->heating(c));
            for(int d=0;d<2;++d) {
                currentDensity_->write(k,d,electric_->current(c,d));
                lorentz_->write(k,d,electric_->force()[d*grid_.total+c]);
            }
            currentDensity_->write(k,2,0.);lorentz_->write(k,2,0.);
        }
        if(electricVelocity_) {
            const Array& speed=electric_->electricVelocity();
            for(int c:grid_.local)for(int k:grid_.fieldCells(c)) {
                electricVelocity_->write(k,0,speed[c]);
                electricVelocity_->write(k,1,speed[grid_.total+c]);
                electricVelocity_->write(k,2,0.);
            }
            state_.distributed.markModified(electricVelocity_->name,electricVelocity_->blockId);
        }
        for(const View* view:{potential_,conductivity_,joule_,currentDensity_,lorentz_})
            state_.distributed.markModified(view->name,view->blockId);
        electric_->report(step,time);
    }
    // 纯轴向电流对应平面磁场。三分量均显式写回，热与动量在下一步消费同一端点。
    void publishMagnetic(int step,double time) {
        for(int c:grid_.local)for(int k:grid_.fieldCells(c)) {
            potential_->write(k,0,magnetic_->potential(c));
            conductivity_->write(k,0,magnetic_->conductivity(c));
            joule_->write(k,0,magnetic_->heating(c));
            for(int d=0;d<2;++d) {
                currentDensity_->write(k,d,0.);
                induction_->write(k,d,magnetic_->induction(c,d));
                lorentz_->write(k,d,magnetic_->force()[d*grid_.total+c]);
            }
            currentDensity_->write(k,2,magnetic_->currentZ(c));
            induction_->write(k,2,0.);
            lorentz_->write(k,2,0.);
        }
        for(const View* view:{potential_,conductivity_,joule_,currentDensity_,induction_,lorentz_})
            state_.distributed.markModified(view->name,view->blockId);
        magnetic_->report(step,time);
    }
    // 在下一次扫掠覆盖截线前，只为本时刻的实际消费者构造端点和时间图。
    void prepareGas(const Array& total,const Array& velocity,const Array* points,int step,double time) {
        const auto& model=grid_.model;
        const bool measure=model.components && model.components->samples(step,time);
        const bool allocate=parcels_ && model.resolvedParcels->active(time);
        const bool link=allocate && parcels_->occupied();
        const auto prepare=[&](GasHistory& history,Connection how,bool need,bool connect) {
            history.pending={};
            history.groups.clear();
            if(need)history.pending=geometry_.measureGas(total,velocity,how);
            if(step && connect)
                history.groups=geometry_.sweptRegions(history.previous.labels,history.pending.labels,gasChange());
        };
        prepare(aperture_,Connection::Aperture,measure || (allocate && !usesSupport()),
                (measure && model.components->sweptGas) || (link && !usesSupport()));
        if(usesSupport())prepare(support_,Connection::PositiveCells,allocate,link);
        if(parcels_) {
            auto& g=inventory();
            parcels_->prepare(geometry_,old_,total,points,g.previous,g.pending,g.groups,step,time);
        }
    }
    void acceptGas(const Array& total,int step,double time) {
        auto& g=inventory();
        parcels_->accept(state_,total,g.previous,g.pending,step,time);
    }
    void recordGas(int step,double time) {
        const auto& output=grid_.model.components;
        const bool sampled=output && output->samples(step,time);
        if(sampled) {
            geometry_.publishBubbleComponents(aperture_.pending,step,time);
            if(step && output->sweptGas)
                geometry_.publishGasBudget(old_,aperture_.previous.labels,aperture_.pending.labels,
                                           aperture_.groups,gasChange(),step,time);
        }
        const bool held=parcels_ && parcels_->occupied();
        aperture_.advance((sampled && output->sweptGas) || (held && !usesSupport()));
        if(usesSupport())support_.advance(held);
    }
    void report() const {
        // 只积分规范第一平面。浓度、速度和动能均取同一已投影候选，通量取实际边界扫掠量。
        const auto* points=particles_?particles_->balance():nullptr;
        const auto* event=gasChange();
        const bool audit=grid_.model.twoSidedLimiter();
        std::array<double,4> excess{};
        std::vector<double> sums(transfer_?66:volume_?62:points?50:37);
        for(int c:grid_.owned) {
            const double area=grid_.area(c);
            const double a=geometry_.alpha[c];
            // 此时 accept 已交换占位端点。old 可供下一步读取，next 暂存本步起点。
            const double rho=volume_?grid_.model.carrierDensity(a,volume_->old[c]):grid_.model.density(a);
            const double rho0=volume_?grid_.model.carrierDensity(old_[c],volume_->next[c]):grid_.model.density(old_[c]);
            const double m=rho*area;
            const double x=candidate_[c],y=candidate_[c+grid_.total];
            sums[0]+=a*area;
            sums[1]+=a*area*grid_.y[c];sums[2]+=a*area*y;
            sums[3]+=m;sums[4]+=m*x;sums[5]+=m*y;sums[6]+=.5*m*(x*x+y*y);
            sums[7]+=(a-old_[c])*area;
            sums[8]+=(rho-rho0)*area;
            const double initial=rho0*area;
            sums[11]+=m*x-initial*velocity_[c];
            sums[12]+=m*y-initial*velocity_[grid_.total+c];
            sums[25]+=a*area*x;
            // 单格质量收支先取绝对值，再全局求和，防止方向错误在全域内抵消。
            const auto& flux=geometry_.massFlux;
            const int cy=c+grid_.total;
            if(audit) {
                // 累计流出和物理步首库存的差作为跨段转运诊断。实际动量可用量另按其时间选项核对。
                double gas=0.,liquid=0.,mass=0.;
                for(int d=0;d<2;++d)for(int sign:{-1,1}) {
                    const int f=d*grid_.total+(sign>0?c:c-grid_.stride[d]);
                    gas+=std::max(0.,sign*geometry_.sweptGas(f));
                    liquid+=std::max(0.,sign*geometry_.sweptLiquid(f));
                    mass+=std::max(0.,sign*flux[f]);
                }
                const double ref=grid_.h*grid_.h,capacity=grid_.weight(c);
                const double unspent=std::fma(rho0,capacity,-mass);
                excess[0]+=ref*std::max(0.,-unspent);
                excess[1]+=unspent<0.?1.:0.;
                excess[2]+=ref*std::max(0.,-std::fma(old_[c],capacity,-gas));
                const double initialLiquid=volume_?1.-old_[c]-volume_->next[c]:1.-old_[c];
                excess[3]+=ref*std::max(0.,-std::fma(initialLiquid,capacity,-liquid));
            }
            const double net=((flux[c]-flux[c-1])+(flux[cy]-flux[cy-grid_.stride[1]]))/grid_.weight(c);
            const double change=event?(*event)[c]:0.;
            const double liquidChange=event && !transfer_->liquid.empty()?transfer_->liquid[c]:0.;
            const double massChange=grid_.model.gas.rho*change+grid_.model.liquid.rho*liquidChange;
            if(event) {
                sums[62]+=area*change;
                for(int d=0;d<2;++d)sums[63+d]+=area*transfer_->momentum[d*grid_.total+c];
                sums[65]+=area*transfer_->kinetic[c];
            }
            sums[26]+=area*std::abs(rho-rho0+net-massChange);
            if(volume_) {
                const auto& v=*volume_;
                const double b=v.old[c],before=v.next[c],half=v.middle[c];
                sums[50]+=area*b;
                sums[51]+=area*(b-before);
                // 规范面只描述交接前的轨迹。点占位的端点变化与欧拉气量和重映射液量之和反号。
                const double transported=b+change+liquidChange;
                double div=0.,jump=0.;
                for(int d=0;d<2;++d) {
                    const int hi=d*grid_.total+c,lo=hi-grid_.stride[d];
                    const double delta=d==state_.step%2?half-before:transported-half;
                    const double out=(v.sweep[hi]-v.sweep[lo])/grid_.weight(c);
                    sums[52+d]+=area*std::abs(delta+out);
                    sums[54]+=grid_.h*grid_.h*std::abs(v.sweep[hi]);
                    div+=(momentum_.fluidSpeed()[hi]-momentum_.fluidSpeed()[lo])*(grid_.h/grid_.span(c,d));
                    jump+=out;
                }
                sums[55]+=area*(1.-a-b);
                sums[60]+=area*std::abs(div)/grid_.h;
                sums[61]+=area*std::abs((transported-before)+jump);
            }
            // 物理步长很小时，与上步面流量不一致的基准散度会以 1/dt 放大到压力中。
            sums[27]+=area*std::abs(momentum_.baseDivergence(c));
            sums[28]+=area*std::abs(pressure_[c]);
            sums[29]+=area;
        }
        // 仅在有两个真实邻格的规范内面对比投影速度和已发布单元速度的法向插值。
        // 此处两侧均为本步投影后的值，共用收支的 SUM，不在报告中启动另一轮同步。
        for(const auto& face:grid_.faces)if(!face.patch) {
            const int p=face.axis*grid_.total;
            const double q=momentum_.fluidSpeed()[face.slot];
            const double diff=q-grid_.atFace(face.lower,face.upper,face.axis,candidate_[p+face.lower],candidate_[p+face.upper]);
            sums[30]+=q*q;sums[31]+=diff*diff;sums[32]+=1.;
        }
        sums[9]=geometry_.outwardGas;sums[10]=geometry_.outwardMass;
        const auto& impulse=momentum_.impulses();
        sums[33]=geometry_.openingOut;sums[34]=geometry_.openingBack;
        sums[35]=geometry_.openingBackGas;sums[36]=impulse.backflowTangent;
        for(int d=0;d<2;++d) {
            sums[13+d]=impulse.advective[d];sums[15+d]=impulse.dilatation[d];
            sums[17+d]=impulse.stress[d];sums[19+d]=impulse.gravity[d];
            sums[21+d]=impulse.capillary[d];sums[23+d]=impulse.pressure[d];
        }
        // 载流体和点相分别积分。阻力功率在所选响应的速度版本上计算，不能等同于投影后动能差。
        if(points) {
            for(int d=0;d<2;++d) {
                sums[37+d]=impulse.reaction[d];
                sums[39+d]=state_.dt*points->drag[d];
                sums[41+d]=state_.dt*points->weight[d];
                sums[43+d]=points->momentumChange[d];
                if(volume_) {
                    sums[56+d]=impulse.buoyancy[d];
                    sums[58+d]=state_.dt*points->buoyancy[d];
                }
            }
            sums[45]=points->fluidWork;sums[46]=points->pointWork;sums[47]=points->dissipation;
            sums[48]=points->fluidTorque;sums[49]=points->pointTorque;
        }
        const auto& work=momentum_.projectionWork();
        const auto workBegin=sums.size();
        if(work)sums.insert(sums.end(),{work->cell,work->face,work->variance,work->mismatch,work->mismatchL1,work->distribution,
            work->capillaryCell,work->correctionCell,work->prescribedCell,work->capillarySweep,
            work->capillaryEnd,work->correctionEnd,startLength_.cuts,startLength_.seams,projectedLength_.cuts,projectedLength_.seams});
        const auto electricBegin=sums.size();
        if(lorentz_)sums.insert(sums.end(),impulse.lorentz.begin(),impulse.lorentz.end());
        const auto heatBegin=sums.size();
        if(thermal_) {
            const auto& b=thermal_->balance();
            sums.insert(sums.end(),{b.energy,b.change,b.advectionOut,b.conductionOut,b.jouleInput,b.defectL1});
            if(transfer_)sums.insert(sums.end(),{b.exchange,b.exchangeL1});
        }
        // 截面仅积分已存的规范面条带。与全域收支同时求和，不为每个截面发起独立归约。
        const auto sectionBegin=appendSections(sums,grid_.h*grid_.h,volume_?&volume_->sweep:nullptr);
        const auto excessBegin=sums.size();
        if(audit)sums.insert(sums.end(),excess.begin(),excess.end());
        const auto convectBegin=sums.size();
        if(audit || grid_.model.boundedMomentum())
            sums.insert(sums.end(),{impulse.convectiveExcessMass,impulse.momentLimitedCells});
        const auto correctionBegin=sums.size();
        const auto& changes=momentum_.correctionChanges();
        sums.insert(sums.end(),changes.begin(),changes.end());
        const auto exchangeBegin=sums.size();
        if(grid_.model.tangentialExchange())
            sums.insert(sums.end(),geometry_.exchangeTotals.begin(),geometry_.exchangeTotals.end());
        auto feed=sums.size();
        for(std::size_t i=0;i<grid_.model.boundary.size();++i)
            if(grid_.model.boundary[i].faradaic)appendFeedBudget(sums,i,geometry_.inletGas[i]);
        const auto iterationBegin=sums.size();
        const auto& residual=momentum_.iterationResiduals();
        sums.insert(sums.end(),residual.begin(),residual.end());
        const auto continuityBegin=sums.size();
        if(grid_.model.relativeMomentum()) {
            sums.insert(sums.end(),impulse.continuity.begin(),impulse.continuity.end());
            sums.insert(sums.end(),impulse.continuityL1.begin(),impulse.continuityL1.end());
        }
        grid_.runtime.globalSum(sums);
        // 所有进程检查同一份全局量，不能只让日志进程在下一次集体调用之前退出。
        if(!std::all_of(sums.begin(),sums.end(),[](double x){return std::isfinite(x);}))
            throw std::runtime_error("Nonfinite global volume, impulse, work or torque in the projected interval");
        if(!SF::logFromThisProcess())return;
        const double transferArea=transfer_?sums[62]:0.;
        std::ostringstream s;
        s<<std::setprecision(17)<<"step="<<state_.step+1<<" time="<<state_.time+state_.dt<<" dt="<<state_.dt
            <<std::setprecision(16)<<" gas="<<sums[0];
        if(sums[0]>0.)s<<" yc="<<sums[1]/sums[0]<<" vy="<<sums[2]/sums[0]<<" vx="<<sums[25]/sums[0];
        s<<" mass="<<sums[3]<<" mx="<<sums[4]<<" my="<<sums[5]<<" kinetic="<<sums[6]
            <<" gasOut="<<sums[9]<<" massOut="<<sums[10]<<" gasDefect="<<sums[7]+sums[9]-transferArea
            <<" massDefect="<<sums[8]+sums[10]-grid_.model.gas.rho*transferArea<<" maxDiv="<<momentum_.divergence();
        for(std::size_t i=0;i<grid_.model.boundary.size();++i)
            if(grid_.model.boundary[i].faradaic)
                writeFaradaicBalance(s,i,spentCurrent_.at(i),sums,feed);
        writePressureSolve(s,momentum_.pressureProjection());
        if(!changes.empty()) {
            s<<" pressureCorrectors="<<changes.size();
            for(std::size_t k=0;k<changes.size();++k)
                s<<" correctionRms"<<k+1<<'='<<std::sqrt(sums[correctionBegin+k]/sums[29]);
            for(std::size_t k=0;k<residual.size();++k)
                s<<" momentumResidualRms"<<k+1<<'='<<std::sqrt(sums[iterationBegin+k]/sums[29]);
        }
        if(grid_.model.tangentialExchange())
            s<<" tangentialDemand="<<sums[exchangeBegin]<<" tangentialL1="<<sums[exchangeBegin+1]
             <<" opposedL1="<<sums[exchangeBegin+2]<<" limitedPairs="<<sums[exchangeBegin+3];
        s<<" massDefectL1="<<sums[26]<<" baseDivMeanAbs="<<sums[27]/sums[29]<<" pMeanAbs="<<sums[28]/sums[29];
        if(audit)s<<" excessOutgoingMass="<<sums[excessBegin]<<" excessOutgoingCells="<<sums[excessBegin+1]
                  <<" excessOutgoingGas="<<sums[excessBegin+2]<<" excessOutgoingLiquid="<<sums[excessBegin+3];
        if(audit || grid_.model.boundedMomentum())s<<" convectiveExcessMass="<<sums[convectBegin]
            <<" momentLimitedCells="<<sums[convectBegin+1];
        if(sums[32]>0.)s<<" faceRms="<<std::sqrt(sums[30]/sums[32])
                        <<" faceMismatchRms="<<std::sqrt(sums[31]/sums[32]);
        s<<" openingOut="<<sums[33]<<" openingBack="<<sums[34]<<" openingBackGas="<<sums[35]
         <<" backflowTangent="<<sums[36];
        for(int d=0;d<2;++d) {
            const char axis=d?'y':'x';
            double defect=sums[11+d]+sums[13+d]-sums[15+d]-sums[17+d]-sums[19+d]-sums[21+d]-sums[23+d];
            if(grid_.model.relativeMomentum()) {
                defect-=sums[continuityBegin+d];
                s<<" continuity"<<axis<<'='<<sums[continuityBegin+d]
                 <<" continuityL1"<<axis<<'='<<sums[continuityBegin+2+d];
            }
            if(transfer_)defect-=sums[63+d];
            if(lorentz_) {
                defect-=sums[electricBegin+d];
                s<<" lorentz"<<axis<<'='<<sums[electricBegin+d];
            }
            if(points) {
                defect-=sums[37+d];
                if(volume_) {
                    defect-=sums[56+d];
                    s<<" returnBuoyancy"<<axis<<'='<<sums[56+d]<<" particleBuoyancy"<<axis<<'='<<sums[58+d];
                }
                s<<" reaction"<<axis<<'='<<sums[37+d]<<" particleDrag"<<axis<<'='<<sums[39+d]
                 <<" particleWeight"<<axis<<'='<<sums[41+d]<<" particleDm"<<axis<<'='<<sums[43+d];
            }
            s<<" advOut"<<axis<<'='<<sums[13+d]<<" split"<<axis<<'='<<sums[15+d]
             <<" visc"<<axis<<'='<<sums[17+d]<<" grav"<<axis<<'='<<sums[19+d]
             <<" cap"<<axis<<'='<<sums[21+d]<<" press"<<axis<<'='<<sums[23+d]
             <<" momDefect"<<axis<<'='<<defect;
        }
        if(grid_.model.capillaryBalance==FDM::ImmiscibleInput::CapillaryBalance::ClosedSupport) {
            const auto& b=momentum_.capillaryBalance();
            s<<" closedSupports="<<b.interior<<" boundarySupports="<<b.boundary
             <<" capForceRaw="<<b.forceBefore<<" capForceBalanced="<<b.forceAfter
             <<" capTorqueRaw="<<b.torqueBefore<<" capTorqueBalanced="<<b.torqueAfter
             <<" capJumpChangeL2="<<b.change<<" capRemoteFaces="<<b.remoteFaces;
        }
        if(transfer_)s<<" gasTransfer="<<transferArea<<" transferMx="<<sums[63]<<" transferMy="<<sums[64]
                      <<" transferKinetic="<<sums[65]<<" totalGas="<<sums[0]+sums[50]
                      <<" totalGasDefect="<<sums[7]+sums[9]+sums[51];
        if(points)s<<" carrierDragPower="<<sums[45]<<" particleDragPower="<<sums[46]
                   <<" dragDissipation="<<sums[47]<<" carrierDragTorque="<<sums[48]<<" particleDragTorque="<<sums[49];
        if(points && response_==Response::CoupledImplicit)
            s<<" dragIterations="<<points->dragIterations<<" dragResidual="<<points->dragResidual;
        if(points && points->endDrift) {
            const auto& d=*points->endDrift;
            s<<" driftBound="<<d.bound<<" driftSpeed="<<d.speed<<" driftCourant="<<d.speed*state_.dt/grid_.h;
        }
        if(volume_)s<<" particleArea="<<sums[50]<<" particleAreaChange="<<sums[51]
                    <<" particleDefectX="<<sums[52]<<" particleDefectY="<<sums[53]
                    <<" particleSweepL1="<<sums[54]<<" liquidArea="<<sums[55]
                    <<" intrinsicDivMeanAbs="<<sums[60]/sums[29]<<" particleDefectL1="<<sums[61];
        if(thermal_) {
            const auto* b=sums.data()+heatBegin;
            s<<" heat="<<b[0]<<" heatChange="<<b[1]<<" heatAdvOut="<<b[2]<<" heatCondOut="<<b[3]
             <<" jouleInput="<<b[4]<<" heatDefect="<<(b[1]+b[2]+b[3]-b[4])<<" heatDefectL1="<<b[5];
            if(transfer_)s<<" heatExchange="<<b[6]<<" heatExchangeL1="<<b[7];
        }
        SF::broadcast("Volume ",s.str());
        if(work) {
            const auto* w=sums.data()+workBegin;
            std::ostringstream line;
            line<<std::setprecision(17)<<"step="<<state_.step+1<<" time="<<state_.time+state_.dt
                <<" cell="<<w[0]<<" face="<<w[1]<<" variance="<<w[2]<<" mismatch="<<w[3]
                <<" mismatchL1="<<w[4]<<" distribution="<<w[5]
                <<" capillaryCell="<<w[6]<<" correctionCell="<<w[7]<<" prescribedCell="<<w[8]
                <<" capillarySweep="<<w[9]<<" capillaryEnd="<<w[10]<<" correctionEnd="<<w[11]
                <<" startCuts="<<w[12]<<" startSeams="<<w[13]<<" endCuts="<<w[14]<<" endSeams="<<w[15];
            SF::broadcast("ProjectionWork ",line.str());
        }
        writeSections(sums,sectionBegin,volume_!=nullptr);
    }
public:
    explicit PlanarVolume(const EquationBindingInput& input)
        :VolumeInterval(input),
         shearRate_(input.numerical.immiscible->usesShearRate()?&current(input,"shearRate"):nullptr),
         grid_(state_.singlePatch(),a_.blockId,*input.services.executionRuntime,*input.numerical.immiscible),
         geometry_(grid_),momentum_(grid_) {
        // 圆盘与控制体的相交面积、通量和所有权积分必须使用同一个全局网格尺度。
        const auto& model=grid_.model;
        sections_=bindFluxSections(model,{grid_.left,grid_.bottom,0.},grid_.h,grid_.faces,[&](int c) {
            const auto cell=grid_.globalCell(c);
            return std::array<std::int64_t,3>{cell%grid_.width,cell/grid_.width,0};
        },runtime_);
        geometry_.initialize(old_,velocity_,momentum_.convectionDepth());
        for(int c:grid_.owned)pressure_[c]=model.pressure0;
        grid_.copy("volume.initialPressure",pressure_,1,1);
        if(model.resolvedParcels)
            parcels_=std::make_unique<ResolvedParcels>(grid_,current(input,"eulerGas"),current(input,"parcelGas"));
        if(input.numerical.particles) {
            particles_=std::make_unique<PlanarParticles>(grid_,*input.numerical.particles);
            response_=input.numerical.particles->response;
            volume_=particles_->displacement();
            transfer_=particles_->transfer();
            if(transfer_)conversion_=&current(input,"gasTransfer");
            if(volume_) {
                beta_=&current(input,"particleFraction");
                geometry_.checkLiquidSupport(old_,*volume_,GeometricTransport::LiquidStage::Initial);
            }
        }
        // 只有初始排液和纯液支撑核验完成后，分片账中的载液量才有确定的意义。
        if(parcels_ || model.components)prepareGas(old_,velocity_,volume_?&volume_->old:nullptr,state_.step,state_.time);
        if(parcels_)acceptGas(old_,state_.step,state_.time);
        if(input.numerical.electric || input.numerical.axialMagnetics) {
            potential_=&current(input,input.numerical.electric?"electricPotential":"magneticPotentialZ");
            conductivity_=&current(input,"electricalConductivity");
            currentDensity_=&current(input,"currentDensity");
            joule_=&current(input,"jouleHeating");
            lorentz_=&current(input,"lorentzForce");
        }
        if(input.numerical.electric) {
            if(input.numerical.electric->carrierVelocity==FDM::ElectricInput::Velocity::OppositeFaces)
                electricVelocity_=&current(input,"electricVelocity");
            auto* imposed=input.numerical.electric->magneticZGradient?&current(input,"magneticZ"):nullptr;
            const auto* access=imposed?imposed->workspaceAccess():nullptr;
            if(imposed && (!access || imposed->components!=1))
                throw std::invalid_argument("Spatial magneticZ needs a bound scalar on the same planar mesh");
            electric_=std::make_unique<PlanarElectric>(grid_,*input.numerical.electric,access?access->values:nullptr);
            if(imposed)state_.distributed.markModified(imposed->name,imposed->blockId);
            if(currentFeedback_ || storedFeed_) {
                for(const auto& face:grid_.faces)if(face.patch && face.patch->variableFeed())
                    bindFeedFace({face.axis,face.exterior,face.interior(),std::size_t(face.slot)},
                                 grid_.span(face.interior(),1-face.axis));
                if(storedFeed_)setStoredInlets();
                if(!feedCoupling_) {
                    if(currentFeedback_)prepareElectrode(old_,volume_?&volume_->old:nullptr);
                    momentum_.copyInlet();
                } else if(model.projectedStress())electrodeTrial_.resize(candidate_.size());
            }
        }
        // 开口的切向延拓要读相容的面流向。初始通量投影不改给定的格心 U、p。
        momentum_.initialFlux(old_,velocity_,volume_);
        if(feedCoupling_)closeElectrode(true);
        else if(currentFeedback_ || storedFeed_)momentum_.commitInlet();
        publish(old_,velocity_,volume_?&volume_->old:nullptr);
        if(electric_) {
            if(!feedCoupling_)electric_->solve(old_,velocity_,momentum_.fluidSpeed(),volume_?&volume_->old:nullptr);
            if(storedFeed_)checkSurfaceCurrent(electric_->faceCurrent());
            publishElectric(state_.step,state_.time);
        } else if(input.numerical.axialMagnetics) {
            induction_=&current(input,"magneticInduction");
            magnetic_=std::make_unique<PlanarAxialMagnetics>(grid_,*input.numerical.axialMagnetics);
            magnetic_->solve(old_,volume_?&volume_->old:nullptr);
            publishMagnetic(state_.step,state_.time);
        }
        if(model.thermal) {
            temperature_=&current(input,"T");
            thermal_=std::make_unique<PlanarThermal>(grid_,volume_,volume_?
                std::optional<double>(input.numerical.particles->sphere->density):std::nullopt);
            publishTemperature();
        }
        // 初始化求的是冲量。单独记录其残差，不把这次投影算作物理步。
        if(SF::logFromThisProcess()) {
            std::ostringstream log;
            log<<std::setprecision(17)<<"maxDiv="<<momentum_.divergence();
            writePressureSolve(log,momentum_.pressureProjection());
            SF::broadcast("InitialFlux ",log.str());
        }
        if(grid_.model.openingSampleInterval)
            geometry_.publishOpeningFlux(momentum_.speed(),velocity_,state_.step,state_.time,0.);
        if(particles_)particles_->report(old_,velocity_,geometry_,state_.step,state_.time);
        if(parcels_ || model.components)recordGas(state_.step,state_.time);
    }
    double stepSize() override {
        read();
        // 点运动、洛伦兹力和导热可在不同分区给出不同的时间上限。
        double cap=surfaceStepLimit();
        if(particles_)cap=particles_->stepLimit(limit_.cfl,cap,old_,velocity_);
        if(lorentz_) {
            const auto& m=grid_.model;
            const double capacity=volume_?1.-volume_->maximum:1.;
            const double density=std::min(capacity*m.liquid.rho,m.gas.rho);
            cap=electric_?electric_->stepLimit(limit_.cfl,cap,density):magnetic_->stepLimit(limit_.cfl,cap,density);
        }
        if(thermal_)cap=thermal_->stepLimit(old_,momentum_.fluidSpeed(),cap);
        // 本征速度可有散度。有限占位时，总面出入率不足以直接给出非守恒迎风式的格心权。
        if(volume_ && advectsDistance_) {
            const auto& u=momentum_.fluidSpeed();
            for(int c:grid_.owned)cap=Math::upwindStep<2>([&](int d,int s) {
                const int f=d*grid_.total+c-(s<0?grid_.stride[d]:0);
                return s*u[f]/grid_.span(c,d);
            },limit_.cfl,cap);
        }
        // 可达黏度是上限的函数。先在不同区代入局部值再归约流体步长，会使结果依赖切分。
        // 仅由全局配置给出的上限已相同。其他离散只需流体限步结束时的统一归约。
        if(momentum_.needsCommonStepBound() && (particles_ || lorentz_ || (thermal_ && grid_.model.thermal->conductivity))
           && grid_.runtime.distributed())
            cap=grid_.runtime.globalMinimum(cap);
        if(grid_.model.tangentialExchange())geometry_.prepareCirculation(momentum_.speed());
        const double stable=momentum_.stableStep(old_,velocity_,geometry_,state_.step,limit_.cfl,cap,particles_?particles_->forces():nullptr);
        // 仅在所有分区同一稳定区间内搜索。外层仍可为终点或输出把本次提议缩短。
        return particles_ && particles_->limitsByContact()?particles_->contactLimit(stable):stable;
    }
    void snapshot() override {
        VolumeInterval::snapshot();
        // 实际 dt 已包含输出事件及终点限制。两相必须使用同一区间、同一组点冲量。
        if(response_==Response::FrozenExponential)particles_->freezeResponse(velocity_,state_.dt);
        else if(response_==Response::CoupledImplicit)particles_->coupledResponse(old_,velocity_,state_.dt);
    }
    void sweep() override {
        check(volume_?Version::Displaced:Version::Old,"volume.sweep");
        // 守恒核对的电流与分段扫掠同版，不能读压力校正后由新电导率得到的端点电流。
        if(electric_)for(std::size_t i=0;i<spentCurrent_.size();++i)
            if(grid_.model.boundary[i].faradaic)spentCurrent_[i]=electric_->terminalCurrent(i);
        if(storedFeed_)advanceSurface(electric_->faceCurrent());
        if(grid_.model.samplePressureResponse(state_.step+1))startLength_=geometry_.interfaceLengths(old_);
        // 首向扫掠后，法向将属于中间态。采样不连续时必须先用本步真实初值重新识别。
        if(sampleComponents() && grid_.model.components->sweptGas && aperture_.previous.labels.empty())
            aperture_.previous.labels=geometry_.gasLabels(old_,Connection::Aperture);
        // 面速冻结。分段动量在本段面质量仍有效时消费，截面、连通性与步首动量读取最终累加量。
        const bool sync=grid_.model.subcycleMomentum();
        for(int sub=0;sub<grid_.model.sweepSubcycles;++sub) {
            const auto& before=geometry_.sweep(old_,momentum_.speed(),state_.dt,state_.step+1,sub,volume_);
            if(sync)momentum_.convectSubcycle(before,velocity_,geometry_,state_.dt,sub,state_.step);
            if(thermal_) {
                // 末段的相通量随后会被全步累计量覆盖。先把真实给体与条带配对，再让下一段读本段平衡温度。
                thermal_->sweep(*temperature_,grid_.model.thermal->jouleHeating?joule_:nullptr,
                                old_,geometry_,state_.dt,state_.step%2,sub);
                if(sub+1<grid_.model.sweepSubcycles)
                    thermal_->equilibrate(*temperature_,old_,geometry_.alpha,sub+1);
            }
            geometry_.finishSweep(old_,before,state_.step+1,sub);
        }
        for(auto& section:sections_)for(auto& f:section) {
            const int slot=int(f.slot);
            f.gas=geometry_.sweptGas(slot);
            f.liquid=geometry_.sweptLiquid(slot);
            f.mass=geometry_.massFlux[slot];
        }
        version_=Version::Swept;
    }
    void transportHeat() override {
        check(Version::Swept,"heat.transport");
        // 末段热流属于温度工作区。用实际末态热容和累计收支形成唯一的全步温度候选。
        thermal_->equilibrate(*temperature_,old_,geometry_.alpha,grid_.model.sweepSubcycles);
        if(!transfer_)thermal_->finalize(*temperature_,old_,geometry_.alpha,nullptr);
        version_=Version::Heated;
    }
    void transportDistance() override {
        check(thermal_?Version::Heated:Version::Swept,"distance.advect");
        geometry_.transportDistance(momentum_.fluidSpeed(),state_.dt);
        version_=Version::Transported;
    }
    void correctDistance() override {
        check(Version::Transported,"interface.correct");
        geometry_.correctDistance();
        version_=Version::Geometry;
    }
    void rebuild() override {
        check(thermal_?Version::Heated:Version::Swept,"interface.rebuild");
        geometry_.rebuild(geometry_.alpha);
        version_=Version::Geometry;
    }
    void predict() override {
        const bool local=version_==Version::LocalProjected && grid_.model.projectedConvection();
        const bool repeat=grid_.model.projectedStress() && (local || version_==Version::Projected);
        check(local?Version::LocalProjected:repeat?Version::Projected:
              currentFeedback_ && !feedCoupling_ && !transferPredictor_?Version::FaceCurrent:Version::Geometry,"momentum.predict");
        if(!repeat) {
            if(feedCoupling_)momentum_.startInletTrial();
            if(storedFeed_)setStoredInlets();
        }
        const auto* projected=repeat?&candidate_:nullptr;
        momentum_.predictCells(old_,velocity_,geometry_,state_.dt,state_.step,particles_?particles_->forces():nullptr,projected);
        version_=Version::Inertial;
        if(!transferPredictor_)predictFaces(projected);
    }
    void predictFaces(const Array* projected) {
        // 首轮格心应力只读步首迹。至此交接前后两种顺序都已写齐入口，可一并发布两层。
        // 动生迭代结束时另发收敛迹，只有重装应力提前需要暂存面新值。
        if(!projected && (feedCoupling_ ? storedFeed_ && grid_.model.projectedStress()
                                         : currentFeedback_ || storedFeed_))
            momentum_.copyInlet();
        momentum_.predictFaces(velocity_,geometry_,state_.dt,state_.step,
                               electric_?&electric_->force():magnetic_?&magnetic_->force():nullptr,projected);
        version_=Version::Predicted;
    }
    void project(bool anotherCorrection) override {
        if(transferPredictor_) {
            check(currentFeedback_ && !feedCoupling_?Version::FaceCurrent:Version::Exchanged,"volume.project face assembly");
            predictFaces(nullptr);
        }
        check(Version::Predicted,"volume.project");
        momentum_.project(pressure_);
        if(feedCoupling_ && !anotherCorrection) {
            version_=Version::ElectrodeTrial;
            return;
        }
        // 本格守恒候选仍用于下一轮的改变量。联立对流只读取另行发布的对角迭代值。
        // 末轮、未定轮次和应力单独重算都要发布完整候选，保证后续所有模板已就绪。
        std::optional<int> depth;
        if(!anotherCorrection || !grid_.model.projectedConvection())
            depth=projectionDepth();
        momentum_.recoverProjection(pressure_,&velocity_,candidate_,geometry_,state_.dt,depth);
        if(!anotherCorrection && (currentFeedback_ || storedFeed_))momentum_.commitInlet();
        if(!anotherCorrection && currentFeedback_)
            electric_->solve(geometry_.alpha,candidate_,momentum_.fluidSpeed(),volume_?&volume_->next:nullptr);
        if(!anotherCorrection && momentum_.projectionWork())
            projectedLength_=geometry_.interfaceLengths(geometry_.alpha);
        version_=depth?Version::Projected:Version::LocalProjected;
    }
    void trace() override {
        check(Version::Projected,"particle.trace");
        particles_->trace(velocity_,state_.dt);
        version_=Version::Routed;
    }
    void drift() override {
        check(volume_?Version::Old:Version::Projected,"particle.drift");
        particles_->drift(state_.dt);
        version_=Version::Drifted;
    }
    void accelerate() override {
        check(Version::Drifted,"particle.accelerate");
        particles_->accelerate(old_,velocity_,state_.dt);
        version_=volume_?Version::Accelerated:Version::Routed;
    }
    void coalesce() override {
        check(Version::Accelerated,"particle.coalesce");
        particles_->coalesce(state_.dt);
        version_=Version::Collided;
    }
    void displace() override {
        check(particles_->hasCoalescence()?Version::Collided:Version::Accelerated,"particle.displace");
        particles_->displace(state_.step%2);
        version_=Version::Displaced;
    }
    void accelerateInLiquid() override {
        check(Version::Drifted,"particle.accelerate");
        particles_->accelerateInLiquid(old_,velocity_,geometry_.alpha,candidate_,state_.dt);
        version_=Version::Routed;
    }
    void transferGas() override {
        check(transferPredictor_?Version::Inertial:Version::Projected,"particle.transfer");
        auto& carrier=transferPredictor_?momentum_.predictedVelocity():candidate_;
        const bool changed=particles_->transferGas(geometry_,carrier,state_.time,state_.time+state_.dt,state_.step+1,
                                                   thermal_?&thermal_->donorTemperature():nullptr,
                                                   transferPredictor_?momentum_.predictedStressChange():nullptr);
        if(changed) {
            // 只查新端点。已完成的分向区间可以有刚捕获的气相，也可以有刚交还的点占位。
            geometry_.checkLiquidSupport(geometry_.alpha,*volume_,GeometricTransport::LiquidStage::Exchanged);
            if(!transferPredictor_) {
                // 后置交接保持无散总面速度。前置交接的面速度尚未形成，predictFaces 才同步预测值。
                grid_.copy("volume.exchangedVelocity",candidate_,2,momentum_.convectionDepth());
                momentum_.recoverCarrier(volume_->next);
            }
        }
        if(thermal_)thermal_->finalize(*temperature_,old_,geometry_.alpha,&transfer_->thermalMoments);
        version_=Version::Exchanged;
    }
    void partition() {
        check(particles_ && !volume_?Version::Routed:Version::Projected,"volume.partition");
        prepareGas(geometry_.alpha,candidate_,volume_?&volume_->next:nullptr,state_.step+1,state_.time+state_.dt);
        version_=Version::Partitioned;
    }
    Version endOfTransport() const {
        return transfer_ && !transferPredictor_?Version::Exchanged:parcels_?Version::Partitioned:particles_ && !volume_?Version::Routed:Version::Projected;
    }
    void charge() override {
        if(feedCoupling_) {
            check(Version::ElectrodeTrial,"electric.charge");
            closeElectrode(false);
            version_=Version::Projected;
            return;
        }
        if(currentFeedback_) {
            check(transferPredictor_?Version::Exchanged:Version::Geometry,"electric.charge");
            prepareElectrode(geometry_.alpha,volume_?&volume_->next:nullptr);
            version_=Version::FaceCurrent;
            return;
        }
        check(endOfTransport(),"electric.charge");
        electric_->solve(geometry_.alpha,candidate_,momentum_.fluidSpeed(),volume_?&volume_->next:nullptr);
        version_=Version::Charged;
    }
    void magneticBalance() {
        check(endOfTransport(),"magnetic.balance");
        magnetic_->solve(geometry_.alpha,volume_?&volume_->next:nullptr);
        version_=Version::Magnetized;
    }
    void accept() override {
        check(electric_ && !currentFeedback_?Version::Charged:magnetic_?Version::Magnetized:endOfTransport(),"volume.accept");
        const int step=state_.step+1;
        const double time=state_.time+state_.dt;
        if(storedFeed_)checkSurfaceCurrent(electric_->faceCurrent());
        if(!parcels_ && grid_.model.components)prepareGas(geometry_.alpha,candidate_,nullptr,step,time);
        if(parcels_)acceptGas(geometry_.alpha,step,time);
        publish(geometry_.alpha,candidate_,volume_?&volume_->next:nullptr);
        if(thermal_)publishTemperature();
        if(electric_)publishElectric(step,time);
        if(magnetic_)publishMagnetic(step,time);
        if(particles_) {
            particles_->accept();
            particles_->report(geometry_.alpha,candidate_,geometry_,state_.step+1,state_.time+state_.dt);
        }
        report();
        if(volume_ && volume_->sample(step))momentum_.publishParticleFaces(step,time);
        if(grid_.model.openingSampleInterval)
            geometry_.publishOpeningFlux(momentum_.speed(),candidate_,step,time,state_.dt);
        if(grid_.model.wallSampleInterval)geometry_.publishWallSweeps(step,time);
        if(grid_.model.splitSampleInterval)geometry_.publishSplitNormals(step,time);
        if(grid_.model.correctionSampleInterval || grid_.model.departureSampleInterval)
            geometry_.publishSweepSamples(step,time);
        if(grid_.model.tractionSampleInterval)momentum_.publishWallTraction(step,time);
        if(grid_.model.interiorShearSampleInterval)momentum_.publishInteriorShear(step,time);
        if(grid_.model.stressSampleInterval)momentum_.publishStressTransfer(step,time);
        if(grid_.model.responseSampleInterval)momentum_.publishPressureResponse(step,time);
        if(parcels_ || grid_.model.components)recordGas(step,time);
        // 等所有步首/步末对照及采样都已消费，才轮换存储。相量含三层，速度覆盖下步重构。
        // 下一次 read 仍从物理场读取规范行。邻区沿用同一代次唯一持有者已经发出的值。
        if(storedFeed_)commitSurface();
        old_.swap(geometry_.alpha);
        velocity_.swap(candidate_);
        version_=Version::Accepted;
    }
};

BoundEquation bindConductorOperator(const EquationBindingInput& input) {
    const auto& model=input.numerical.electric;
    auto* runtime=input.services.executionRuntime;
    if(!runtime || !model || !model->conductor || input.numerical.immiscible || !input.residuals.empty())
        throw std::invalid_argument("electric.charge needs the prescribed conductor, an execution runtime and no external residual samplers");
    const bool magnetic=input.call.backendOperation=="magnetic.selfField";
    const bool thermal=input.call.backendOperation=="heat.conduction";
    if((!magnetic && !thermal && input.call.backendOperation!="electric.charge") ||
       (magnetic && !model->selfField) || (thermal && !model->conductor->heatConduction))
        throw std::invalid_argument("The conductor operation needs its declared steady equation and materials");
    const int block=current(input,input.call.target.symbol).blockId;
    auto& port=input.ports.conductor;
    if((model->selfField || model->conductor->heatConduction) && !port)port=std::make_shared<ConductorFaces>();
    BoundEquation result;
    result.install=[&state=input.state,block,runtime,model,magnetic,thermal,faces=port,op=input.call.backendOperation,
                    provider=input.call.backendProvider](Run::OpRegistry& ops){
        ops.bind(op,provider,[&state,block,runtime,model,magnetic,thermal,faces]{
            if(thermal)solveConductorHeat(state.singlePatch(),block,*runtime,*model,*faces,state);
            else if(magnetic)solveConductorMagnetics(state.singlePatch(),block,*runtime,*model,*faces,state);
            else solveConductorCurrent(state.singlePatch(),block,*runtime,*model,state,faces.get());
        });
    };
    return result;
}

BoundEquation bindVolumeOperator(const EquationBindingInput& input) {
    if(!input.services.executionRuntime || !input.numerical.immiscible || !input.residuals.empty())
        throw std::invalid_argument("Volume projection requires a bound execution runtime, phase properties and no external residual samplers");
    auto& shared=input.ports.volume;
    const auto& op=input.call.backendOperation;
    BoundEquation result;
    const bool displacement=input.numerical.particles && input.numerical.particles->maximumFraction;
    if(op=="volume.sweep" && input.call.equationMethod!=input.numerical.immiscible->transportMethod())
        throw std::invalid_argument("volume.sweep binding and the declared phase transport must agree");
    const auto* cloud=input.numerical.particles.get();
    const bool transfer=op=="particle.transfer" || op=="particle.transferPredictor";
    if(cloud && (op=="particle.trace" || op=="particle.accelerate" || transfer || op=="particle.displace")) {
        const auto& m=input.call.equationMethod;
        const bool spline=m=="QuadraticSplineTracer" || m=="QuadraticSplineStokes" || m=="FrozenSplineVelocity" || m=="CoupledSplineVelocity" ||
                          m=="SplitQuadraticSpline" || m=="GasSplineQuadrature";
        if(spline!=cloud->quadratic())
            throw std::invalid_argument(op+" requires the same shape as particle interpolation, deposition and gas mapping");
    }
    if(cloud && (op=="particle.drift" || op=="particle.accelerate" || (op=="momentum.predict" && cloud->representativeCount))) {
        const auto& method=input.call.equationMethod;
        const bool interval=method=="FrozenStokesDrift" || method=="FrozenStokesVelocity" || method=="FrozenTrilinearVelocity" || method=="FrozenSplineVelocity" || method=="ConsistentMomentumWithMeanDrag";
        const bool endpoint=method=="CoupledStokesEndDrift";
        const bool coupled=endpoint || method=="CoupledStokesDrift" || method=="CoupledStokesVelocity" || method=="CoupledTrilinearVelocity" || method=="CoupledSplineVelocity" || method=="ConsistentMomentumWithImplicitDrag";
        if(op=="particle.drift" && endpoint!=cloud->endDrift())
            throw std::invalid_argument("particle.drift must use the driftVelocity selected for the accepted drag response");
        if(interval!=(cloud->response==FDM::ParticleInput::Response::FrozenExponential) ||
           coupled!=(cloud->response==FDM::ParticleInput::Response::CoupledImplicit))
            throw std::invalid_argument(op+" must use the same stokesResponse as the particle motion and reaction");
    }
    if(op=="particle.coalesce" && cloud && cloud->binarySticking) {
        const bool entry=cloud->binarySticking==FDM::ParticleInput::Detection::FrozenEntry;
        if(entry!=(input.call.equationMethod=="FrozenFirstContact") ||
           (entry && cloud->response!=FDM::ParticleInput::Response::FrozenExponential))
            throw std::invalid_argument("particle.coalesce requires a trajectory consistent with the time bound and the selected drag response");
    }
    if(op==(displacement?"particle.drift":"volume.sweep")) {
        if(shared)throw std::invalid_argument("Repeated startup operation in one volume interval");
        if(input.numerical.immiscible->spatial())shared=std::make_shared<SpatialVolume>(input);
        else shared=std::make_shared<PlanarVolume>(input);
        result.interval.stepSize=[p=shared]{return p->stepSize();};
        if(cloud && cloud->gasTransfer)result.interval.endpointPeriod=cloud->gasTransfer->capturePeriod;
        result.interval.snapshot=[p=shared]{p->snapshot();};
        result.interval.accept=[p=shared]{p->accept();};
    }
    if(!shared)throw std::invalid_argument("Missing shared volume interval for "+op);
    void (VolumeInterval::*call)()=nullptr;
    if(op=="volume.sweep")call=&VolumeInterval::sweep;
    else if(op=="heat.transport" && input.numerical.immiscible->thermal)call=&VolumeInterval::transportHeat;
    else if(op=="distance.advect")call=&VolumeInterval::transportDistance;
    else if(op=="interface.correct")call=&VolumeInterval::correctDistance;
    else if(op=="interface.rebuild")call=&VolumeInterval::rebuild;
    else if(op=="momentum.predict")call=&VolumeInterval::predict;
    else if(op=="electric.charge" && input.numerical.electric)call=&VolumeInterval::charge;
    else if(cloud && op=="particle.trace" && !cloud->sphere)call=&VolumeInterval::trace;
    else if(cloud && op=="particle.drift" && cloud->sphere)call=&VolumeInterval::drift;
    else if(cloud && op=="particle.accelerate" && cloud->sphere)
        call=cloud->addedMassCoefficient?&VolumeInterval::accelerateInLiquid:&VolumeInterval::accelerate;
    else if(op=="particle.coalesce" && cloud && cloud->binarySticking)call=&VolumeInterval::coalesce;
    else if(op=="particle.displace" && displacement)call=&VolumeInterval::displace;
    else if(transfer && cloud && cloud->gasTransfer)call=&VolumeInterval::transferGas;
    else if(op=="magnetic.selfField" && input.numerical.electric && input.numerical.electric->selfField) {
        auto space=std::dynamic_pointer_cast<SpatialVolume>(shared);
        if(!space)throw std::invalid_argument("magnetic.selfField needs a three-dimensional volume interval");
        result.install=[p=std::move(space),op,provider=input.call.backendProvider](Run::OpRegistry& ops){
            ops.bind(op,provider,[p]{p->magnetize();});
        };
        return result;
    }
    else if(op=="volume.project") {
        result.install=[p=shared,op,provider=input.call.backendProvider](Run::OpRegistry& ops){
            ops.bind(op,provider,[p](const Run::ExecutionContext& context) {
                p->project(context.continuingLoop==System::projectionPressureLoop);
            });
        };
        return result;
    }
    else {
        auto planar=std::dynamic_pointer_cast<PlanarVolume>(shared);
        void (PlanarVolume::*extra)()=nullptr;
        if(op=="magnetic.balance" && input.numerical.axialMagnetics)extra=&PlanarVolume::magneticBalance;
        else if(input.numerical.immiscible->resolvedParcels && op=="volume.partition")extra=&PlanarVolume::partition;
        if(!planar || !extra)throw std::invalid_argument("Unbound volume equation operation "+op);
        result.install=[p=std::move(planar),extra,op,provider=input.call.backendProvider](Run::OpRegistry& ops){
            ops.bind(op,provider,[p,extra]{((*p).*extra)();});
        };
        return result;
    }
    result.install=[p=shared,call,op,provider=input.call.backendProvider](Run::OpRegistry& ops){
        ops.bind(op,provider,[p,call]{((*p).*call)();});
    };
    return result;
}
} // namespace SF::SolverAlgorithm
