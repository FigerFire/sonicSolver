/// @file SF_volumeProjection.cpp
/// @brief 编译相输运和面投影，或给定导体的稳态电流、自磁场与焦耳导热，不推进时钟。
#include "SF_volumeProjection.h"
#include "SF_numericalSystem.h"
#include <string_view>
#include "models/physics/interfaceModel/SF_immiscibleEquations.h"
#include "core/system/SF_operationIds.h"
#include "models/physics/interfaceModel/SF_particleEquations.h"
#include "models/physics/interfaceModel/SF_electricEquations.h"
#include "models/physics/interfaceModel/SF_electrodeEquations.h"
#include "models/physics/interfaceModel/SF_axialMagneticEquations.h"
#include "models/physics/interfaceModel/SF_thermalEquations.h"

namespace SF::System {
namespace {
// 读已注册的点相加速度式，反力必须选择同一个闭合。下面仍逐项核对整份规范方程。
bool correctedDrag(const FormulaExpr& term) {
    if(term.kind()==FormulaExpr::Kind::Operator && term.name()=="schillerNaumann")return true;
    for(const auto& child:term.arguments())if(correctedDrag(child))return true;
    return false;
}
enum class Role { Volume,Heat,Distance,Reconstruct,Correct,Momentum,Projection,Tracer,Drift,Acceleration,Collision,Displacement,Allocation,Transfer,Current,Magnetic,SelfField,Conduction };
struct Method {
    Role role;
    const char *equation,*target,*method,*operation,*description;
    const char* exponential=nullptr; ///< 同一方程由冻结解析响应给出位置、速度或反作用冲量时的离散方法。
    const char* implicit=nullptr; ///< 旧速漂移、双向阻力隐式子步及其反力共用的响应。
    const char* endDrift=nullptr; ///< 位置取同次隐式阻力子步的终检球速。
};
constexpr Method methods[]={
    {Role::Volume,"volumeFraction","alpha","SplitPLIC","volume.sweep",
        "Weymouth-Yue split PLIC; one signed phase sweep per face"},
    {Role::Volume,"volumeFraction","alpha","SplitVanLeer","volume.sweep",
        "Weymouth-Yue split bounded axial van Leer profile; one signed phase sweep per face"},
    {Role::Volume,"volumeFraction","alpha","UnsplitPLIC","volume.sweep",
        "unsplit PLIC, symmetric disjoint donor partitions, one signed mass flux per face"},
    {Role::Volume,"volumeFraction","alpha","UnsplitFCT","volume.sweep",
        "unsplit flux correction, one outgoing gas/liquid inventory per donor, one mass flux per face"},
    {Role::Heat,"heatTransport","T","PhaseUpwindHeat","heat.transport",
        "conservative phase enthalpy on the actual gas and liquid sweeps, equilibrium T at acceptance"},
    {Role::Distance,"levelSetTransport","distance","DistancePredictor","distance.advect",
        "old projected intrinsic carrier velocity, first-order upwind non-conservative distance predictor"},
    {Role::Reconstruct,"interfaceDistance","distance","ReconstructedDistance","interface.rebuild",
        "area-constrained cuts, signed distance, wall angle and curvature"},
    {Role::Correct,"interfaceDistance","distance","CoupledDistance","interface.correct",
        "coupled level set gradient and volume reconstruction, geometric redistance, contact angle, curvature"},
    {Role::Momentum,"momentum","U","ConsistentMomentum","momentum.predict",
        "shared phase mass flux, reconstructed donor momentum, symmetric stress and balanced face force","ConsistentMomentumWithMeanDrag","ConsistentMomentumWithImplicitDrag"},
    {Role::Projection,"continuity","p","VariableFaceProjection","volume.project",
        "variable-density pressure projection; pressure and capillarity share a face difference"},
    {Role::Tracer,"particleMotion","particlePosition","BilinearTracer","particle.trace",
        "old-time bilinear U at X, explicit tracer displacement and host migration"},
    {Role::Tracer,"particleMotion","particlePosition","TrilinearTracer","particle.trace",
        "old-time trilinear U at X, explicit tracer displacement and host migration"},
    {Role::Tracer,"particleMotion","particlePosition","QuadraticSplineTracer","particle.trace",
        "old-time quadratic spline U at X, explicit tracer displacement and host migration"},
    {Role::Drift,"particleMotion","particlePosition","ParticleDrift","particle.drift",
        "explicit displacement by old particle velocity, defer migration until velocity is ready","FrozenStokesDrift","CoupledStokesDrift","CoupledStokesEndDrift"},
    {Role::Acceleration,"particleMomentum","particleVelocity","BilinearStokes","particle.accelerate",
        "old-time bilinear U and alpha, sphere drag and host migration","FrozenStokesVelocity","CoupledStokesVelocity"},
    {Role::Acceleration,"particleMomentum","particleVelocity","TrilinearStokes","particle.accelerate",
        "old-time trilinear U and alpha, sphere drag and host migration","FrozenTrilinearVelocity","CoupledTrilinearVelocity"},
    {Role::Acceleration,"particleMomentum","particleVelocity","QuadraticSplineStokes","particle.accelerate",
        "old-time quadratic spline U and alpha, adjoint transfer of any reaction","FrozenSplineVelocity","CoupledSplineVelocity"},
    {Role::Collision,"particleCoalescence","particleDiameter","SweptChord","particle.coalesce",
        "minimum centre separation over simultaneous chords; binary sticking at mass centroid before the displacement sweeps","FrozenFirstContact"},
    {Role::Displacement,"particleOccupancy","particleFraction","SplitBilinear","particle.displace",
        "deposit the two particle sweeps before phase transport, then transfer candidate records; SUM by cell and ID, canonical face COPY"},
    {Role::Displacement,"particleOccupancy","particleFraction","SplitTrilinear","particle.displace",
        "three cumulative volume sweeps before phase transport, SUM by cell and ID, canonical face COPY"},
    {Role::Displacement,"particleOccupancy","particleFraction","SplitQuadraticSpline","particle.displace",
        "tensor quadratic B-spline deposition, exact cumulative differences and continuous endpoint derivative; common face occupancy and volume rate"},
    {Role::Transfer,"particleGasTransfer","gasTransfer","GasCellQuadrature","particle.transfer",
        "signed endpoint exchange between Euler gas and independently moving records at fixed total flux and conserved integrated momentum"},
    {Role::Transfer,"particleGasTransfer","gasTransfer","GasSplineQuadrature","particle.transfer",
        "signed endpoint exchange, B-spline spreading and compensating neighbour liquid displacement at capture"},
    {Role::Allocation,"parcelAllocation","parcelGas","ResolvedGasPartition","volume.partition",
        "co-moving resolved parcels, one-to-one transport by the signed phase sweeps and exact signed gas footprint exchange"},
    {Role::Current,"currentContinuity","electricPotential","HarmonicCurrent","electric.charge",
        "charge-conserving potential solve after phase handoff; harmonic conductance, face current COPY and carrier Lorentz force for the next interval"},
    {Role::SelfField,"vectorAmpere","magneticVectorPotential","StaggeredAmpere","magnetic.selfField",
        "magnetostatic field from canonical face J, Coulomb gauge and magnetic insulation"},
    {Role::Conduction,"jouleConduction","T","HalfCellConduction","heat.conduction",
        "steady Fourier heat flux balancing bulk Joule power, independent of magnetic self-field"},
    {Role::Magnetic,"axialAmpere","magneticPotentialZ","HalfCellAmpere","magnetic.balance",
        "magnetostatic potential after phase handoff; axial current by area, oriented Ampere flux COPY and carrier Lorentz force for the next interval"}
};
bool spline(const Method& m) {
    const std::string_view name(m.method);
    return name=="QuadraticSplineTracer" || name=="QuadraticSplineStokes" ||
           name=="SplitQuadraticSpline" || name=="GasSplineQuadrature";
}
// 线性张量积在平面和整块上有不同的实际支撑，样条则由维度展开每轴三个自由度。
bool compatiblePointShape(const Method& m,bool spatial) {
    if((m.role!=Role::Tracer && m.role!=Role::Acceleration && m.role!=Role::Displacement) || spline(m))return true;
    const std::string_view name=m.method;
    return spatial==(name=="TrilinearTracer" || name=="TrilinearStokes" || name=="SplitTrilinear");
}
/// 每侧必须能从生成量追到实际法速。暂存支路还需要面库存、守恒和释放律。
/// HOW 排序和 WHICH 的成员绑定以同一份 WHAT/STATE 为准。
std::vector<Physics::Electric::GasElectrode> electrodeEquations(const EquationRegistry& registry,
                                                                 const StateRegistry& state) {
    std::vector<Physics::Electric::GasElectrode> result;
    for(std::size_t i=0;i<FDM::InterfacePatch::sides.size();++i) {
        Physics::Electric::GasElectrode face(i);
        const bool mass=registry.contains(face.productionId()),speed=registry.contains(face.deliveryId());
        if(mass!=speed || mass!=state.contains(face.rate.name()) || mass!=state.contains(face.speed.name()) ||
           (mass && !state.contains(face.current.name())))
            throw std::invalid_argument("Incomplete electrode mass, velocity and current declarations on "+face.side);
        const bool stored=registry.contains(face.storageId());
        if(stored!=registry.contains(face.releaseId()) || stored!=state.contains(face.inventory().name()) ||
           stored!=state.contains(face.generated().name()) || stored!=state.contains(face.initial().name()) ||
           stored!=state.contains(face.residence().name()) || (stored && !mass))
            throw std::invalid_argument("Incomplete electrode storage and release on "+face.side);
        if(mass)result.push_back(std::move(face));
    }
    return result;
}
bool requiresCurrent(const std::vector<Physics::Electric::GasElectrode>& faces,const StateRegistry& state) {
    return std::any_of(faces.begin(),faces.end(),[&](const auto& face){
        // 一阶面释放只读已接受的电流。定势端也不形成同端点速度与电流之间的代数环。
        return !state.contains(face.inventory().name()) && !state.at(face.current.name()).constantValue;
    });
}
bool selected(Role role,const EquationRegistry& registry) {
    const bool advectDistance=registry.contains("levelSetTransport");
    if(role==Role::Heat)return registry.contains("heatTransport");
    if(role==Role::Current)return registry.contains("currentContinuity");
    if(role==Role::Magnetic)return registry.contains("axialAmpere");
    if(role==Role::SelfField)return registry.contains("vectorAmpere");
    if(role==Role::Conduction)return registry.contains("jouleConduction");
    if(role==Role::Collision)return registry.contains("particleCoalescence");
    if(role==Role::Displacement)return registry.contains("particleOccupancy");
    if(role==Role::Transfer)return registry.contains("particleGasTransfer");
    if(role==Role::Allocation)return registry.contains("parcelAllocation");
    if(role==Role::Tracer)return registry.contains("particleMotion") && !registry.contains("particleMomentum");
    if(role==Role::Drift || role==Role::Acceleration)
        return registry.contains("particleMotion") && registry.contains("particleMomentum");
    if(role==Role::Distance || role==Role::Correct)return advectDistance;
    if(role==Role::Reconstruct)return !advectDistance;
    return true;
}
}
void appendVolumeProjection(ExecutionProgram& how,std::vector<NumericalBinding>& bindings,const RawEquationSystem& raw,
                            const FDM::ImmiscibleInput& phases,const FDM::ParticleInput* particles,int pressureCorrectors,bool transferPredictor) {
    const auto& registry=raw.registry;
    if(how.explicitOrder || !how.root.children.empty())
        throw std::invalid_argument("Projection already defines a physical interval; conflicting execution scopes");
    if(pressureCorrectors<1 || (pressureCorrectors>1)!=phases.projectedStress())
        throw std::invalid_argument("Projection must pair repeated pressure solves with projected stress reassembly");
    const Provenance origin{OriginKind::BuiltinPreset,"Projection"};
    how.root=How::scope(ExecutionKind::Sequence,"projection");
    Order order=10;
    // 排液通量要先于相输运 可读。只有依赖旧态力的球能在流体投影前完成这两条轨迹方程。
    const bool displacement=registry.contains("particleOccupancy");
    // 静电直供只需输运后的物性。两种维度都在压力循环前求电流，保留步首力供每轮重装。
    // 交接若改变相量，先按预测动量完成交接，随后才允许计算电导和法向电流。
    const bool feed=requiresCurrent(electrodeEquations(registry,raw.state),raw.state);
    const bool movingFeed=feed && registry.contains("currentContinuity") &&
        dependsOn(registry.at("currentContinuity").lhs,phases.spatial()?"magneticInduction":"magneticZ");
    if(transferPredictor && pressureCorrectors>1)
        throw std::invalid_argument("Projection.gasTransferStage: predictedMomentum needs one pressure correction; repeated stress assembly would replace the exchanged predictor");
    if(feed && registry.contains("particleGasTransfer") && !transferPredictor)
        throw std::invalid_argument("current: solved cannot use pre-projection conductivity with gas transfer changing the resolved fractions after projection; select Projection.gasTransferStage: predictedMomentum");
    const auto group=[&](Role role) {
        if(displacement && (role==Role::Drift || role==Role::Acceleration || role==Role::Collision || role==Role::Displacement))return 0;
        if(transferPredictor) {
            // 点运动与实际扫掠只做一次。转换消费单元动量，压力面系数在转换后按新占位组装。
            if(role==Role::Volume || role==Role::Heat || role==Role::Distance ||
               role==Role::Reconstruct || role==Role::Correct || role==Role::Momentum)return 1;
            if(role==Role::Transfer)return 2;
            if(feed && !movingFeed && role==Role::Current)return 3;
            if(role==Role::Projection)return 4;
            return 5;
        }
        if(!feed)return 1;
        if(role==Role::Current || (movingFeed && role==Role::SelfField))return 2;
        if(movingFeed && role==Role::Projection)return 1;
        if(!movingFeed && role==Role::Momentum)return 3;
        if(role==Role::Volume || role==Role::Heat || role==Role::Distance ||
           role==Role::Reconstruct || role==Role::Correct || role==Role::Momentum)return 1;
        return 3;
    };
    for(int stage=0;stage<=(transferPredictor?5:feed?3:1);++stage)for(const auto& entry:methods)if(group(entry.role)==stage && selected(entry.role,registry)) {
        if(!compatiblePointShape(entry,phases.spatial()))continue;
        if(entry.role==Role::Volume && std::string_view(entry.method)!=phases.transportMethod())continue;
        if((entry.role==Role::Tracer || entry.role==Role::Acceleration || entry.role==Role::Displacement ||
            entry.role==Role::Transfer) && spline(entry)!=(particles && particles->quadratic()))continue;
        // 这里的迭代是重算应力与压力。动生供气的法速迭代固定应力，只在端点的电磁约束内部进行。
        if(pressureCorrectors>1 && entry.role==Role::Momentum)
            how.root.children.push_back(How::loop(projectionPressureLoop,pressureCorrectors,{},order,origin));
        auto& calls=pressureCorrectors>1 && (entry.role==Role::Momentum || entry.role==Role::Projection)?
            how.root.children.back().children:how.root.children;
        calls.push_back(How::call({entry.equation,{entry.target}},order,origin));
        const bool average=entry.exponential && particles && particles->response==FDM::ParticleInput::Response::FrozenExponential
            && (entry.role!=Role::Momentum || particles->representativeCount)
            && (entry.role!=Role::Collision || particles->binarySticking==FDM::ParticleInput::Detection::FrozenEntry);
        const bool coupled=entry.implicit && particles && particles->response==FDM::ParticleInput::Response::CoupledImplicit;
        const bool endpoint=entry.endDrift && coupled && particles->endDrift();
        NumericalBinding binding{entry.equation,endpoint?entry.endDrift:coupled?entry.implicit:average?entry.exponential:entry.method};binding.origin=origin;
        // 面历史额外读步首 U。占位时由点漂移先冻结，预投影交回则延迟到交接后才装配面。
        const bool start=entry.role==(displacement?Role::Drift:Role::Volume);
        const bool predict=entry.role==(transferPredictor?Role::Projection:Role::Momentum);
        if((start || predict) && phases.facePredictor!=FDM::ImmiscibleInput::FacePredictor::Interpolated)
            binding.inputs={"U"};
        if(phases.relativeFit() && entry.role==Role::Volume)
            binding.inputs.insert(binding.inputs.end(),{"distance","plicNormal"});
        if(phases.relativeFit() && entry.role==Role::Correct)binding.inputs={"plicNormal"};
        bindings.push_back(std::move(binding));order+=10;
    }
    how.root.children.push_back(How::scope(ExecutionKind::Commit,"accept",{},order,origin));
}

namespace {
/// @brief 检查已选择格心离散的每条等式、目标与实际存储。固定导体和随流物性共用同一检查。
void checkCellRelations(const ExecutableEquationSystem& system,const CompiledExecutionProgram& program,
                        const SystemContribution& expected) {
    for(const auto& relation:expected.registeredEquations) {
        const auto& law=system.registry.at(relation.id);
        if(canonicalFormula(law)!=canonicalFormula(relation))
            throw std::invalid_argument(law.id+" has no matching material, imposed field or geometry evaluation for "+formulaText(law)+
                                        ". Required: "+formulaText(relation));
        const auto& output=relation.lhs.name();
        const auto bound=[&](const auto& step) {
            return std::any_of(step.calls.begin(),step.calls.end(),[&](const auto& ref) {
                return ref.equation==relation.id && ref.target==output;
            });
        };
        if(std::none_of(program.steps.begin(),program.steps.end(),bound))
            throw std::invalid_argument(law.id+" needs an explicit material, imposed field or geometry evaluation of "+output+" in HOW/WHICH");
    }
    for(const auto& item:expected.states) {
        const auto& field=system.state.at(item.id);
        Math::requireCompatible(field.signature,item.signature,item.id);
        if(field.location!=item.location || field.ownership!=item.ownership || field.components!=item.components ||
           field.shape!=item.shape || field.storageBinding!=item.storageBinding || field.storageKey!=item.storageKey ||
           field.constantValue!=item.constantValue || field.dependencies!=item.dependencies || field.producer)
            throw std::invalid_argument(item.id+" does not match the constants, dependencies or cell/face storage read by the selected method");
    }
}
}

void bindVolumeTransport(CompiledExecutionProgram& program,const FDM::ImmiscibleInput& phases) {
    // 整步质量和最后一段的质量不可互用。同步对流必须趁每一段的面量仍真实可用时完成。
    const bool sync=phases.subcycleMomentum();
    const bool observe=!phases.fluxSections.empty();
    int sweeps=0,predictions=0;
    for(auto& step:program.steps) {
        if(step.backendOperation=="volume.sweep") {
            ++sweeps;
            if(step.source.equation!="volumeFraction" || step.target.symbol!="alpha" ||
               step.equationMethod!=phases.transportMethod() ||
               std::find(step.workspaceProvides.begin(),step.workspaceProvides.end(),"sweptVolume")==step.workspaceProvides.end())
                throw std::invalid_argument(step.source.occurrence+": volumeFraction needs the selected phase sweep of alpha publishing sweptVolume");
            if(observe)step.operatorBindings.push_back(phases.spatial()?
                "fluxSections: accumulate canonical face amounts immediately after each accepted gas sweep, before heat and subinterval momentum. Split directions after the last sweep":
                "fluxSections: read integrated canonical face amounts after the final phase accumulation, then split directions");
            if(sync) {
                step.workspaceProvides.push_back("volume.advectedVelocity");
                step.stepWorkspaces.push_back("volume.advectedVelocity");
                step.operatorBindings.push_back("consume the corresponding signed masses in each of "+
                    std::to_string(phases.sweepSubcycles)+" phase subintervals. Publish only the final advected cell velocity to momentum.predict");
            }
        }
        if(step.backendOperation=="volume.project" && phases.viscousDiagonal())
            step.operatorBindings.push_back("recover internal and opening tractions from the pressure response and distribute the impulse with physical half-cell masses, excluding the numerical diagonal");
        if(step.backendOperation=="momentum.predict") {
            ++predictions;
            if(phases.spatial() && phases.projectedStress())
                step.operatorBindings.push_back(phases.projectedConvection()?
                    "use the same Jacobi velocity for donor values and stress, retaining the step-start inflow, deferred linear offset and integrated signed mass. COPY one layer of the next iterate and publish only the conservative endpoint":
                    "first stress reads step-start U, each repeated stress reads the preceding projected U and its boundary traces. Restore advected momentum, old face history and transport integrals before adding each correction");
            if(phases.viscousDiagonal())step.operatorBindings.push_back(phases.spatial()?
                "freeze component traction diagonals on the first correction. COPY canonical normal and tangential face coefficients, assemble on owned cells and COPY one layer with the prediction":
                "freeze component traction diagonals on the first correction. COPY canonical coefficients and assembled cell diagonals before predicting faces");
            if(sync) {
                step.workspaceRequires.push_back("volume.advectedVelocity");
                step.operatorBindings.push_back("use the advected velocity from volume.sweep before adding forces. Do not convect again");
            } else {
                step.workspaceRequires.push_back("sweptVolume");
                if(phases.unsplit())step.operatorBindings.push_back(phases.projectedConvection()?
                    "apply the net full-step mass to the current pressure iterate, preserving the interval start":
                    "advect step-start momentum with integrated masses and any selected first moments");
            }
        }
    }
    if(sweeps!=1 && (sync || observe))
        throw std::invalid_argument("Subinterval momentum or fluxSections requires one volumeFraction sweep publishing sweptVolume per physical interval");
    if(sync && predictions==0)
        throw std::invalid_argument("volume.sweep with momentumTime=subcycle requires momentum.predict to consume volume.advectedVelocity");
}

void compilePhaseProperties(const ExecutableEquationSystem& system,CompiledNumericalSystem& numerical,
                             const CompiledExecutionProgram& program) {
    SystemContribution expected;
    if(numerical.electric)Physics::Electric::imposedFields(expected,*numerical.electric);
    if(!numerical.immiscible) {
        if(numerical.electric)checkCellRelations(system,program,expected);
        return;
    }
    const auto readsFaceHistory=[](const auto& step) {
        if(step.backendOperation!="volume.project" && step.backendOperation!="momentum.predict")return false;
        const auto& needs=step.workspaceRequires;
        return std::find(needs.begin(),needs.end(),"volume.intrinsicOld")!=needs.end();
    };
    const bool transient=numerical.immiscible->facePredictor!=FDM::ImmiscibleInput::FacePredictor::Interpolated;
    if(std::count_if(program.steps.begin(),program.steps.end(),readsFaceHistory)!=int(transient))
        throw std::invalid_argument("Transient face prediction requires exactly one assembly reading the accepted carrier face history");
    const auto readsFit=[](const auto& step) {
        const auto& needs=step.workspaceRequires;
        return step.backendOperation=="interface.correct" &&
            std::find(needs.begin(),needs.end(),"volume.cutStart")!=needs.end();
    };
    if(std::count_if(program.steps.begin(),program.steps.end(),readsFit)!=int(numerical.immiscible->relativeFit()))
        throw std::invalid_argument("relativeFit needs exactly one distance correction using the saved step-start plane");
    // 同一个模型函数生成受支持的结构，逐项核对用户增补后的最终式和离散核将读取的材料。
    // 这里只验证绑定，不引入第二个运行时状态表，也不在逐格路径解释表达式。
    const bool occupied=system.registry.contains("particleOccupancy");
    if(system.registry.contains("heatTransport")!=numerical.immiscible->thermal.has_value())
        throw std::invalid_argument("heatTransport requires a temperature binding and phase heat capacities exactly when active");
    if(const auto& heat=numerical.immiscible->thermal) {
        if(heat->conductivity.has_value()!=system.state.contains("liquidConductivity"))
            throw std::invalid_argument("heatTransport needs matching phase conductivities for the selected heat diffusion");
        Physics::Thermal::thermalState(expected,*numerical.immiscible,occupied);
        // 热源在扫掠前按整步消耗。热方程负责守恒与写回，不能在它的提交步骤再加一次。
        const bool joule=dependsOn(system.registry.at("heatTransport").rhs,"jouleHeating");
        const auto readsHeating=[](const auto& step) {
            return step.backendOperation=="volume.sweep" &&
                std::any_of(step.stateUses.begin(),step.stateUses.end(),[](const StateUse& use) {
                    return use.symbol=="jouleHeating" && use.version==StateVersion::Current && use.kind==TargetKind::Physical;
                });
        };
        if(std::count_if(program.steps.begin(),program.steps.end(),readsHeating)!=int(joule))
            throw std::invalid_argument("heatTransport needs one accepted jouleHeating read in volume.sweep exactly when its RHS includes this source");
        if(heat->jouleHeating!=joule) {
            auto bound=std::make_shared<FDM::ImmiscibleInput>(*numerical.immiscible);
            bound->thermal->jouleHeating=joule;
            numerical.immiscible=std::move(bound);
        }
    }
    Physics::InterfaceProperties::carrier(expected,*numerical.immiscible,occupied);
    Physics::InterfaceModels::Immiscible::inletCoverage(expected,*numerical.immiscible);
    Physics::InterfaceModels::Immiscible::capillarity(expected,*numerical.immiscible);
    const bool weighted=numerical.immiscible->surfaceForce==FDM::ImmiscibleInput::SurfaceForce::DensityWeightedCSF;
    if(dependsOn(system.registry.at("momentum").rhs,"meanPhaseDensity")!=weighted)
        throw std::invalid_argument("momentum needs the same density weight in the capillary force and the canonical pressure jump");
    if(numerical.immiscible->usesHeight()!=system.state.contains("heightWeight"))
        throw std::invalid_argument("interfaceCurvature needs heightWeight exactly when the selected stencil evaluates height columns");
    const auto& g=numerical.immiscible->gravity;
    const bool gravity=dependsOn(system.registry.at("momentum").rhs,Physics::Gravity::components[0]);
    if(gravity)Physics::Gravity::uniformParameters(expected,g);
    else if(g!=std::array<double,3>{})
        throw std::invalid_argument("Carrier acceleration has no corresponding source in the momentum equation");
    if(numerical.particles) {
        auto points=Physics::Particles::equations(*numerical.particles,numerical.immiscible->spatial(),gravity);
        // 运动、碰撞和交换式由各方法按最终 AST 核对。这里另外核对积分核读到的常数和记录所有权。
        for(auto& parameter:points.states)expected.addState(std::move(parameter));
    }
    const auto charge=[&](const auto& model) {
        if(model)Physics::Electromagnetics::conductivity(expected,model->liquid,model->gas,model->dispersed);
    };
    charge(numerical.electric);
    charge(numerical.axialMagnetics);
    checkCellRelations(system,program,expected);
}

std::optional<CompiledEquationCall> compileVolumeOperator(const ExecutableEquationSystem& system,const EquationCall& call,
        const NumericalBinding& binding,const std::vector<EquationCall*>& how) {
    namespace Model=Physics::InterfaceModels::Immiscible;
    const auto at=std::find_if(std::begin(methods),std::end(methods),[&](const auto& m) {
        return binding.method==m.method || (m.exponential && binding.method==m.exponential) ||
               (m.implicit && binding.method==m.implicit) || (m.endDrift && binding.method==m.endDrift);
    });
    if(at==std::end(methods))return std::nullopt;
    const bool average=at->exponential && binding.method==at->exponential;
    const bool endpoint=at->endDrift && binding.method==at->endDrift;
    const bool coupled=endpoint || (at->implicit && binding.method==at->implicit);
    const auto& inputs=binding.inputs;
    const bool saveFit=at->role==Role::Volume && (inputs.size()==2 || (inputs.size()==3 && inputs.front()=="U"))
        && inputs[inputs.size()-2]=="distance" && inputs.back()=="plicNormal";
    const bool updateFit=at->role==Role::Correct && inputs.size()==1 && inputs.front()=="plicNormal";
    const bool faceHistory=inputs.size()==(saveFit?3u:1u) && inputs.front()=="U" &&
        (at->role==Role::Volume || at->role==Role::Drift || at->role==Role::Momentum || at->role==Role::Projection);
    if(!selected(at->role,system.registry) ||
       call.equation!=at->equation || call.target.symbol!=at->target || call.target.kind!=TargetKind::Physical ||
       call.stageScoped || (!inputs.empty() && !faceHistory && !saveFit && !updateFit) || !binding.parameters.empty() || !binding.response.empty())
        throw std::invalid_argument("Unsupported volume balance target, inputs or stage: "+call.occurrence);
    const auto& eq=system.registry.at(call.equation);
    const Role role=at->role;
    CompiledEquationCall r;
    r.source=call;r.target.symbol=call.target.symbol;r.target.kind=call.target.kind;
    r.equationMethod=binding.method;r.backendOperation=at->operation;
    r.calls={{eq.id,call.target.symbol}};r.writes={call.target.symbol};
    // 成员等式在同一次方法调用中消元。只有系数是外部常数依赖，面迹和候选状态由本次操作内部求出。
    const auto constant=[&](const std::string& id) {
        if(system.state.at(id).constantValue &&
           std::none_of(r.stateUses.begin(),r.stateUses.end(),[&](const auto& u){return u.symbol==id;}))
            r.stateUses.push_back({id});
    };
    const auto member=[&](const std::string& equation,const std::string& target) {
        r.calls.push_back({equation,target});
        for(const auto& id:system.state.at(target).dependencies)constant(id);
    };
    // 一个局部闭合必须与最终 WHAT 逐项相同。成员调用只记被本操作消去的式子，不分配第二份物理场。
    const auto local=[&](const Equation& law) {
        const auto& supplied=system.registry.at(law.id);
        if(canonicalFormula(supplied)!=canonicalFormula(law))
            throw std::invalid_argument(call.occurrence+": cannot evaluate "+formulaText(supplied)+". Required: "+formulaText(law));
        member(law.id,law.lhs.name());
    };
    // 已给定的格心关系只读常量及固定网格坐标。坐标属于规范格，方法借用网格，不添加物理场。
    const auto imposed=[&](const std::string& equation,const std::string& target) {
        member(equation,target);
        for(const auto& id:system.state.at(target).dependencies)
            if(!system.state.at(id).constantValue)r.stateUses.push_back({id});
    };
    const auto products=[&](bool spatial,bool total) {
        local(Physics::Electric::currentMoment());
        local(Physics::Electric::dissipation());
        local(Physics::Electric::lorentz(spatial,total));
        r.operatorBindings.push_back("opposite half-cell integrals: mean oriented current per axis, mean of (J / sigma) J before summation; require zero incident currents in insulators, form J_cell cross B");
    };
    const auto magneticProducts=[&] {
        namespace Electric=Physics::Electric;
        const auto& face=system.state.at(Electric::facePotential().name());
        const auto& edge=system.state.at(Electric::edgeInduction().name());
        if(face.location!=VariableLocation::EulerianFace || face.ownership!=OwnershipKind::CanonicalFace ||
           edge.location!=VariableLocation::EulerianEdge || edge.ownership!=OwnershipKind::CanonicalEdge)
            throw std::invalid_argument(call.occurrence+": vector Ampere needs canonical face A and edge B");
        for(const auto* field:{&face,&edge})
            if(field->components!=1 || field->shape!=ValueShape::Scalar ||
               field->storageBinding!=StorageBinding::SpecializedExecutor || field->readOnly())
                throw std::invalid_argument(call.occurrence+": invalid oriented magnetic component "+field->id);
        local(Electric::magneticTrace());
        local(Electric::magneticCurl());
        local(Electric::inductionMoment());
        local(Electric::selfForce());
        local(Electric::selfEnergy());
        r.operatorBindings.push_back("retain full face J, solve both means and half differences of A, take edge curl once on its owner, COPY before averaging B and B squared separately");
    };
    const auto contacts=[&](bool motional,bool prescribed,bool paired,bool spatial,bool total) {
        const auto& faceField=system.state.at(Physics::Electric::orientedCurrent().name());
        if(faceField.location!=VariableLocation::EulerianFace || faceField.ownership!=OwnershipKind::CanonicalFace ||
           faceField.components!=1 || faceField.shape!=ValueShape::Scalar ||
           faceField.storageBinding!=StorageBinding::SpecializedExecutor || faceField.readOnly())
            throw std::invalid_argument(call.occurrence+": electric projection needs a single scalar current per canonical positive-axis face");
        local(Physics::Electric::faceLaw(motional,prescribed,paired,spatial,total));
        r.operatorBindings.push_back("one positive-axis electric trace per owner face, COPY to the adjacent balance, multiply by the exterior sign for J.n");
        for(std::size_t i=0;i<FDM::InterfacePatch::sides.size();++i) {
            const Physics::Electric::ElectricContact face(i);
            if(!system.state.contains(face.current.name()))continue;
            const auto& j=system.state.at(face.current.name());
            member(face.normalId(),j.constantValue?faceField.id:j.id);
            if(!j.constantValue || *j.constantValue!=0.) {
                member(face.jumpId(),j.constantValue?face.terminal.name():face.surface.name());
                r.operatorBindings.push_back(face.side+(j.constantValue?
                    ": recover terminal voltage from outward current, cell potential, half-cell EMF and contact drop":
                    ": eliminate the surface potential with the half-cell and contact resistance in series"));
            } else {
                constant(face.current.name());
                r.operatorBindings.push_back(face.side+": prescribed zero current, no terminal voltage recovery");
            }
            if(system.registry.contains(face.lossId())) {
                member(face.lossId(),face.loss.name());
                r.operatorBindings.push_back(face.side+": integrate contact heat on owned electrode faces, outside bulk Joule power");
            }
        }
    };
    if((role==Role::Current || role==Role::SelfField || role==Role::Conduction) &&
       system.state.contains("magneticInduction") && !system.registry.contains("volumeFraction")) {
        const bool motional=system.state.contains("electricVelocity");
        const bool self=system.registry.contains("vectorAmpere");
        const bool conduction=system.registry.contains("jouleConduction");
        // 稳态约束由实际登记的方程决定。相输运也可求 T，但它需要不同的时间层、热容和相通量。
        if(!system.registry.contains("currentContinuity") ||
           canonicalFormula(system.registry.at("currentContinuity"))!=canonicalFormula(Physics::Electric::continuity(motional,true,false,true)) ||
           (self && canonicalFormula(system.registry.at("vectorAmpere"))!=canonicalFormula(Physics::Electric::vectorAmpere())) ||
           (conduction && canonicalFormula(system.registry.at("jouleConduction"))!=canonicalFormula(Physics::Electric::jouleConduction())))
            throw std::invalid_argument(call.occurrence+": prescribed conductor requires the declared Ohm law and its selected magnetic or Joule conduction equations");
        r.halo.axial=1;
        r.bindRuntime=SolverAlgorithm::bindConductorOperator;
        if(role==Role::Conduction) {
            r.backendProvider="equation.steady-conduction";
            r.operations.push_back({at->operation,at->description,OperationStage::Prepare,
                {OperationCapability::ThermalLinearSolve},{OriginKind::Generated,binding.method}});
            r.stateUses={{"jouleHeating"},{"T"},{"thermalConductivity"}};
            r.workspaceRequires={"conductorGeometry"};
            r.writes.push_back("heatFlux");
            r.operatorBindings={"scalar seven-point conduction, integrated cell source and oriented face heat flux COPY",
                                "insulated or half-cell thermal resistance in series with any convective resistance"};
            r.requirements={"steady current on the same Cartesian box, positive constant thermal conductivity, at least one thermal bath"};
            local(Physics::Electric::fourierFlux());
            for(const auto& id:r.writes)r.stateEffects.push_back({id,true,false});
            return r;
        }
        if(role==Role::SelfField) {
            r.backendProvider="equation.vector-magnetics";
            r.operations.push_back({at->operation,at->description,OperationStage::Prepare,
                {OperationCapability::MagneticLinearSolve},{OriginKind::Generated,binding.method}});
            r.stateUses={{"magneticVectorPotential"},{"magneticPermeability"}};
            r.workspaceRequires={"conductorFaceCurrent"};
            r.writes.insert(r.writes.end(),{"selfMagneticInduction","selfLorentzForce","magneticEnergyDensity"});
            r.operatorBindings={"three face means and three half differences by scalar seven-point balances",
                                "curl of canonical face potential on edges with owner COPY, magnetic energy by edge quadrature"};
            r.requirements={"steady current on the same three-dimensional box, constant positive permeability, six magnetic insulation patches"};
            magneticProducts();
            for(const auto& id:r.writes)r.stateEffects.push_back({id,true,false});
            return r;
        }
        if(self)r.workspaceProvides.push_back("conductorFaceCurrent");
        if(conduction)r.workspaceProvides.push_back("conductorGeometry");
        r.backendProvider="equation.current-projection";
        const char* description=motional?"steady div(sigma (-grad(phi) + U cross B)) = 0 from prescribed U, B":
            "steady div(-sigma grad(phi)) = 0 in a prescribed 3-D conductor";
        r.operations.push_back({at->operation,description,OperationStage::Prepare,
            {OperationCapability::ElectricLinearSolve},{OriginKind::Generated,binding.method}});
        r.operatorBindings={description,"harmonic half-cell conductance, oriented face COPY, half-face J and Joule heat"};
        r.requirements={"one orthogonal source zone, uniform spacing per axis, one halo layer, positive cell conductivities",
                        "one row per owned cell, voltage electrodes set the datum, otherwise a reference and balanced normal currents are required"};
        imposed("prescribedConductivity","electricalConductivity");
        imposed("imposedInduction","magneticInduction");
        if(motional)imposed("prescribedVelocity","electricVelocity");
        contacts(motional,true,false,true,false);
        products(true,false);
        // 版本记录按发布顺序截取依赖。动生速度与外场都须先于电流，否则下游自场读到的是失效的电流版本。
        r.writes.insert(r.writes.end(),{"electricalConductivity","magneticInduction"});
        if(motional)r.writes.push_back("electricVelocity");
        r.writes.insert(r.writes.end(),{"currentDensity","jouleHeating","lorentzForce"});
        // 装配只读网格和给定的模型数据。仅发布真实格，不承诺派生量的外区已就绪。
        for(const auto& id:r.writes)r.stateEffects.push_back({id,true,false});
        return r;
    }
    if(role==Role::Conduction)
        throw std::invalid_argument(call.occurrence+": "+call.equation+" needs the three-dimensional conductor state");
    // 从实际动量式识别反馈。用户定义同名量不能自行启用点相项，完整公式仍在下方核对。
    const bool spatial=system.state.contains("plicArea");
    if((saveFit || updateFit) && (spatial || !system.state.contains("plicNormal") || !system.registry.contains("levelSetTransport")))
        throw std::invalid_argument(call.occurrence+": relativeFit requires planar plicNormal and levelSetTransport");
    const auto* countSymbol=spatial?"particlesPerParcel":"particlesPerMetre";
    const bool reaction=dependsOn(system.registry.at("momentum").rhs,countSymbol);
    const bool gravity=dependsOn(system.registry.at("momentum").rhs,Physics::Gravity::components[0]);
    const bool displacement=system.registry.contains("particleOccupancy");
    if(displacement!=system.registry.contains("particleExclusion"))
        throw std::invalid_argument(call.occurrence+": particleOccupancy and particleExclusion must be provided together");
    const bool transfer=system.registry.contains("particleGasTransfer");
    const bool partition=system.registry.contains("parcelAllocation");
    // 由已展开的 HOW 确定本次交接的输入版本。编译后仅留下操作、版本和工作区依赖。
    const auto position=[&](const char* id) {
        return std::find_if(how.begin(),how.end(),[&](const auto* item){return item->equation==id;});
    };
    const auto pressure=position("continuity");
    const bool before=transfer && pressure!=how.end() && position("particleGasTransfer")<pressure;
    const bool after=transfer && !before;
    if(faceHistory && role!=(displacement?Role::Drift:Role::Volume) && role!=(before?Role::Projection:Role::Momentum))
        throw std::invalid_argument(call.occurrence+": old U for face history belongs to the interval snapshot and actual face assembly");
    const bool electric=system.registry.contains("currentContinuity");
    const bool self=system.registry.contains("vectorAmpere");
    if(self && (!electric || !spatial))
        throw std::invalid_argument(call.occurrence+": vectorAmpere requires the canonical three-dimensional current on this same fluid box");
    // 静电时仍可由相对两张面计算机械功。是否有动生项需读电流式，不能从速度场是否存在推断。
    const bool paired=electric && system.state.contains("electricVelocity");
    if(!compatiblePointShape(*at,spatial))
        throw std::invalid_argument(call.occurrence+": linear point stencil is incompatible with the carrier dimension");
    const bool motional=electric && dependsOn(system.registry.at("currentContinuity").lhs,spatial?"magneticInduction":"magneticZ");
    const auto electrodes=electrodeEquations(system.registry,system.state);
    const bool feed=requiresCurrent(electrodes,system.state);
    if(feed && (!electric || after))
        throw std::invalid_argument(call.occurrence+": electrode gas supply needs a charge solve with unchanged phase fractions between current projection and acceptance");
    const bool movingFeed=feed && motional;
    const bool feedback=self && dependsOn(system.registry.at("momentum").rhs,"selfMagneticInduction");
    if(electric && dependsOn(system.registry.at("currentContinuity").lhs,"selfMagneticInduction")!=(feedback && motional))
        throw std::invalid_argument(call.occurrence+": current and momentum must use the same total magnetic induction for motional EMF");
    const bool axial=system.registry.contains("axialAmpere");
    const bool electromagnetic=electric || axial;
    if(electric && axial)
        throw std::invalid_argument(call.occurrence+": simultaneous planar current and planar magnetic induction require axial momentum");
    const bool heat=system.registry.contains("heatTransport");
    const bool joule=heat && dependsOn(system.registry.at("heatTransport").rhs,"jouleHeating");
    if(joule && !electromagnetic)
        throw std::invalid_argument(call.occurrence+": heatTransport requires an active current equation for Joule heating");
    if(heat && (displacement!=system.state.contains("particleSpecificHeat") ||
        (displacement && system.state.contains("liquidConductivity")!=system.state.contains("particleConductivity"))))
        throw std::invalid_argument(call.occurrence+": heatTransport needs the same occupied phases in heat capacity, diffusion and swept volumes");
    const bool collision=system.registry.contains("particleCoalescence");
    if(collision && (!displacement || !system.state.contains("particleDiameter") ||
                     !system.state.contains(countSymbol) || !system.state.at(countSymbol).constantValue))
        throw std::invalid_argument(call.occurrence+": binary sticking needs finite-volume spheres with equal representative counts");
    if(transfer && (!displacement || !system.state.contains("gasTransfer") || system.registry.contains("parcelAllocation")))
        throw std::invalid_argument(call.occurrence+": gas transfer requires particle occupancy and an unpartitioned Euler gas field");
    if(displacement && (!reaction || !system.state.contains("particleFraction")))
        throw std::invalid_argument(call.occurrence+": particle displacement needs the occupancy field and the matching two-way reaction");
    std::optional<FormulaExpr> pointFlux;
    if(displacement)pointFlux=Physics::Particles::volumeVelocity(spatial);
    const bool finiteRe=system.registry.contains("particleMomentum") && correctedDrag(system.registry.at("particleMomentum").rhs);
    const bool fluidInertia=system.registry.contains("particleMomentum") &&
        dependsOn(system.registry.at("particleMomentum").rhs,"particleAddedMassCoefficient");
    if(average && (fluidInertia || (role==Role::Momentum && !reaction)))
        throw std::invalid_argument(call.occurrence+": interval mean sphere response needs fixed old forcing and the matching momentum term");
    if(coupled && (fluidInertia || !reaction))
        throw std::invalid_argument(call.occurrence+": coupledImplicit needs two-way sphere drag without added mass");
    if(endpoint && collision)
        throw std::invalid_argument(call.occurrence+": implicitEnd lacks a displacement bound for binary sticking centroid relocation");
    if(fluidInertia && (reaction || !system.state.contains("particleAddedMassCoefficient")))
        throw std::invalid_argument(call.occurrence+": liquid acceleration needs an added mass coefficient and one-way motion");
    if(reaction && (!system.registry.contains("particleMomentum") || !system.state.contains(countSymbol)))
        throw std::invalid_argument(call.occurrence+": drag reaction requires particleMomentum and "+countSymbol);
    auto expected=role==Role::Volume?Model::volume():role==Role::Distance?Model::transportDistance():
        role==Role::Momentum?Model::momentum(gravity,dependsOn(eq.rhs,"meanPhaseDensity")):
        role==Role::Tracer || role==Role::Drift?Physics::Particles::kinematics(role==Role::Drift):
        role==Role::Acceleration?Physics::Particles::sphereMomentum(fluidInertia,finiteRe,gravity):
        role==Role::Current?Physics::Electric::continuity(motional,false,paired,spatial,feedback):
        role==Role::SelfField?Physics::Electric::vectorAmpere():
        role==Role::Magnetic?Physics::AxialMagnetics::balance():
        role==Role::Heat?Physics::Thermal::balance(system.state.contains("liquidConductivity"),joule,pointFlux):
        role==Role::Collision?Physics::Particles::coalescence():
        role==Role::Displacement?Physics::Particles::occupancy(spatial):
        role==Role::Transfer?Physics::Particles::gasTransfer(spatial):
        role==Role::Allocation?Model::parcelAllocation():role==Role::Projection?Model::continuity(pointFlux):Model::geometry();
    if(role==Role::Momentum && reaction)expected.rhs=expected.rhs+Physics::Particles::reaction(displacement,spatial,finiteRe,gravity);
    if(role==Role::Momentum && electric)expected.rhs=expected.rhs+Physics::Electric::force(spatial,feedback);
    if(role==Role::Momentum && axial)expected.rhs=expected.rhs+Physics::AxialMagnetics::force();
    // 无导热的齐次式经 extend 后保留原来的带量纲零。只允许精确的 0 + q_J，不折叠其他项。
    if(role==Role::Heat && joule && !system.state.contains("liquidConductivity") &&
       eq.rhs.kind()==FormulaExpr::Kind::Add)
        expected.rhs=FormulaExpr::zeroLike(expected.rhs)+expected.rhs;
    if(canonicalFormula(eq)!=canonicalFormula(expected))
        throw std::invalid_argument(call.occurrence+": volume operator cannot consume the modified equation "+
                                    eq.id+" ("+formulaText(eq)+"). Required: "+formulaText(expected));
    const bool particle=role==Role::Tracer || role==Role::Drift || role==Role::Acceleration || role==Role::Collision;
    const bool coupledVelocity=coupled && role==Role::Acceleration;
    r.backendProvider=coupledVelocity?"equation.particle-drag":particle?"equation.particle-explicit":role==Role::Projection?"equation.face-projection":
        role==Role::SelfField?"equation.vector-magnetics":role==Role::Current?"equation.current-projection":role==Role::Magnetic?"equation.axial-magnetics":"equation.cell-explicit";
    r.bindRuntime=SolverAlgorithm::bindVolumeOperator;
    r.temporalCapabilities={FDM::TimeRecipeId::ForwardEuler,FDM::TimeRecipeId::PartitionedFixedEuler};
    // 单元支撑由源区持有点给全，面拓扑和六邻行号只需一层。按实际调用缩小盒式半径。
    r.halo.box=3;
    std::string description=endpoint?
        "displacement by the final particle velocity from the same coupled drag impulse at snapshot":
        coupledVelocity?
        "apply the backward Euler particle increment from the simultaneous carrier/particle drag solve at snapshot":
        coupled && role==Role::Momentum?
        "shared phase mass flux, stress and capillarity with opposite implicit drag impulse on old support before projection":
        average && role==Role::Collision?
        "first inward contact of two frozen drag trajectories limits the shared step; stick before the two displacement sweeps":
        average && role==Role::Drift?
        "displacement by interval mean velocity of the frozen old drag problem":
        average && role==Role::Acceleration?
        "endpoint velocity from exponential sphere relaxation in the same frozen force interval":
        average && role==Role::Momentum?
        "shared phase mass flux, stress and capillarity with the opposite interval mean drag force on old support":
        displacement && role==Role::Projection?
        "project total volume speed (1-particleFraction) U + j, recover the intrinsic carrier correction":
        displacement && role==Role::Acceleration?"Sphere acceleration on old support, defer migration for the swept particle volume":
        fluidInertia && role==Role::Acceleration?
        "Drag, carrier acceleration along the liquid trajectory and added mass":at->description;
    if(role==Role::Acceleration && gravity)description+=", submerged gravity";
    // 只有闭合压力、电流（及选用的自场）的最后一次调用可发布已投影速度。
    const bool closeFeed=movingFeed && role==(feedback?Role::SelfField:Role::Current);
    if(feed && role==Role::Current)
        description=movingFeed?"motional current on projected trial velocity and transported conductivities for the electrode speed constraint":
            "electrostatic potential from transported fractions, COPY canonical J and prepare local electrode inflow before pressure; use step-start Lorentz force for momentum";
    if(movingFeed && role==Role::Projection)
        description="trial pressure projection with last accepted direct voltage-fed speed, zero startup guess on these faces; keep the momentum predictor fixed";
    if(role==Role::Acceleration || (role==Role::Momentum && reaction))
        description+=finiteRe?", Schiller-Naumann coefficient at step-start slip":", Stokes coefficient";
    if(before && role==Role::Momentum)description+=", stop at cell momentum before face interpolation";
    if(before && role==Role::Transfer) {
        r.backendOperation="particle.transferPredictor";
        description="conserve gas, liquid and integrated predictor momentum before pressure; rebuild interface geometry on the remapped fractions";
    }
    if(before && role==Role::Projection)description+=", assemble face speed and pressure response on the remapped carrier";
    r.operations.push_back({r.backendOperation,description,OperationStage::Prepare,
        {coupledVelocity?OperationCapability::ParticleDragSolve:particle?OperationCapability::ParticleExplicit:
         role==Role::Projection?OperationCapability::PressureLinearSolve:
         role==Role::Current?OperationCapability::ElectricLinearSolve:
         role==Role::Magnetic || role==Role::SelfField?OperationCapability::MagneticLinearSolve:OperationCapability::ScalarExplicit},
        {OriginKind::Generated,binding.method}});
    r.operatorBindings={description};
    if(closeFeed) {
        r.operations.front().requirements.push_back(OperationCapability::PressureLinearSolve);
        r.operatorBindings.push_back("iterate direct voltage-fed electrode speed: reproject pressure and charge until their zero-current and zero-speed faces match and the unrelaxed residual converges (also check local relative gas yield when configured), book only final impulses and COPY accepted speed two layers");
    }
    r.requirements={spatial?"3D uniform cubic cells with six physical sides, one complete Cartesian box, 3 halo layers including edges and corners":
                    "2D square centres or explicitly registered rectilinear faces, one orthogonal zone, empty z; 3 halo layers",
                    "canonical face COPY, pressure rows owned by active cells, physical publication after projection"};
    if(role==Role::Volume) {
        r.stateUses={{"alpha"},{"U"},{"p"}};
        r.stepInputs={{OpIds::CellPrepare,r.backendProvider,true}};
        r.physicalPublication={OpIds::CellAccept,r.backendProvider};
        for(const char* op:{OpIds::CellPrepare,OpIds::CellAccept})
            r.operations.push_back({op,op,OperationStage::Prepare,{OperationCapability::ScalarExplicit},{OriginKind::Generated,r.equationMethod}});
        r.workspaceProvides={"sweptVolume","advectedFraction"};
        if(saveFit) {
            r.stateUses.push_back({"distance"});
            r.stateUses.push_back({"plicNormal"});
            r.workspaceProvides.push_back("volume.cutStart");
            r.operatorBindings.push_back("retain the oriented step-start cuts and the joint fit of accepted alpha and distance before the first sweep, owned mixed cells only");
        }
        if(binding.method=="UnsplitPLIC" || binding.method=="UnsplitFCT")
            r.operatorBindings.push_back("per phase subinterval: frozen projected speed, refresh fraction halo and selected reconstruction, use one oriented mass from the accepted phase sweeps");
        if(binding.method=="UnsplitPLIC") {
            r.operatorBindings.push_back("old PLIC and four outgoing areas COPY 1, integrate both disjoint partitions, gas/liquid/mass faces COPY on both axes");
            r.requirements.push_back("total outgoing and incoming cell Courant numbers <= 1/2, simultaneous momentum update from the same swept masses and optional moments");
        }
        if(binding.method=="UnsplitFCT") {
            r.operatorBindings.push_back("COPY selected reconstruction inputs, COPY canonical minority fractions without orientation, apply the selected donor or two-sided budgets, COPY oriented gas, liquid and mass on each active axis");
            r.requirements.push_back("total outgoing and incoming cell Courant numbers <= 1/2, simultaneous momentum update from the same corrected mass");
            r.operatorBindings.push_back("explicit stress step limit uses a lower bound on transported carrier mass, including any independently reconstructed counterflow");
        }
        if(electromagnetic) {
            r.stateUses.push_back({"lorentzForce"});
            r.workspaceProvides.push_back("electric.oldForce");
        }
        if(heat) {
            r.stateUses.push_back({"T"});
            r.workspaceProvides.push_back("heat.temperatureOld");
            r.workspaceProvides.push_back("heat.sweptEnthalpy");
            r.operatorBindings.push_back(spatial?"COPY signed heat faces on six sides, consume each subinterval including the last before accumulating phase fluxes":
                "COPY signed phase-temperature faces before phase accumulation, equilibrate intermediate donors at each unsplit subinterval");
            if(system.state.contains("liquidConductivity"))
                r.operatorBindings.push_back("explicit diffusion once before heat advection from step-start T, phase conductances and the common full-step positivity limit");
            if(joule) {
                r.stateUses.push_back({"jouleHeating"});
                r.operatorBindings.push_back("apply accepted Joule heating once for the physical interval before the first heat sweep");
            }
        }
        if(displacement) {
            r.workspaceRequires={"particle.displaced","particle.routed"};
            if(heat) {
                r.workspaceProvides.push_back("volume.alphaOld");
                r.operatorBindings.push_back("advect point sensible heat on oriented displacement sweeps, keep the same carrier liquid flux after displacement");
            }
            r.operatorBindings.push_back("in pure liquid subtract particle sweeps from total volume, carry only remaining liquid mass");
            if(!spatial)r.requirements.push_back("at inlets and pressure openings the occupied support must stay in pure liquid with no swept gas or exterior particle flux");
            if(binding.method=="UnsplitPLIC" || binding.method=="UnsplitFCT") {
                r.operatorBindings.push_back("equal shares of each oriented point sweep, linear endpoint occupancy per phase subinterval, carrier mass direction selects the momentum donor");
                r.requirements.push_back("pure liquid on the point support throughout every subinterval, incoming and outgoing volumes at most half the available liquid");
            } else r.operatorBindings.push_back("for swept momentum use the actual liquid donor and its split-stage volume before each sweep");
        } else if(heat || partition || system.registry.contains("particleMomentum"))
            r.workspaceProvides.push_back("volume.alphaOld");
        if(partition) {
            r.stateUses.insert(r.stateUses.end(),{{"eulerGas"},{"parcelGas"}});
            r.workspaceProvides.push_back("volume.parcelOld");
            r.operatorBindings.push_back("compose alpha=eulerGas+parcelGas on owned cells before any sweep");
        }
        if(!displacement && (faceHistory || system.registry.contains("particleMotion")))
            r.workspaceProvides.push_back("volume.velocityOld");
        if(faceHistory) {
            r.workspaceProvides.push_back("volume.intrinsicOld");
            r.operatorBindings.push_back("retain the accepted projected face speed and U until the last face prediction in this interval");
        }
        if(!displacement && system.registry.contains("particleMotion")) {
            // 稀相点运动在投影后执行，但只借用不再改写的步首数组和仍未提交的点相。
            r.requirements.push_back("at cell acceptance, point proximity may read the three-layer accepted alpha and cut normals");
            r.workspaceProvides.push_back("particle.positionOld");
            r.stateUses.push_back({"particlePosition"});
            if(system.registry.contains("particleMomentum")) {
                r.workspaceProvides.push_back("particle.velocityOld");
                if(reaction) {
                    r.workspaceProvides.insert(r.workspaceProvides.end(),{"particle.dragResponse","volume.dragReaction"});
                    r.operatorBindings.push_back("prepare the selected two-way response and opposite impulse on old support before momentum prediction");
                }
                r.stateUses.push_back({"particleVelocity"});
            }
        }
    } else if(role==Role::Heat) {
        r.halo.box=1;
        r.stateUses={{"T",StateVersion::OldTime,false,"heat.temperatureOld"},
                     {"alpha",StateVersion::OldTime,false,"volume.alphaOld"}};
        r.workspaceRequires={"heat.temperatureOld","volume.alphaOld","heat.sweptEnthalpy","advectedFraction"};
        if(displacement)r.workspaceRequires.push_back("particle.displaced");
        r.workspaceProvides={"heat.candidate"};
        if(!transfer) {
            r.commitRequires={"heat.candidate"};
            r.stateEffects={{"T",true,true}};
        }
        r.requirements.push_back("positive cp for both phases, actual signed gas/liquid sweeps at each interval, incoming temperatures");
        r.operatorBindings.push_back(spatial?"publish the equilibrated endpoint temperature and close the accumulated advective, diffusive and Joule heat budget":
            "combine final phase-temperature faces with accumulated heat increments, recover T from endpoint heat capacity and publish once");
    } else if(role==Role::Distance) {
        r.stateUses={{"distance"},{"U"}};
        r.workspaceRequires={"sweptVolume"};
        if(heat)r.workspaceRequires.push_back("heat.candidate");
        r.workspaceProvides={"advectedDistance"};
        if(displacement) {
            r.workspaceRequires.push_back("volume.intrinsicOld");
            r.operatorBindings.push_back("use the previous projected carrier U, not the total volume speed or the subinterval liquid sweep");
        }
        if(spatial)r.operatorBindings.push_back("keep old signed distance and upwind increment separate, COPY one layer of increments, form pair differences before rounding the predictor");
    } else if(role==Role::Reconstruct || role==Role::Correct) {
        r.workspaceRequires={"advectedFraction"};
        if(heat && role==Role::Reconstruct)r.workspaceRequires.push_back("heat.candidate");
        if(role==Role::Correct)r.workspaceRequires.push_back("advectedDistance");
        if(updateFit) {
            r.workspaceRequires.push_back("volume.cutStart");
            r.operatorBindings.push_back("relativeFit: transfer the fitted physical rotation to surviving cuts, fit new cuts, apply boundary constraints and COPY before geometric redistance");
        }
        r.workspaceProvides={"interfaceGeometry"};
        r.writes.push_back("curvature");
        if(spatial)r.writes.push_back("plicArea");
        if(system.state.contains("plicNormal"))r.writes.push_back("plicNormal");
        if(system.state.contains("heightWeight")) {
            r.writes.push_back("heightWeight");
            r.operatorBindings.push_back(spatial?"3x3x7 monotone height integrals on three axes, distance divergence share = 1-heightWeight":
                "monotone height columns on both axes, 3x7 alpha, distance divergence share = 1-heightWeight");
        }
    } else if(role==Role::Momentum) {
        if(faceHistory)r.stateUses={{"U",StateVersion::OldTime,false,"volume.velocityOld"},{"alpha"}};
        else r.stateUses={{"U"},{"alpha"}};
        if(system.state.contains("shearRate"))
            r.operatorBindings.push_back(spatial?
                "one layer of velocity including corners, COPY endpoint shear rate and phase viscosities one layer, stress uses selected old or transported fraction":
                "freeze endpoint shearRate and phase viscosities with velocity gradient COPY 1. Old alpha for stress, transported alpha for face history");
        constant("sigma");
        if(dependsOn(eq.rhs,"meanPhaseDensity")) {
            constant("meanPhaseDensity");
            constant("liquidDensity");
            constant("gasDensity");
            r.operatorBindings.push_back("integrate intrinsic ((1-H) rho_l + H rho_g) / meanPhaseDensity over the capillary indicator jump, independent of point displacement");
        }
        r.workspaceRequires={"advectedFraction","interfaceGeometry"};
        if(feed && !movingFeed && !before)r.workspaceRequires.push_back("electric.inletCurrent");
        if(electromagnetic && (!before || (spatial && !paired))) {
            r.workspaceRequires.push_back("electric.oldForce");
            r.stateUses.push_back({"lorentzForce",StateVersion::OldTime,false,"electric.oldForce"});
            r.operatorBindings.push_back(spatial && !paired?"old cell J cross B impulse divided by the transported mass before face interpolation":
                "old J cross B, same variable-density face response as pressure before particle volume mapping");
        }
        if(reaction) {
            r.workspaceRequires.push_back("volume.dragReaction");
            r.stateUses.push_back({"particlePosition",StateVersion::OldTime,false,"particle.positionOld"});
            r.stateUses.push_back({"particleVelocity",StateVersion::OldTime,false,"particle.velocityOld"});
            if(displacement) {
                r.workspaceRequires.push_back("particle.displaced");
                r.operatorBindings.push_back(gravity?
                    "carrier mass = rho(alpha) - rhoL beta, opposite drag and buoyancy before pressure projection":
                    "carrier mass = rho(alpha) - rhoL beta, opposite drag before pressure projection");
            } else r.operatorBindings.push_back("apply opposite drag on canonical cells before face interpolation and pressure projection");
            if(average)r.operatorBindings.push_back("at interval snapshot, form mean drag with accepted dt on target rows before momentum prediction");
            if(coupled)r.operatorBindings.push_back("use -W I/dt on canonical carrier cells; no explicit drag spectral bound, separate pressure projection");
        }
        if(before) {
            // 一个候选内含总速度和面权或取样实际需要的黏性增量，两项必须一起交接。
            r.workspaceProvides={"momentum.inertial"};
            r.operatorBindings.push_back("cell velocity predictor includes the explicit stress increment; retain its component when separately weighted or sampled");
        }
        else r.workspaceProvides={"predictedFaceSpeed","pressureResponse"};
    } else if(role==Role::Projection) {
        r.stateUses={{"p"}};
        if(before) {
            r.workspaceRequires={"particle.exchanged"};
            r.operatorBindings.push_back("use the exchanged density, velocity and any separate viscous increment from the same predictor at both endpoints");
            r.workspaceProvides={"predictedFaceSpeed","pressureResponse"};
            if(electromagnetic && (!spatial || paired)) {
                r.operatorBindings.push_back("apply old J cross B at the pressure faces after the cell predictor handoff, before particle volume mapping");
                r.workspaceRequires.push_back("electric.oldForce");
                r.stateUses.push_back({"lorentzForce",StateVersion::OldTime,false,"electric.oldForce"});
            }
        } else r.workspaceRequires={"predictedFaceSpeed","pressureResponse"};
        if(displacement)r.operatorBindings.push_back("full carrier face opening at physical boundaries, pressure response uses the occupied interior half-cell carrier mass");
        if(movingFeed)r.workspaceProvides.push_back("electric.inletTrial");
        else if(feed) {
            r.workspaceRequires.push_back("electric.inletCurrent");
            r.operatorBindings.push_back("prescribe electrode gas speed from local outward J, pressure response zero; after projection close electrostatic power using new velocity");
            if(paired)r.writes.push_back("electricVelocity");
            if(!feedback) {
                r.workspaceProvides.push_back("electric.end");
                r.writes.insert(r.writes.end(),{"currentDensity","jouleHeating","lorentzForce"});
            }
        }
        r.writes.insert(r.writes.end(),{"U","rho","mu","rhoU"});
        if(system.state.contains("shearRate"))r.writes.push_back("shearRate");
        if(displacement)r.workspaceRequires.push_back("particle.displaced");
        if(paired && !movingFeed)r.workspaceProvides.push_back("projectedCarrierFaces");
        if(!movingFeed && (electromagnetic || transfer || (system.registry.contains("particleMotion") && !displacement) || partition))
            r.workspaceProvides.push_back("projectedCarrier");
    } else if(role==Role::SelfField) {
        r.halo.box=1;
        r.stateUses={{"magneticVectorPotential"},{"magneticPermeability"}};
        r.workspaceRequires={"electric.faceCurrent"};
        if(feed)r.workspaceRequires.push_back(closeFeed?"electric.inletTrial":"projectedCarrier");
        r.workspaceProvides={"magnetic.end"};
        // 同一端点的发布也有依赖次序。先发布 A 的旋度，再发布消费它的电流、功和两种力。
        r.writes.push_back("selfMagneticInduction");
        if(feedback) {
            // 对流体只提交一组电荷、功率和磁场。动生项变化时继续使用本端点已准备的相量和速度。
            if(motional) {
                r.operations.front().requirements.push_back(OperationCapability::ElectricLinearSolve);
                r.operatorBindings.push_back("Picard iteration on self induction, reproject current and Ampere at fixed velocity and conductivity until the unrelaxed residual converges");
            }
            r.workspaceProvides.push_back("electric.end");
            r.writes.insert(r.writes.end(),{"electricPotential","currentDensity","lorentzForce","jouleHeating"});
            r.operatorBindings.push_back("close power and the next Lorentz impulse with B_imposed + B_self");
        }
        r.commitRequires=r.workspaceProvides;
        r.writes.insert(r.writes.end(),{"selfLorentzForce","magneticEnergyDensity"});
        r.operatorBindings.push_back("opposite face mean and half-difference projections, canonical curl on edges at each accepted endpoint");
        r.requirements.push_back("constant permeability, magnetic insulation on all six sides, same-generation face current after handoff");
        if(!closeFeed)for(const auto& id:r.writes)r.stateEffects.push_back({id,true,true});
    } else if(role==Role::Current || role==Role::Magnetic) {
        r.halo.box=1;
        if(role==Role::Magnetic) {
            r.stateUses={{"magneticPotentialZ"},{"magneticPermeability"},{"electricFieldZ"}};
            r.writes.push_back("magneticInduction");
            r.requirements.push_back("one Az row per active cell, constant positive permeability, nonnegative conductivity, fixed Az in each connected region");
            r.operatorBindings.push_back("Jz = conductivity Ez, B = (d_y Az,-d_x Az,0), Joule heat = Jz Ez");
        } else {
            r.stateUses={{"electricPotential"}};
            if(spatial) {
                imposed("imposedInduction","magneticInduction");
                r.writes.push_back("magneticInduction");
                r.requirements.push_back("three directions of current and six electric boundaries");
                r.operatorBindings.push_back("imposed uniform vector B, current and loss from opposite directed half faces");
            } else {
                r.stateUses.push_back({"magneticZ"});
                if(!system.state.at("magneticZ").constantValue) {
                    imposed("imposedInduction","magneticZ");
                    r.operatorBindings.push_back("bind affine imposed Bz at physical cell centres once, fixed after a one-layer owner COPY");
                }
            }
            r.requirements.push_back("one potential row per active cell, nonnegative conductivity, zero flux on insulating faces, reference in every floating conductor");
            if(feedback)r.operatorBindings.push_back(motional?
                "first charge iterate at the accepted self field, zero self induction at startup, B = imposed + self":
                "electrostatic charge independent of B, force awaits self-field");
            r.operatorBindings.push_back(!motional?"J = -conductivity grad(phi)":
                paired?"J = conductivity (-grad(phi) + electricVelocity cross B)":
                       "J = conductivity (-grad(phi) + U cross B)");
        }
        r.workspaceRequires={"advectedFraction",movingFeed?"electric.inletTrial":!feed?"projectedCarrier":before?"momentum.inertial":"interfaceGeometry"};
        if(feed) {
            r.halo.box=2;
            r.operatorBindings.push_back("COPY two layers of electrode normal speed for tangential stress, use the frozen step-start current for the gas budget");
        }
        if(role==Role::Current && paired && (!feed || movingFeed)) {
            if(!feed)r.workspaceRequires.push_back(after?"exchangedCarrierFaces":"projectedCarrierFaces");
            r.writes.push_back("electricVelocity");
            r.operatorBindings.push_back(motional?
                "opposite projected intrinsic faces for EMF and Lorentz work, after any particle volume remap":
                "opposite projected intrinsic faces for Lorentz work only, after any particle volume remap");
        }
        if(displacement)r.workspaceRequires.push_back("particle.displaced");
        if(system.registry.contains("particleMotion") && !displacement && !feed)r.workspaceRequires.push_back("particle.routed");
        if(transfer)r.workspaceRequires.push_back("particle.exchanged");
        if(!feed && partition)r.workspaceRequires.push_back("volume.partitioned");
        r.writes.push_back("electricalConductivity");
        if(!feedback) {
            r.commitRequires={role==Role::Magnetic?"magnetic.end":"electric.end"};
            if(!feed || movingFeed) {
                r.workspaceProvides=r.commitRequires;
                r.writes.insert(r.writes.end(),{"currentDensity","jouleHeating","lorentzForce"});
            }
        }
        if(feed && !movingFeed)r.workspaceProvides.push_back("electric.inletCurrent");
        if(self)r.workspaceProvides.push_back("electric.faceCurrent");
        if(!feed)for(const auto& id:r.writes)if(!feedback || id!="electricPotential")r.stateEffects.push_back({id,true,true});
    } else if(role==Role::Collision) {
        const auto& d=system.state.at("particleDiameter");
        if(d.location!=VariableLocation::LagrangianParticle || d.ownership!=OwnershipKind::HostCell ||
           d.storageBinding!=StorageBinding::SpecializedExecutor || d.components!=1 || d.constantValue)
            throw std::invalid_argument(call.occurrence+": binary sticking needs a dynamic diameter on the host-owned sphere record");
        r.halo.box=2;
        r.stateUses={{"particlePosition",StateVersion::OldTime,false,"particle.positionOld"},
                     {"particleDiameter",StateVersion::OldTime,false,"particle.diameterOld"}};
        r.workspaceRequires={"particle.positionOld","particle.diameterOld","particle.drifted","particle.accelerated"};
        if(average) {
            r.stateUses.push_back({"particleVelocity",StateVersion::OldTime,false,"particle.velocityOld"});
            r.workspaceRequires.insert(r.workspaceRequires.end(),{"particle.velocityOld","particle.dragResponse"});
            r.operatorBindings.push_back("bracket first entry on the stable interval and take a global minimum before the physical snapshot");
        }
        r.workspaceProvides={"particle.collided"};
        r.writes.insert(r.writes.end(),{"particlePosition","particleVelocity"});
        r.requirements={"trial centre displacement <= h/4, pairwise contacts only, merged D <= h; read-only trials on adjacent host blocks"};
    } else if(role==Role::Displacement) {
        r.halo.box=2;
        r.stateUses={{"particlePosition",StateVersion::OldTime,false,"particle.positionOld"},
                     {"particleVelocity",StateVersion::OldTime,false,"particle.velocityOld"},{"particleFraction"}};
        r.workspaceRequires={"particle.positionOld","particle.velocityOld","particle.drifted","particle.accelerated"};
        if(collision)r.workspaceRequires.push_back("particle.collided");
        r.workspaceProvides={"particle.displaced","particle.routed"};
        r.commitRequires={"particle.routed"};
        if(!transfer)r.stateEffects={{"particlePosition",true,false},{"particleVelocity",true,false}};
        if(!transfer && collision)r.stateEffects.push_back({"particleDiameter",true,false});
        r.requirements.push_back("old, intermediate and end supports in liquid; positive remaining cell fraction; no wall or outlet crossing");
    } else if(role==Role::Transfer) {
        const auto& weight=system.state.at(countSymbol);
        if(spatial)r.halo.box=3;
        if(!collision && (weight.constantValue || weight.location!=VariableLocation::LagrangianParticle ||
           weight.ownership!=OwnershipKind::HostCell || weight.components!=1))
            throw std::invalid_argument(call.occurrence+": gas capture needs per-record multiplicity owned with the position");
        r.workspaceRequires={"particle.routed","particle.displaced","advectedFraction","interfaceGeometry",
                             before?"momentum.inertial":"projectedCarrier"};
        r.workspaceProvides={"particle.exchanged"};
        if(before)r.operatorBindings.push_back("remap any retained viscous velocity with the same carrier mass quotas as momentum; returning particle velocities have zero current-step carrier stress increment");
        if(paired && after) {
            r.workspaceRequires.push_back("projectedCarrierFaces");
            r.workspaceProvides.push_back("exchangedCarrierFaces");
        }
        r.commitRequires={"particle.exchanged"};
        if(heat) {
            r.workspaceRequires.push_back("heat.candidate");
            r.writes.push_back("T");
            r.operatorBindings.push_back("remap sensible heat on the same captured and released gas and counter-transported liquid, publish common T once");
        }
        r.writes.insert(r.writes.end(),{"particlePosition","particleVelocity",collision?"particleDiameter":countSymbol,"particleFraction",
                                       "alpha","distance","curvature"});
        if(after)r.writes.insert(r.writes.end(),{"U","rho","mu","rhoU"});
        if(spatial)r.writes.push_back("plicArea");
        if(system.state.contains("plicNormal"))r.writes.push_back("plicNormal");
        if(system.state.contains("heightWeight"))r.writes.push_back("heightWeight");
        if(after && system.state.contains("shearRate"))r.writes.push_back("shearRate");
        r.stateEffects={{"particlePosition",true,false},{"particleVelocity",true,false},
                        {collision?"particleDiameter":countSymbol,true,false},{"gasTransfer",true,true}};
        if(heat)r.stateEffects.push_back({"T",true,true});
        r.requirements.push_back(spatial?
            "whole six-connected positive support, active centres and capacity; endpoint schedule and optional finite PLIC gap, occupancy or volume-equivalent diameter":
            "whole positive support, active interpolation centres and capacity; schedule and optional PLIC, occupancy or equal-area diameter criteria at accepted endpoints");
        if(spline(*at))r.requirements.push_back("capture needs a disjoint active 3x3 liquid neighbourhood outside accepted gas supports, publish signed capture and carrier velocity before remap");
        r.operatorBindings.push_back(before?
            "remap cell predictor velocity in place by canonical cell and stable ID, conserve the integrated momentum; build pressure faces once after remap":spatial?
            "remap gas and momentum by canonical cell and stable ID at fixed total face volume speed, then rebuild PLIC, distance and curvature":
            "exchange integrated gas and momentum by ID; remeasure PLIC, distance, curvature and intrinsic face speed after a change");
    } else if(role==Role::Allocation) {
        r.stateUses={{"parcelGas",StateVersion::OldTime,false,"volume.parcelOld"},
                     {"alpha",StateVersion::OldTime,false,"volume.alphaOld"}};
        r.workspaceRequires={"volume.parcelOld","volume.alphaOld","sweptVolume","advectedFraction","interfaceGeometry","projectedCarrier"};
        if(feed)r.workspaceRequires.push_back("electric.end");
        if(system.registry.contains("particleMotion"))r.workspaceRequires.push_back("particle.routed");
        if(displacement) {
            r.workspaceRequires.push_back("particle.displaced");
            r.operatorBindings.push_back("sum liquid = 1 - alpha - particleFraction and point area at the projected endpoint");
        }
        r.workspaceProvides={"volume.partitioned"};
        r.commitRequires={"volume.partitioned"};
        // 总量取本步扫掠结果，分片取同次调用的候选。不能读取旧的两个存储来计算本步余量。
        local(Model::parcelComplement());
        r.writes.push_back("eulerGas");
        r.stateEffects={{"parcelGas",true,true},{"eulerGas",true,true}};
        r.operatorBindings.push_back("partition each accepted cut as a whole at shared velocity; recover the next step's total from both disjoint stores");
        r.requirements.push_back("selected region labels and both signed gas sweeps ready; retain IDs only on closed one-to-one paths");
    } else {
        const auto& point=system.state.at(call.target.symbol);
        if(point.location!=VariableLocation::LagrangianParticle || point.ownership!=OwnershipKind::HostCell ||
           point.storageBinding!=StorageBinding::SpecializedExecutor || point.components!=3)
            throw std::invalid_argument(call.occurrence+": particle motion requires ID records owned by their host cell");
        r.halo.box=role==Role::Drift?0:fluidInertia && role==Role::Acceleration?2:1;
        r.requirements={role==Role::Drift?"old X,V on each host owner":
            spatial && spline(*at)?"quadratic spline sampling at X on 27 active centres, migrate stable ID after motion":
            spatial?"trilinear sampling at X on eight active centres, migrate stable ID after motion":
            spline(*at)?"quadratic spline sampling at X on nine active centres, migrate stable ID after motion":
            role==Role::Tracer?"old U at X on four active centres, migrate stable point ID":
            "old U and alpha at X on four active centres, migrate X,V together"};
        if(average)r.requirements.push_back("frozen old U, alpha, X, V and a positive fixed interval for paired analytic velocity and displacement");
        if(endpoint)r.requirements.push_back("mass-norm speed bound on old support, then check drift CFL using the accepted drag response");
        if(coupledVelocity) {
            r.halo.box=spline(*at)?2:1;
            r.requirements.push_back("positive old carrier masses; direction COPY including corners; canonical (cell,ID) SUM; true global relative residual");
            r.operatorBindings.push_back("at snapshot solve (M + W K W^T) deltaU = -W K s by mass-inner-product CG, then apply I = K(s + W^T deltaU) to each old host");
        }
        if(role!=Role::Drift && !displacement) {
            r.requirements.push_back("publish points on physical acceptance; sample accepted narrow-band distance on new host");
            r.operatorBindings.push_back(std::string(spatial?"trilinear":"bilinear")+" distance uses unsaturated contributors; optional PLIC proximity is evaluated at acceptance; no phase transfer");
        }
        r.stateUses={{"particlePosition",StateVersion::OldTime,false,"particle.positionOld"}};
        if(collision && role==Role::Acceleration)
            r.stateUses.push_back({"particleDiameter",StateVersion::OldTime,false,"particle.diameterOld"});
        if(role!=Role::Tracer)r.stateUses.push_back({"particleVelocity",StateVersion::OldTime,false,"particle.velocityOld"});
        if(role!=Role::Drift || average)r.stateUses.push_back({"U",StateVersion::OldTime,false,"volume.velocityOld"});
        if(role==Role::Acceleration || (average && role==Role::Drift))r.stateUses.push_back({"alpha",StateVersion::OldTime,false,"volume.alphaOld"});
        r.workspaceRequires={role==Role::Acceleration?"particle.drifted":"projectedCarrier"};
        if(fluidInertia && role==Role::Acceleration) {
            r.workspaceRequires.insert(r.workspaceRequires.end(),{"projectedCarrier","advectedFraction"});
            r.requirements.push_back("old, liquid-advected and particle endpoint stencils in pure liquid; sphere diameter <= h");
            r.operatorBindings.push_back("advectedSample: projected U at X+dt J(Uold), two-layer corner COPY, one liquid trajectory for DU/Dt; no displaced volume");
        }
        if(reaction && (role==Role::Acceleration || endpoint))r.workspaceRequires.push_back("particle.dragResponse");
        for(const auto& use:r.stateUses)r.workspaceRequires.push_back(use.snapshot);
        if(displacement && role==Role::Drift) {
            // 本步首次调用，旧态快照和同步的转置载荷来自同一个选步入口。
            r.stateUses={{"particlePosition"},{"particleVelocity"},{"particleFraction"},{"U"},{"alpha"}};
            if(transfer && !collision)r.stateUses.push_back({countSymbol});
            r.workspaceRequires.clear();
            r.halo.box=2;
            r.workspaceProvides={"volume.velocityOld","volume.alphaOld","particle.positionOld","particle.velocityOld",
                                 "particle.dragResponse","volume.dragReaction","particle.drifted"};
            if(faceHistory || system.registry.contains("levelSetTransport")) {
                r.workspaceProvides.push_back("volume.intrinsicOld");
                r.operatorBindings.push_back("freeze (total speed - point volume velocity) / carrier opening from the accepted endpoint, canonical face COPY");
                if(system.registry.contains("levelSetTransport"))
                    r.operatorBindings.push_back("limit distance inflow CFL before drift");
            }
            if(collision) {
                r.stateUses.push_back({"particleDiameter"});
                r.workspaceProvides.push_back("particle.diameterOld");
            }
            r.operatorBindings.push_back(endpoint?
                "bound end-velocity drift, occupancy and swept liquid, then solve coupled drag with the accepted interval before displacement":
                coupled?
                "bound old-velocity drift, occupancy and swept liquid, then solve coupled drag with the accepted interval before displacement":
                "prepare old drag and loading on canonical cells, bound rates by the minimum remaining capacity");
        } else if(displacement && role==Role::Acceleration) {
            r.workspaceProvides={"particle.accelerated"};
            r.requirements.push_back("keep candidate X,V paired with the old host until all directional sweeps have been deposited");
        } else if(role==Role::Drift)r.workspaceProvides={"particle.drifted"};
        else {
            r.workspaceProvides={"particle.routed"};
            r.commitRequires={"particle.routed"};
            r.stateEffects={{"particlePosition",true,false}};
            if(role==Role::Acceleration)r.stateEffects.push_back({"particleVelocity",true,false});
        }
    }
    if(faceHistory && (role==Role::Momentum || role==Role::Projection)) {
        // U 的候选和历史不是同一版本。压力重算可以替换候选，旧面速与旧格心量仍属本次区间。
        r.workspaceRequires.insert(r.workspaceRequires.end(),{"volume.velocityOld","volume.intrinsicOld"});
        if(role==Role::Projection)r.stateUses.push_back({"U",StateVersion::OldTime,false,"volume.velocityOld"});
        r.operatorBindings.push_back("assemble face history from accepted intrinsic speed minus the same interpolation of old U; use the selected first-interval rule");
    }
    if(role==Role::Current || (role==Role::SelfField && feedback && motional))
        contacts(motional,false,paired,spatial,feedback);
    // 定势产气的静电解在压力校正之前仅产生面迹。功率与力必须等到端点速度就绪。
    const auto productRole=feedback?Role::SelfField:feed && !movingFeed?Role::Projection:Role::Current;
    if(electric && role==productRole)products(spatial,feedback);
    if(role==Role::SelfField)magneticProducts();
    if(role==Role::Magnetic) {
        local(Physics::AxialMagnetics::current());
        local(Physics::AxialMagnetics::dissipation());
        local(Physics::AxialMagnetics::induction());
        local(Physics::AxialMagnetics::lorentz());
        r.operatorBindings.push_back("axial current and heat use sigma Ez and Jz Ez, recover curl of Az from opposite magnetic face fluxes then apply J cross B");
    }
    if(displacement && (role==Role::Volume || role==Role::Transfer)) {
        // alpha 是受约束的工作值。点占位来自已路由的同一工作区，不能读尚未提交的物理列。
        const auto law=Physics::Particles::exclusion();
        const auto& supplied=system.registry.at(law.id);
        if(canonicalFormula(supplied)!=canonicalFormula(law))
            throw std::invalid_argument(call.occurrence+": cannot enforce "+formulaText(supplied)+". Required: "+formulaText(law));
        member(law.id,"alpha");
        r.operatorBindings.push_back(role==Role::Volume?
            "particleExclusion: test zero factors on owned cells at both ends of each sweep, require pure liquid on swept supports and zero incident Eulerian gas sweeps":
            "particleExclusion: verify disjoint remapped alpha and particleFraction before using the new endpoint");
    }
    if(role==Role::Reconstruct || role==Role::Correct || role==Role::Transfer) {
        // 交接改变气量表示时在同一操作内重建。复用同一约束，不另立几何推进或存储。
        if(role==Role::Transfer)member("interfaceDistance","distance");
        member("interfaceCurvature","curvature");
        const auto& relation=system.registry.at("interfaceCurvature");
        r.operatorBindings.push_back(dependsOn(relation.rhs,"alpha")?
            "curvature: divergence of normalized negative gas-fraction gradients on canonical faces with regularized magnitude":
            "curvature: divergence of regularized gas-outward distance normals on canonical faces");
        for(const auto& side:FDM::InterfacePatch::sides) {
            const auto id="inletCoverage_"+side;
            if(!system.registry.contains(id))continue;
            // 裁剪的是可行法向集合，端点体积和法向的重新反演由既有几何操作内部完成。
            member(id,"gasTrace_"+side);
            if(spatial && system.registry.contains("particleMotion"))
                r.operatorBindings.push_back(side+": share inlet geometry with accepted PLIC probes and selected gas-transfer gaps, evaluate pure jumps on the queried fraction with three halo layers");
            r.operatorBindings.push_back(side+": conserve the cell volume, cover the prescribed pure inlet and include a boundary jump in redistancing");
        }
    }
    if(role==Role::Current || role==Role::Magnetic) {
        member("phaseConductivity","electricalConductivity");
        r.operatorBindings.push_back("cell phase blend on the transported volume fractions, including point occupancy when present");
    }
    // 最后一项产生整场接受候选。分片存在时两份存储先就绪，之后才能发布总量和依赖总量的闭合。
    if(closeFeed) {
        if(!spatial)r.operatorBindings.push_back("close the gas speed on the last pressure correction, reuse its frozen stress and predictor, count only the converged correction");
        r.halo.box=2;
        r.workspaceRequires.insert(r.workspaceRequires.end(),{"predictedFaceSpeed","pressureResponse"});
        r.workspaceProvides.push_back("projectedCarrier");
        if(paired)r.workspaceProvides.push_back("projectedCarrierFaces");
    }
    // 动生直供收敛时已有 p、U 候选。共速分片还要先拆分 alpha，载流物性与电场只能登记一次发布。
    const bool finalCarrier=partition?role==Role::Allocation:
                            after?role==Role::Transfer:movingFeed?closeFeed:role==Role::Projection;
    if(closeFeed && partition)r.writes.insert(r.writes.end(),{"p","U"});
    if(finalCarrier) {
        member("carrierDensity","rho");
        if(system.state.contains("shearRate")) {
            member("strainRateMagnitude","shearRate");
            r.operatorBindings.push_back("symmetric cell velocity gradient with physical-face closure, hypot norm and logarithmic regularized power law");
        }
        member("carrierViscosity","mu");
        member("carrierMomentumDensity","rhoU");
        r.operatorBindings.push_back("publish volume-weighted carrier density, intrinsic viscosity and carrier momentum at accepted U, alpha and occupancy");
        for(const char* id:{"U","p","alpha","rho","mu","rhoU","distance"})
            r.stateEffects.push_back({id,true,true});
        if(displacement)r.stateEffects.push_back({"particleFraction",true,true});
        if(spatial)r.stateEffects.push_back({"plicArea",true,true});
        if(system.state.contains("plicNormal"))r.stateEffects.push_back({"plicNormal",true,true});
        if(system.state.contains("heightWeight"))r.stateEffects.push_back({"heightWeight",true,true});
        if(system.state.contains("shearRate"))r.stateEffects.push_back({"shearRate",true,true});
        r.stateEffects.push_back({"curvature",true,true});
        if(feed) {
            // 无论电流先解还是与投影迭代，物理量均等同代 alpha、beta 和 U 就绪后才发布。
            r.stateEffects.push_back({"electricalConductivity",true,true});
            if(spatial)r.stateEffects.push_back({"magneticInduction",true,true});
            if(paired)r.stateEffects.push_back({"electricVelocity",true,true});
            if(!feedback)for(const char* id:{"electricPotential","currentDensity","jouleHeating","lorentzForce"})
                r.stateEffects.push_back({id,true,true});
            if(closeFeed && feedback)for(const auto& id:r.writes)r.stateEffects.push_back({id,true,true});
            if(closeFeed)r.writes.insert(r.writes.end(),{"p","U","rho","mu","rhoU"});
        }
    }
    for(const auto& face:electrodes) {
        const auto& j=system.state.at(face.current.name());
        const bool fixed=j.constantValue.has_value();
        if(system.state.contains(face.inventory().name())) {
            const auto target=face.inventory().name();
            const auto pending="electric.surfaceInlet."+face.side;
            if(role==Role::Volume) {
                member(face.productionId(),face.generated().name());
                member(face.releaseId(),face.rate.name());
                member(face.storageId(),target);
                member(face.deliveryId(),face.speed.name());
                constant(face.initial().name());
                if(!fixed)r.stateUses.push_back({face.current.name()});
                r.stateUses.push_back({target});
                r.writes.push_back(target);
                r.stateEffects.push_back({target,true,false});
                r.workspaceProvides.push_back(pending);
                r.operatorBindings.push_back(face.side+
                    ": one forward Euler surface balance per physical interval on owned faces, dt <= residenceTime; "
                    "old outward J generates gas, old inventory feeds the sweep, keep endpoint inlet speed fixed through corrections");
            }
            if(role==Role::Projection || (!spatial && role==Role::Momentum)) {
                r.workspaceRequires.push_back(pending);
                r.operatorBindings.push_back(face.side+": prescribed release from candidate surface inventory, zero pressure response, COPY normal trace for stress");
            }
            continue;
        }
        // 直接定流只在编译时求一次值。直接定势须在最终电流的产生者内消元。
        if(fixed?role!=Role::Projection:!(movingFeed?closeFeed:role==Role::Current))continue;
        member(face.productionId(),face.rate.name());
        member(face.deliveryId(),face.speed.name());
        r.operatorBindings.push_back(face.side+(fixed?
            ": constant normal current, evaluate local mass flux and normal velocity before mesh projection, zero current gives zero gas flux":
            ": use the canonical outward current, eliminate mass flux and normal velocity before accepting the endpoint"));
    }
    // 常量不占用旧态快照。由真实右端收集，避免新增一个阻力闭合后重写粒子依赖表。
    const auto coefficients=[&](const auto& self,const FormulaExpr& node)->void {
        if(node.kind()==FormulaExpr::Kind::Symbol && system.state.contains(node.name()))constant(node.name());
        for(const auto& operand:node.arguments())self(self,operand);
    };
    if(role==Role::Momentum || role==Role::Acceleration)coefficients(coefficients,eq.rhs);
    if(system.registry.contains("particleMomentum") &&
       ((role==Role::Drift && (displacement || average || endpoint)) || (role==Role::Volume && !displacement)))
        coefficients(coefficients,system.registry.at("particleMomentum").rhs);
    if(gravity && role==Role::Projection)for(const auto* id:Physics::Gravity::components)constant(id);
    r.stepWorkspaces=r.workspaceProvides;
    return r;
}
}
