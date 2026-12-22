/// @file SF_pressureCoupling.cpp
/// @brief pressure-constraint coupling preset 的匹配与贡献实现。

#include "SF_pressureCoupling.h"
#include "core/system/SF_operationIds.h"
#include "core/system/SF_scheduleIds.h"
#include "core/system/SF_how.h"
#include "SF_affine.h"
#include "SF_cell.h"
#include "SF_scalarMethod.h"
#include "SF_solvePlan.h"
#include "SF_numericalSystem.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <set>

namespace SF::System {
void compileProjectionStages(CompiledExecutionProgram& program,const CompiledNumericalSystem& numerics) {
    const auto& time=numerics.time.recipe;
    if(!numerics.projectedStages() || time.topology()!=FDM::TimeTopology::ExplicitStages ||
       program.hasTemporalRoot || !program.temporalParticipants.empty())
        throw std::invalid_argument("Pressure stage projection needs one explicit recipe and no other temporal group");
    const auto& response=numerics.facePrediction->response;
    CompiledEquationCall* correction=nullptr;
    bool predictor=false,publication=false;
    for(auto& step:program.steps) {
        const auto error="Pressure stage projection at "+step.source.occurrence+": ";
        if(step.source.stepScoped)
            throw std::invalid_argument(error+"an explicit Step frequency cannot repeat in the recipe stage loop");
        if(step.temporalResidual || step.stageLocal)
            throw std::invalid_argument(error+"an additional Stage reader or integration needs a shared projection barrier");
        if(const auto* cell=cellEquation(step)) {
            if(predictor || step.source.occurrence!=response || cell->potential!="p" || cell->capacity!="rho" ||
               cell->gradients.size()!=1 || !cell->gradients.front().kernel)
                throw std::invalid_argument(error+"requires one velocity predictor with the explicit -grad(p)/rho response");
            for(const auto& use:step.stateUses)
                if(use.version!=StateVersion::Current || use.kind!=TargetKind::Physical ||
                   (use.symbol!=step.target.symbol && use.symbol!=cell->potential))
                    throw std::invalid_argument(error+"only the stage velocity and the current pressure multiplier are bound");
            for(auto index:cell->terms) {
                const auto& term=numerics.operators.at(index);
                // 已编译的瞬时点源只读固定几何和本阶段的 U，随显式动量评价一次。
                if(term.operation==Math::Op::Source && term.primitiveSource &&
                   !term.fieldSource.bind && term.coefficientState.empty()) continue;
                if(!term.coefficientState.empty() || !term.primitiveSpatial || term.primitiveSource)
                    throw std::invalid_argument(error+"no stage treatment for additional field readers or variable coefficients at "+term.occurrence);
            }
            predictor=true;
            step.temporalMethod=FDM::toString(time.id());
            step.requirements.push_back("one explicit spatial contribution per stage, projected history, current stage pressure response");
        } else if(step.backendProvider!="flow.pressure-operators" && step.backendProvider!="flow.rhie-chow") {
            throw std::invalid_argument(error+"no stage publication or snapshot for "+step.equationMethod);
        }
        if(step.equationMethod=="PressureCorrection") {
            if(correction) throw std::invalid_argument(error+"repeat the complete correction pass in HOW instead of binding a second pressure response");
            correction=&step;
        }
        publication|=step.faceFlux && step.faceFlux->corrected;
    }
    if(!predictor || !correction || !publication)
        throw std::invalid_argument("A projected stage requires a predictor, pressure correction and corrected face publication");
    // 根级准备选择一次 dt 和 U^n。固定时间外迭代的响应、边界及首个面通量属于本阶段。
    const auto& root=program.loweredRoot;
    const auto& children=root.children;
    if(root.kind!=PlanNodeKind::Sequence || root.repetitions!=1 || children.size()<4 ||
       children[0].operation!=OpIds::CellPrepare || children[1].operation!=OpIds::PressurePrepare ||
       children.back().children.empty() || children.back().children.back().operation!=OpIds::TimeCommit)
        throw std::invalid_argument("Projected pressure HOW requires one interval preparation, a complete pressure body and one terminal Commit");
    // 此处仅展开未标注频率的完整约束体。原有 Current/Working 表示阶段内的迭代版本。
    const auto frequency=[&](const auto& self,ExecutionScope& scope)->void {
        if(scope.kind==ExecutionKind::Commit || scope.kind==ExecutionKind::StageLoop || scope.kind==ExecutionKind::BlockSolve)
            throw std::invalid_argument("Pressure stage projection cannot repeat Commit, an authored StageLoop or BlockSolve: "+scope.id);
        scope.frequency=ExecutionFrequency::Stage;
        for(auto& child:scope.children) self(self,child);
    };
    if(program.root.children.empty() || program.root.children.back().kind!=ExecutionKind::Commit)
        throw std::invalid_argument("Pressure stages require one terminal physical Commit");
    for(auto& child:program.root.children)
        if(&child!=&program.root.children.back()) frequency(frequency,child);
    auto& schedule=program.temporalRoot;
    schedule.kind=PlanNodeKind::Sequence;
    schedule.id=schedule.name="projected.interval";
    schedule.children.assign(children.begin(),children.begin()+2);
    SolvePlanNode stages;
    stages.kind=PlanNodeKind::StageLoop;
    stages.id=stages.name="recipe.projectedStages";
    stages.repetitions=time.stageCount();
    const auto add=[&](const char* id,const char* name,OperationStage phase) {
        SolvePlanNode node;
        node.kind=PlanNodeKind::Update;
        node.operation=node.id=id;
        node.name=name;
        node.provider=correction->backendProvider;
        stages.children.push_back(std::move(node));
        correction->operations.push_back({id,name,phase,{OperationCapability::PressureSchedule},
            {OriginKind::Generated,correction->source.occurrence}});
    };
    correction->temporalStagePrepare=OpIds::ProjectionStageBegin;
    correction->temporalAdvance=OpIds::ProjectionStageEnd;
    add(OpIds::ProjectionStageBegin,"bind stage velocity, time and pressure response",OperationStage::Prepare);
    stages.children.insert(stages.children.end(),children.begin()+2,children.end()-1);
    add(OpIds::ProjectionStageEnd,"retain the projected velocity increment and corrected face flux",OperationStage::CorrectionCommit);
    schedule.children.push_back(std::move(stages));
    schedule.children.push_back(children.back());
    program.hasTemporalRoot=true;
}

std::string validatePressureProgram(const ExecutableEquationSystem& equations,
        const CompiledNumericalSystem& numerics,const CompiledSolvePlan& plan) {
    const auto& program=plan.compiledProgram;
    if(!numerics.facePrediction || numerics.facePrediction->response.empty() || !numerics.pressureOperator)
        return "Pressure correction needs a compiled cell response, numerical inputs and persistent Rhie-Chow flux";
    const auto& input=*numerics.pressureOperator;
    const auto validRelaxation=[](double value){return std::isfinite(value) && value>0.0 && value<=1.0;};
    if (!validRelaxation(input.velocityRelaxation) || !validRelaxation(input.pressureRelaxation))
        return "Pressure correction requires relaxation factors in (0, 1].";
    if (input.reference.referenceCell<0 || !std::isfinite(input.reference.referencePressure))
        return "Pressure correction requires a non-negative referenceCell and finite referencePressure.";
    FDM::validateLinearSolverConfig(input.pressureLinear,"pressure linear solver");
    if(equations.constraints.size()!=1 || equations.constraints.front().id!="C_INCOMPRESSIBILITY")
        return "Constant-density pressure requires its incompressibility constraint; additional constraint treatment is not implemented";
    if(program.hasTemporalRoot!=numerics.projectedStages() || !program.temporalParticipants.empty())
        return "Pressure correction needs its complete projected stage and cannot mix independent temporal participants";
    for(const auto& boundary:equations.boundaryClosures) {
        if(boundary.usesVelocityPressureWall() && (boundary.isPlaneWall() || boundary.publishesSamples())) continue;
        return "Pressure spatial boundary port is not implemented for declared closure "+boundary.id+" (owner="+boundary.provider+")";
    }
    bool fixed=false;
    const auto response=std::find_if(program.steps.begin(),program.steps.end(),[&](const auto& call){return call.source.occurrence==numerics.facePrediction->response;});
    const bool working=response!=program.steps.end() && response->target.kind==TargetKind::Working;
    std::set<std::string> protectedStorage;
    const auto protect=[&](const std::string& id) {
        protectedStorage.insert(id);
        if(equations.state.contains(id))protectedStorage.insert(equations.state.at(id).storageKey);
    };
    for(const auto& call:program.steps)if(!cellEquation(call) && !std::any_cast<CompiledAffineEquation>(&call.providerContract) && !std::any_cast<CompiledScalarEquation>(&call.providerContract) && call.coefficientProvides.empty()) {
        const auto context="Pressure HOW step="+call.source.occurrence+" equation="+call.source.equation+" target="+call.target.symbol+": ";
        const std::set<std::string> pressureActions{
            OpIds::CellPrepare,OpIds::CellAccept,OpIds::FaceFluxPredict,OpIds::PressureBoundaryPrepare,
            OpIds::PressureAssemble,OpIds::PressureSolve,OpIds::PressureUpdatePrepare,
            OpIds::VelocityCorrect,OpIds::FluxCorrect,OpIds::PressureCorrectionCommit,
            OpIds::PressureRelaxationApply,OpIds::PressureFluxConsistencyRestore,OpIds::PressureConvergenceEvaluate};
        bool found=false,valid=true;
        const auto action=[&](const std::string& id){if(!id.empty()){found=true;valid=valid && pressureActions.count(id);}};
        action(call.backendOperation);
        const auto fragment=[&](const auto& self,const SolvePlanNode& node)->void {
            action(node.operation);for(const auto& child:node.children)self(self,child);
        };fragment(fragment,call.fragment);
        if(!found || !valid)return context+"selected operations lack an implemented fixed-time pressure resource treatment";
        fixed|=std::any_of(call.stepInputs.begin(),call.stepInputs.end(),[](const auto& input) {
            return input.operation==OpIds::PressureStepBegin;
        });
        for(const auto* ids:{&call.writes,&call.workspaceRequires,&call.workspaceProvides,&call.workspaceInvalidates})
            for(const auto& id:*ids)protect(id);
        protect(call.target.workspace);
        for(const auto& resource:call.target.resources)protect(resource.storage);
    }
    for(const auto* id:{"U","p","rho","phi","deltaP"}) {
        if(!equations.state.contains(id))return "Pressure resource missing STATE "+std::string(id);
        protect(id);
    }
    for(const auto& layout:std::vector<std::pair<std::string,int>>{{"U",3},{"p",1},{"phi",1}}) {
        const auto& state=equations.state.at(layout.first);
        if(state.components!=layout.second || state.readOnly())
            return "Incompatible writable pressure STATE layout: "+state.id;
    }
    if(working!=fixed)return "Pressure Working predictor and fixed-time relaxation must be selected together";
    std::set<std::string> localOwners;
    for(const auto& call:program.steps)if(std::any_cast<CompiledAffineEquation>(&call.providerContract)) {
        const auto context="Pressure local step="+call.source.occurrence+" equation="+call.source.equation+" target="+call.target.symbol+": ";
        const auto& output=equations.state.at(call.target.symbol);
        if(protectedStorage.count(output.id) || protectedStorage.count(output.storageKey))
            return context+"aliases protected predictor/pressure storage="+output.storageKey+"; no explicit consistency treatment for this writer";
        const bool independentBacking=output.storageBinding==StorageBinding::TransientWorkspace
            || (output.evaluation==StateEvaluation::Materialized
                && (output.storageBinding==StorageBinding::NamedDistributed
                    || output.storageBinding==StorageBinding::ProviderDistributed));
        if(call.stageLocal || call.temporalResidual || call.target.kind!=TargetKind::Physical
            || !independentBacking || output.storageKey.empty())
            return context+"requires independent materialized scalar storage; pressure state/flux writes need an implemented consistency treatment";
        if(!localOwners.insert(output.storageKey).second)
            return context+"storage has multiple local publication owners";
        for(const auto& read:call.stateUses)
            if(read.version!=StateVersion::Current || (read.kind!=TargetKind::Physical && read.kind!=TargetKind::Working) || read.halo || !read.snapshot.empty() || read.perIteration)
                return context+"requires Current Physical/Working input; no Stage/OldTime/snapshot pressure treatment is bound";
    }
    for(const auto& call:program.steps)if(!call.coefficientProvides.empty()) {
        const auto context="Pressure coefficient step="+call.source.occurrence+": ";
        if(call.temporalResidual || call.stageLocal || call.coefficientVersion!=StateVersion::Current)
            return context+"requires a nonintegrated Step publication; no pressure RK coefficient treatment";
        for(const auto& id:call.writes) {
            const auto& output=equations.state.at(id);
            if(protectedStorage.count(id) || protectedStorage.count(output.storageKey))return context+"aliases pressure/predictor storage="+output.storageKey;
        }
        for(const auto& use:call.stateUses)if(use.version!=StateVersion::Current || use.halo || use.perIteration || !use.snapshot.empty())
            return context+"requires actual Current Physical/Working inputs";
    }
    for(const auto& call:program.steps)if(const auto* scalar=std::any_cast<CompiledScalarEquation>(&call.providerContract)) {
        const auto& output=equations.state.at(scalar->target);
        if(!scalar->sequential || protectedStorage.count(output.id) || protectedStorage.count(output.storageKey)
            || (output.storageBinding!=StorageBinding::NamedDistributed && output.storageBinding!=StorageBinding::ProviderDistributed))
            return "Pressure scalar step="+call.source.occurrence+" requires independent owned scalar backing and explicit Step treatment";
    }
    const auto method=[&](const ExecutionScope& node)->std::string_view {
        const auto call=std::find_if(program.steps.begin(),program.steps.end(),[&](const auto& c){return c.source.occurrence==node.step.occurrence;});
        return call==program.steps.end()?std::string_view{}:call->equationMethod;
    };
    // The prediction consumes the published working sample and its original
    // response. Independent reads can intervene; writes cannot silently change
    // that tuple. Compare actual backing slices, including aliases.
    struct Slice {std::string storage;int offset,components;VariableLocation location;};
    const auto compiled=[&](const ExecutionScope& node)->const CompiledEquationCall* {
        if(node.kind!=ExecutionKind::EquationCall)return nullptr;
        const auto at=std::find_if(program.steps.begin(),program.steps.end(),[&](const auto& c){return c.source.occurrence==node.step.occurrence;});
        return at==program.steps.end()?nullptr:&*at;
    };
    const auto stateSlice=[&](const StateUse& use)->Slice {
        const auto& symbol=equations.state.at(use.symbol);
        if(use.kind==TargetKind::Physical)return {symbol.storageKey,symbol.componentOffset,symbol.components,symbol.location};
        const auto kind=use.kind==TargetKind::Working?StateViewKind::Working:StateViewKind::Correction;
        const auto view=std::find_if(program.stateViews.begin(),program.stateViews.end(),[&](const auto& v){return v.symbol==use.symbol && v.kind==kind;});
        if(view==program.stateViews.end())throw std::runtime_error("Missing prediction input view: "+use.symbol);
        return {view->storage,view->componentOffset,view->components,view->location};
    };
    std::string predictionError;
    const auto predictionInputs=[&](const auto& self,const ExecutionScope& scope)->void {
        std::set<std::size_t> consumed;
        for(std::size_t i=0;i<scope.children.size();++i) {
            const auto* predictor=compiled(scope.children[i]);
            if(!predictor || predictor->source.occurrence!=numerics.facePrediction->response)continue;
            std::size_t end=i+1;
            for(;end<scope.children.size();++end) {
                const auto* call=compiled(scope.children[end]);
                if(!call || call->source.occurrence==numerics.facePrediction->response)break;
                if(call->faceFlux && !call->faceFlux->corrected)break;
            }
            const auto* flux=end<scope.children.size()?compiled(scope.children[end]):nullptr;
            if(!flux || !flux->faceFlux || flux->faceFlux->corrected) {
                predictionError="Producer="+predictor->source.occurrence+" view=U.Working: missing surfaceFlux consumer in the same scope; no automatic snapshot/reordering";return;
            }
            if(flux->faceFlux->velocityView==TargetKind::Physical && predictor->target.kind!=TargetKind::Physical) {
                predictionError="Consumer="+flux->source.occurrence+" requests Physical velocity not published by producer="+predictor->source.occurrence;return;
            }
            consumed.insert(end);
            std::vector<Slice> guarded;
            for(const auto& use:flux->stateUses)guarded.push_back(stateSlice(use));
            guarded.push_back(stateSlice(StateUse{"U"}));
            std::set<std::string> workspaces(predictor->workspaceProvides.begin(),predictor->workspaceProvides.end());
            for(const auto& output:predictor->viewOutputs)workspaces.insert(output.storage);
            for(std::size_t j=i+1;j<end;++j) {
                const auto& call=*compiled(scope.children[j]);
                const auto fail=[&](const std::string& storage) {
                    predictionError="Producer="+predictor->source.occurrence+" consumer="+flux->source.occurrence
                        +" view=U.Working/p/response conflicts with writer="+call.source.occurrence
                        +" equation="+call.source.equation+" target="+call.target.symbol+" storage="+storage;
                };
                const auto writes=[&](const Slice& slice) {
                    if(workspaces.count(slice.storage)){fail(slice.storage);return;}
                    for(const auto& input:guarded)if(!slice.storage.empty() && slice.storage==input.storage && slice.location==input.location
                        && slice.offset<input.offset+input.components && input.offset<slice.offset+slice.components)fail(slice.storage);
                };
                for(const auto& resource:call.target.resources)if(resource.access!=ResourceAccessMode::Read)
                    writes({resource.storage,resource.componentOffset,resource.components,equations.state.contains(call.target.symbol)?equations.state.at(call.target.symbol).location:call.target.workspaceLocation});
                for(const auto& effect:call.stateEffects) {
                    if(equations.state.contains(effect.symbol))writes(stateSlice(StateUse{effect.symbol}));
                    else if(workspaces.count(effect.symbol))fail(effect.symbol);
                }
                for(const auto& output:call.viewOutputs)writes({output.storage,output.componentOffset,output.components,output.location});
                for(const auto* tokens:{&call.workspaceProvides,&call.workspaceInvalidates})for(const auto& token:*tokens)
                    if(workspaces.count(token))fail(token);
                if(!predictionError.empty())return;
            }
        }
        for(std::size_t i=0;i<scope.children.size();++i) {
            const auto* call=compiled(scope.children[i]);
            if(call && call->faceFlux && !call->faceFlux->corrected && !consumed.count(i)) {
                predictionError="Consumer="+call->source.occurrence+" requires one published predictor tuple in the same scope";return;
            }
            self(self,scope.children[i]);if(!predictionError.empty())return;
        }
    };predictionInputs(predictionInputs,program.root);
    if(!predictionError.empty())return predictionError;
    std::string error;
    const auto scopes=[&](const auto& self,const ExecutionScope& scope)->unsigned {
        if(scope.kind==ExecutionKind::StageLoop || scope.kind==ExecutionKind::BlockSolve || !scope.commitSources.empty())
            error="Pressure HOW scope="+scope.id+": stage/block or explicit state COPY has no pressure consistency treatment";
        // Local arithmetic does not turn an uncommitted pressure-solve loop
        // into a complete correction loop with velocity/pressure/flux updates.
        constexpr unsigned correction=1,other=2,predictor=4;
        const auto implementation=scope.kind==ExecutionKind::EquationCall?method(scope):std::string_view{};
        unsigned members=implementation=="PressureCorrection"?correction
            :scope.kind==ExecutionKind::EquationCall && scope.step.occurrence==numerics.facePrediction->response?other|predictor
            :implementation.empty() || implementation=="LocalAffine" || implementation=="CellExplicit"?0:other;
        for(const auto& child:scope.children)members|=self(self,child);
        if(scope.kind==ExecutionKind::Sequence && (members&predictor) && scope.repetitions!=1)
            error="Pressure HOW scope="+scope.id+": predictor repetition requires the explicit fixed-time iteration Loop contract";
        if(scope.kind==ExecutionKind::Loop && (members&predictor)) {
            if(!working && scope.repetitions!=1)
                error="Pressure HOW scope="+scope.id+": repeated physical predictor would advance a full dt; select the implemented fixed-time Working treatment";
            if(working && !scope.terminationSignal.empty() && scope.terminationSignal!=kPressureOuterConvergedSignal)
                error="Pressure HOW scope="+scope.id+": selected convergence kernel does not provide signal "+scope.terminationSignal;
        }
        if(members==correction && scope.repetitions!=1)
            error="Pressure HOW scope="+scope.id+": repeated uncommitted pressure solves require a non-orthogonal implementation";
        return members;
    };
    scopes(scopes,program.root);
    return error;
}

PressureCouplingInputs pressureCouplingInputs(EquationCall predictor,PressurePredictorKind representation) {
    const bool conservative=representation==PressurePredictorKind::ConservativeMomentum;
    PressureCouplingInputs input;
    input.predictor=std::move(predictor);input.representation=representation;
    input.predictorTarget={input.predictor.target.symbol,conservative ? TargetKind::Physical : TargetKind::Working};
    input.predictorOccurrence="predictor";input.constraint="C_INCOMPRESSIBILITY";
    input.correction={"pSimple",{"deltaP",TargetKind::Correction}};
    input.velocityUpdate={"correctU",{input.predictor.target.symbol}};
    input.pressureUpdate={"correctP",{"p",conservative ? TargetKind::Working : TargetKind::Physical}};
    input.fluxUpdate={"correctFluxp",{conservative ? "fluxValidity" : "phi",conservative ? TargetKind::Workspace : TargetKind::Physical}};
    if (!conservative) {
        input.fluxPrediction={"predictFlux",{"phi",TargetKind::Working}};
    }
    if (conservative) {
        input.fusedBalances={{"continuity",{"rho"}},{"energy",{"rhoE"}}};
        input.publication={"publishPressure",{"rhoE"}};
    }
    input.relaxation={"relaxIterate",{"iterate",TargetKind::Workspace}};
    input.fluxConsistency={"restoreFlux",{conservative ? "fluxValidity" : "phi",TargetKind::Workspace}};
    input.convergence={"checkConvergence",{"converged",TargetKind::Workspace}};
    return input;
}

void applyPressureExecution(ExecutionProgram& program,
                            const CouplingPresetRequest& request,
                            const PressureCouplingInputs& input) {
    if (request.outerCorrectors<=0 || request.pressureCorrectors<=0 || request.nonOrthogonalCorrectors<0)
        throw std::runtime_error("Pressure HOW requires valid corrector counts.");
    if (request.presetKind==FDM::PressureCouplingPreset::PISO && request.outerCorrectors!=1)
        throw std::runtime_error("The PISO preset has one outer pass.");
    if (request.presetKind==FDM::PressureCouplingPreset::SIMPLE && request.pressureCorrectors!=1)
        throw std::runtime_error("The SIMPLE preset has one pressure correction per outer pass.");
    auto& entries=program.root.children;
    const auto matches=[](const ExecutionScope& node,const EquationCall& call) {
        return node.kind==ExecutionKind::EquationCall && node.step.equation==call.equation
            && node.step.target.symbol==call.target.symbol && node.step.target.kind==call.target.kind
            && node.step.occurrence==call.occurrence;
    };
    if (input.predictorOccurrence.empty() || input.predictorTarget.symbol!=input.predictor.target.symbol)
        throw std::runtime_error("Pressure method requires an explicit predictor occurrence and matching target.");
    const auto count=std::count_if(entries.begin(),entries.end(),[&](const auto& node){return matches(node,input.predictor);});
    if (count!=1) throw std::runtime_error("Pressure HOW requires one referenced predictor: "+input.predictor.equation+" / "+input.predictor.occurrence);
    for (const auto& balance:input.fusedBalances)
        if (std::count_if(entries.begin(),entries.end(),[&](const auto& node){return matches(node,balance);})!=1)
            throw std::runtime_error("Pressure HOW requires one referenced fused balance: "+balance.equation);
    const auto found=std::find_if(entries.begin(),entries.end(),[&](const auto& node){return matches(node,input.predictor);});
    ExecutionScope predictor=*found;
    entries.erase(found);
    predictor.step.target=input.predictorTarget;
    // The single PISO predictor publishes U to the physical target. RhieChow can
    // still borrow the same occurrence's Working view for its face response.
    if(request.presetKind==FDM::PressureCouplingPreset::PISO
        && input.representation==PressurePredictorKind::Velocity)
        predictor.step.target.kind=TargetKind::Physical;
    predictor.step.occurrence=input.predictorOccurrence;
    predictor.id=predictor.step.occurrence;
    predictor.order=10;predictor.slots={"predictor"};
    predictor.origin={OriginKind::Generated,request.preset+" transforms "+input.predictor.equation+" occurrence="+input.predictor.occurrence+" -> "+input.predictor.target.symbol+" @ 10; source="+predictor.origin.source};
    entries.erase(std::remove_if(entries.begin(),entries.end(),[&](const auto& node) {
        return std::any_of(input.fusedBalances.begin(),input.fusedBalances.end(),[&](const auto& call){return matches(node,call);});
    }),entries.end());
    if(request.presetKind!=FDM::PressureCouplingPreset::PISO
        && request.presetKind!=FDM::PressureCouplingPreset::SIMPLE
        && request.presetKind!=FDM::PressureCouplingPreset::PIMPLE)
        throw std::runtime_error("No selected built-in pressure algorithm.");
    const Provenance origin{OriginKind::BuiltinPreset,"builtin "+request.preset};
    const auto call=[&](const EquationCall& reference,Order order) {
        if(reference.equation.empty() || reference.target.symbol.empty())
            throw std::runtime_error("Pressure contribution has an empty equation/target reference.");
        return How::call(reference,order,origin);
    };
    auto correction=How::scope(ExecutionKind::Sequence,"pressureCorrection",{
        How::loop("nonOrthogonal",request.nonOrthogonalCorrectors+1,{call(input.correction,10)},10,origin),
        call(input.velocityUpdate,20),
        call(input.pressureUpdate,30),
        call(input.fluxUpdate,40)
    },0,origin);
    if(!input.publication.equation.empty())correction.children.push_back(call(input.publication,50));

    // The pressure pass is shared by all three algorithms. SIMPLE uses one
    // pass per outer iteration; PISO/PIMPLE repeat the complete corrected pass.
    if(request.presetKind==FDM::PressureCouplingPreset::SIMPLE)correction.order=20;
    else correction=How::loop("pressure",request.pressureCorrectors,{std::move(correction)},20,origin);

    std::vector<ExecutionScope> predict;
    predict.push_back(std::move(predictor));
    if(!input.fluxPrediction.equation.empty())predict.push_back(call(input.fluxPrediction,15));

    if(request.presetKind==FDM::PressureCouplingPreset::PISO) {
        for(auto& node:predict)entries.push_back(std::move(node));
        correction.slots={"transport"};
        entries.push_back(std::move(correction));
        program.root.slots.push_back("coupling");
    } else {
        predict.push_back(std::move(correction));
        predict.push_back(call(input.relaxation,30));
        auto consistency=call(input.fluxConsistency,40);consistency.slots={"transport"};
        predict.push_back(std::move(consistency));
        auto convergence=call(input.convergence,50);convergence.slots={"convergence"};
        const bool conservative=input.representation==PressurePredictorKind::ConservativeMomentum;
        if(!conservative && convergence.step.occurrence.empty()) {
            convergence.id="pressure.convergence";
            convergence.step.occurrence=convergence.id;
        }
        const auto convergenceOccurrence=convergence.step.occurrence;
        predict.push_back(std::move(convergence));
        auto outer=conservative
            ? How::loop("outer",request.outerCorrectors,std::move(predict),20,origin)
            : How::whileResidual("outer","pressure.outer",request.outerCorrectors,std::move(predict),1,20,origin);
        outer.slots={"coupling"};
        if(conservative)outer.terminationSignal=kPressureOuterConvergedSignal;
        else {
            const std::array<std::pair<const char*,double>,2> criteria={{{"pressure.iterate",request.iterationTolerance},{"pressure.continuity",request.continuityTolerance}}};
            for(int component=0;component<2;++component) {
                ResidualDefinition residual;residual.id=criteria[component].first;
                residual.occurrence=convergenceOccurrence;
                residual.target="p";residual.kind=ResidualKind::DiscreteEquation;residual.component=component;
                residual.normalization=ResidualNormalization::None;residual.absoluteTolerance=criteria[component].second;residual.relativeTolerance=0;
                residual.origin=origin;program.residuals.push_back(std::move(residual));
            }
            ResidualDefinition group;group.id="pressure.outer";group.members={"pressure.iterate","pressure.continuity"};group.origin=origin;
            program.residuals.push_back(std::move(group));
        }
        entries.push_back(std::move(outer));
    }
    program.root.kind=ExecutionKind::Push;
    program.recipeScopes=true;
}

std::vector<NumericalBinding> pressureNumerics(const CouplingPresetRequest& request,
        const PressureCouplingInputs& input) {
    const bool conservative=input.representation==PressurePredictorKind::ConservativeMomentum;
    const auto binding=[&](const EquationCall& call,const char* method) {
        return NumericalBinding{call.equation,method,{},call.occurrence};
    };
    auto predictor=binding(input.predictor,conservative ? "ConservativePressureMomentum" : "CellExplicit");
    predictor.occurrence=input.predictorOccurrence;
    for (const auto& balance:input.fusedBalances) predictor.inputs.push_back(balance.equation);
    std::vector<NumericalBinding> bindings{predictor,
        binding(input.correction,conservative ? "ConservativePressureCorrection" : "PressureCorrection"),
        binding(input.velocityUpdate,conservative ? "ConservativeVelocityCorrection" : "VelocityCorrection"),
        binding(input.pressureUpdate,conservative ? "ConservativePressureUpdate" : "PressureUpdate"),
        binding(input.fluxUpdate,conservative ? "ConservativeFluxCorrection" : "FluxCorrection")};
    if (!input.fluxPrediction.equation.empty()) {
        auto flux=binding(input.fluxPrediction,"RhieChow");flux.response=input.predictorOccurrence;
        bindings.push_back(std::move(flux));
    }
    if (!input.publication.equation.empty()) bindings.push_back(binding(input.publication,"ConservativePressurePublication"));
    if (request.presetKind!=FDM::PressureCouplingPreset::PISO) {
        bindings.push_back(binding(input.relaxation,conservative ? "ConservativeFixedTimeRelaxation" : "FixedTimeRelaxation"));
        bindings.push_back(binding(input.fluxConsistency,conservative ? "ConservativeFluxConsistency" : "FluxConsistency"));
        bindings.push_back(binding(input.convergence,conservative ? "ConservativeResidualConvergence" : "ResidualConvergence"));
    }
    return bindings;
}

} // namespace SF::System
