/// @file SF_howConfig.cpp
/// @brief 读取 HOW 预制所消费的压力迭代和各方程的独立线性求解参数。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include "private/SF_casePath.h"
#include "app/application/model/SF_configParser.h"
#include "app/application/model/SF_bindingParts.h"
#include "solver/system/SF_couplingPreset.h"
#include "solver/system/SF_declarations.h"
#include <algorithm>
#include <type_traits>
#include <utility>

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

void CaseAdapter::decodeAlgorithmSection() {
    const P* controls = &sections_.algorithm;
    auto& config = caseConfig_.solver.pressure;
    readOption(controls, "momentumRelaxation", config.coupling.momentumRelaxation);
    readOption(controls, "pressureRelaxation", config.coupling.pressureRelaxation);
    readOption(controls, "relativeTolerance", config.relativeTolerance);
    readOption(controls, "absoluteTolerance", config.absoluteTolerance);
    readOption(controls, "referenceCell", config.reference.referenceCell);
    readOption(controls, "referencePressure", config.reference.referencePressure);

    const auto* linear = optionBlock(controls, "linearSolvers");
    if (controls->contains("linearSolvers") && !linear)
        fatalCaseConfig("algorithm.linearSolvers must be a mapping.");
    // 是否支持稳定行号的正定标量分解由所选方程入口声明，不从字段名推测。
    auto parseLinear = [&](const char* name, FDM::LinearSolverConfig& target,bool scalarProjection=false) {
        if (!linear || !linear->contains(name)) return;
        const P* block = optionBlock(linear, name);
        const std::string context = std::string("algorithm.linearSolvers.") + name;
        if (!block) fatalCaseConfig(context + " must be a mapping.");
        // 不能让通用文本转换把显式错误参数当作未提供，或截断实数迭代次数。
        Model::Schema keys{{{"backend","string",true},{"solver","string",true},{"equilibration","string"}}};
        const auto numeric = [&](const char* key, auto& value) {
            constexpr bool integer = std::is_integral_v<std::decay_t<decltype(value)>>;
            keys.parameters.push_back({key,integer ? "integer" : "number"});
            if (block->contains(key) && !readOption(block,key,value))
                fatalCaseConfig(context + "." + key + (integer ? " must be an integer within range." : " must be a number."));
        };
        const auto backend = FDM::normalizeToken(optionText(block, "backend"));
        const auto precisionControl=[&] {
            keys.parameters.push_back({"solutionPrecision","string"});
            if (block->contains("solutionPrecision")) {
                const auto precision = optionText(block, "solutionPrecision");
                if (precision == "compensated") target.solutionPrecision = FDM::SolutionPrecision::Compensated;
                else if (precision == "double") target.solutionPrecision = FDM::SolutionPrecision::Double;
                else fatalCaseConfig("Scalar solutionPrecision must be double or compensated.");
            }
        };
        if (backend == "eigen") {
            if (!scalarProjection || FDM::normalizeToken(optionText(block, "solver")) != "simplicialldlt")
                fatalCaseConfig(context+" needs Eigen simplicialLDLT on a supported symmetric positive definite scalar system with stable row identities.");
            if (block->contains("equilibration") &&
                FDM::normalizeToken(optionText(block, "equilibration")) != "none")
                fatalCaseConfig("Eigen simplicialLDLT cannot use nonsymmetric row equilibration.");
            target.backend = FDM::LinearBackend::EigenSimplicialLDLT;
            precisionControl();
            numeric("schurPartitions",target.schurPartitions);
            numeric("refinementSteps",target.refinementSteps);
            numeric("relativeTolerance",target.relativeTolerance);
            numeric("absoluteTolerance",target.absoluteTolerance);
            keys.validate(*block,context);
            FDM::validateLinearSolverConfig(target,context);
            return;
        }
        if (backend == "native") {
            if (!scalarProjection || FDM::normalizeToken(optionText(block, "solver")) != "pcg" ||
                FDM::normalizeToken(optionText(block, "preconditioner")) != "jacobi")
                fatalCaseConfig(context + " needs native PCG with Jacobi on a scalar SPD assembly with stable row identities.");
            if (block->contains("equilibration") && FDM::normalizeToken(optionText(block, "equilibration")) != "none")
                fatalCaseConfig(context + " native PCG cannot use nonsymmetric row equilibration.");
            keys.parameters.push_back({"preconditioner","string",true});
            target.backend = FDM::LinearBackend::Native;
            target.method = FDM::KrylovMethod::PCG;
            target.preconditioner = FDM::LinearPreconditioner::Jacobi;
            target.preconditionerRefreshInterval = 1;
            precisionControl();
            numeric("maxIterations",target.maxIterations);
            numeric("relativeTolerance",target.relativeTolerance);
            numeric("absoluteTolerance",target.absoluteTolerance);
            keys.validate(*block,context);
            FDM::validateLinearSolverConfig(target,context);
            return;
        }
        if (backend != "hypre") {
            fatalCaseConfig(
                std::string("linear solver '") + name
                + "' requires hypre, native PCG or eigen sparse scalar factorization.");
        }
        if (block->contains("refinementSteps") || block->contains("solutionPrecision") || block->contains("schurPartitions"))
            fatalCaseConfig("HYPRE does not accept refinementSteps, schurPartitions or solutionPrecision.");
        const std::string method = FDM::normalizeToken(optionText(block, "solver"));
        if (method == "flexgmres" || method == "fgmres") {
            target.method = FDM::KrylovMethod::FlexGMRES;
        } else if (method == "pcg" || method == "cg") {
            target.method = FDM::KrylovMethod::PCG;
        } else {
            fatalCaseConfig(
                std::string("linear solver '") + name
                + "' supports flexGMRES or PCG.");
        }
        const std::string preconditioner =
            FDM::normalizeToken(optionText(block, "preconditioner"));
        if (preconditioner == "boomeramg") {
            target.preconditioner=FDM::LinearPreconditioner::BoomerAMG;
        } else if (preconditioner == "ilu") {
            target.preconditioner=FDM::LinearPreconditioner::ILU;
        } else if (preconditioner == "kktblockschur") {
            target.preconditioner=FDM::LinearPreconditioner::KKTBlockSchur;
        } else {
            fatalCaseConfig(
                std::string("linear solver '") + name
                + "' preconditioner supports boomerAMG, ILU or kktBlockSchur.");
        }
        const std::string equilibration =
            FDM::normalizeToken(optionText(block, "equilibration"));
        if (!block->contains("equilibration") || equilibration == "none") {
            target.equilibration = FDM::LinearEquilibration::None;
        } else if (equilibration == "rowmax") {
            target.equilibration = FDM::LinearEquilibration::RowMax;
        } else {
            fatalCaseConfig(
                std::string("linear solver '") + name
                + "' equilibration supports none or rowMax.");
        }
        if (block->contains("rebuildInterval") && block->contains("structureRebuildInterval"))
            fatalCaseConfig(context + " declares the structure rebuild interval twice.");
        numeric("maxIterations",target.maxIterations);
        numeric("krylovDimension",target.krylovDimension);
        numeric("structureRebuildInterval",target.structureRebuildInterval);
        numeric("rebuildInterval",target.structureRebuildInterval);
        numeric("preconditionerRefreshInterval",target.preconditionerRefreshInterval);
        if (target.preconditioner==FDM::LinearPreconditioner::ILU &&
            (!block->contains("iluType") || !block->contains("iluLevelOfFill")))
            fatalCaseConfig(context + " with ILU requires explicit iluType and iluLevelOfFill.");
        numeric("iluType",target.iluType);
        numeric("iluLevelOfFill",target.iluLevelOfFill);
        numeric("relativeTolerance",target.relativeTolerance);
        numeric("absoluteTolerance",target.absoluteTolerance);
        numeric("amgCoarsenType",target.amgCoarsenType);
        numeric("amgRelaxType",target.amgRelaxType);
        numeric("amgSweeps",target.amgSweeps);
        numeric("amgMaxLevels",target.amgMaxLevels);
        numeric("amgStrongThreshold",target.amgStrongThreshold);
        numeric("schurDenseLimit",target.schurDenseLimit);
        keys.parameters.push_back({"preconditioner","string",true});
        keys.validate(*block,context);
        FDM::validateLinearSolverConfig(target,context);
    };
    if (sections_.electromagnetics && sections_.electromagnetics->value("enabled",true)) {
        if(!linear || !linear->contains("electricPotential") || !linear->at("electricPotential").is_object())
            fatalCaseConfig("An active current constraint requires algorithm.linearSolvers.electricPotential.");
        parseLinear("electricPotential",sections_.electricLinear.emplace(),true);
        if(sections_.electromagnetics->contains("selfField")) {
            const auto& self=sections_.electromagnetics->at("selfField");
            Model::Schema{{{"enabled","boolean"},{"permeability","number"},{"coupling","string"},{"staggeredSamples","object"}},false}
                .validate(self,"electromagnetics.selfField");
            if(self.value("enabled",true)) {
                if(!linear->contains("magneticVectorPotential") || !linear->at("magneticVectorPotential").is_object())
                    fatalCaseConfig("The three-dimensional self-field needs algorithm.linearSolvers.magneticVectorPotential.");
                parseLinear("magneticVectorPotential",sections_.selfFieldLinear.emplace(),true);
            }
        }
        if(sections_.electromagnetics->contains("heatConduction")) {
            const auto& heat=sections_.electromagnetics->at("heatConduction");
            Model::Schema{{{"enabled","boolean"},{"thermalConductivity","number"}},false}
                .validate(heat,"electromagnetics.heatConduction");
            if(heat.value("enabled",true)) {
                if(!linear->contains("T") || !linear->at("T").is_object())
                    fatalCaseConfig("Steady conductor heat conduction requires algorithm.linearSolvers.T.");
                parseLinear("T",sections_.heatConductionLinear.emplace(),true);
            }
        }
    }
    if (sections_.axialMagnetics && sections_.axialMagnetics->value("enabled",true)) {
        if(!linear || !linear->contains("magneticPotentialZ") || !linear->at("magneticPotentialZ").is_object())
            fatalCaseConfig("Axial magnetostatics requires algorithm.linearSolvers.magneticPotentialZ.");
        parseLinear("magneticPotentialZ",sections_.magneticLinear.emplace(),true);
    }
    parseLinear("pressure", config.linear.pressure,true);
    parseLinear("momentum", config.linear.momentum);
    parseLinear("energy", config.linear.energy);
    config.linear.turbulence = config.linear.energy;
    parseLinear("turbulence", config.linear.turbulence);
    config.relaxation = config.coupling.pressureRelaxation;
    config.velocityRelaxation = config.coupling.momentumRelaxation;
}

} // namespace SF

/// @brief 解析 HOW 预制、完整流程和贡献片段。


namespace SF::Binding {
using P = Model::Parameters;

void registerHow(Factory& factories) {
    factories.add("residualDefinitions",{{{"definitions","array",true}},false},
        [](const Model::ObjectDescriptor& object, Input& input) {
            auto& residualDefinitionsDeclared = input.residualDefinitionsDeclared;
            auto& nativeContribution = input.nativeContribution;
            if(residualDefinitionsDeclared)throw std::runtime_error("Multiple residual definition collections");
            residualDefinitionsDeclared=true;
            nativeContribution.residuals=System::Declarations::residuals(object.parameters,object.source);
        });
    factories.add("executionProgram",{{{"root","any",true},{"residuals","array"},{"placement","array"},{"mode","string"}},false},
        [](const Model::ObjectDescriptor& object, Input& input) {
            auto& authoredExecution = input.authoredExecution;
            auto& defaultExecution = input.defaultExecution;
            if(authoredExecution || defaultExecution)throw std::runtime_error("Multiple native HOW sources.");
            auto parameters=object.parameters;const auto mode=parameters.value("mode",std::string("authored"));parameters.erase("mode");
            auto program=System::Declarations::execution(parameters,input.model.formatVersion,{System::OriginKind::User,object.source});
            if(mode=="authored") {
                for(const auto& r:program.requirements)if(r.priority)
                    throw std::runtime_error(object.source+": placement priority requires contribution mode: "+r.occurrence);
                authoredExecution=std::move(program);
            }
            else if(mode=="contribution") {
                if(program.root.repetitions!=1)
                    throw std::runtime_error(object.source+": contribution places the root children independently. "
                        "The root requires repetitions=1. Place an identified Loop or Sequence inside it to repeat a supported body.");
                if(program.requirements.empty() || program.root.frequency!=System::ExecutionFrequency::Inherit)
                    throw std::runtime_error(object.source+": contribution HOW requires placement and ordinary root");
                for(const auto& node:program.root.children) {
                    const auto identity=node.step.occurrence.empty()?node.id:node.step.occurrence;
                    if(identity.empty() || std::none_of(program.requirements.begin(),program.requirements.end(),[&](const auto& r){return r.occurrence==identity;}))
                        throw std::runtime_error(object.source+": every contributed root node needs an explicit identity and placement: "+identity);
                }
                const auto check=[&](const auto& self,const System::ExecutionScope& node)->void {
                    if(node.kind==System::ExecutionKind::Push || node.kind==System::ExecutionKind::Commit)throw std::runtime_error(object.source+": contribution cannot add physical/state Commit");
                    for(const auto& child:node.children)self(self,child);
                };check(check,program.root);defaultExecution=std::move(program);
            } else throw std::runtime_error(object.source+": HOW mode must be authored or contribution");
        });
    factories.add("algorithmRegistry",{{{"Explicit","object"},{"Projection","object"},{"SIMPLE","object"},
        {"PISO","object"},{"PIMPLE","object"}},false},
        [](const Model::ObjectDescriptor& object, Input& input) {
            auto& composition = input.composition;
            if (!composition.algorithm.empty()) throw std::runtime_error("Multiple HOW algorithm selections.");
            int selected = 0;
            const auto select = [&](const char* name) {
                if (!object.parameters.contains(name)) return;
                if (++selected != 1) throw std::runtime_error(
                    "algorithms.yaml must select exactly one algorithm preset.");
                composition.algorithm = name;
                const auto& parameters = object.parameters.at(name);
                input.algorithmParameters=parameters;
                if (!parameters.is_object()) throw std::runtime_error(
                    std::string("Algorithm '")+name+"' must be a mapping.");

            };
            select("Explicit");
            select("Projection");
            select("SIMPLE");
            select("PISO");
            select("PIMPLE");
            if (selected == 0) throw std::runtime_error(
                "algorithms.yaml must select one registered algorithm preset.");
        });
}

void selectHow(Input& input, const Factory& factories) {
    const auto& m = input.model;
    auto& composition = input.composition;
    if(composition.algorithm.empty() && m.solver.is_object()
            && m.solver.contains("algorithm")) {
        const auto name=m.solver.at("algorithm").get<std::string>();
        Model::ObjectDescriptor choice;
        choice.type="algorithmRegistry";
        choice.source="solvers/algorithm.yaml";
        choice.parameters={{name,m.solver.value(name,P::object())}};
        factories.create(choice,input);
    }
}

void prepareHow(NativeCaseSections& sections, Input& input) {
    auto& composition = input.composition;
    auto controls=sections.algorithm.is_object()?sections.algorithm:P::object();
    const auto& name=composition.algorithm;
    const auto direct=controls.value("algorithm",std::string());
    if (!name.empty() && !direct.empty() && direct!=name)
        throw std::runtime_error("Multiple HOW presets: "+direct+" and "+name);
    if (!name.empty() && controls.contains(name)) {
        const P local=controls.at(name);
        controls.update(local);
    }
    controls.update(input.algorithmParameters);
    composition.predictorEquation=controls.value("predictorEquation",std::string());
    using System::Declarations::iterationCount;
    if(controls.contains("gasTransferStage")) {
        if(name!="Projection")throw std::invalid_argument("gasTransferStage requires the Projection execution plan");
        const auto stage=controls.at("gasTransferStage").get<std::string>();
        if(stage=="predictedMomentum")composition.gasTransferStage=GasTransferStage::PredictedMomentum;
        else if(stage=="projectedVelocity")composition.gasTransferStage=GasTransferStage::ProjectedVelocity;
        else throw std::invalid_argument("Projection.gasTransferStage must be predictedMomentum or projectedVelocity");
    }
    composition.outerCorrectors=iterationCount(controls,"outerCorrectors",1);
    composition.pressureCorrectors=iterationCount(controls,
        controls.contains("correctors")?"correctors":"pressureCorrectors",1);
    composition.nonOrthogonalCorrectors=iterationCount(controls,"nonOrthogonalCorrectors",0,
        System::CouplingPresetRequest::maxNonOrthogonalCorrectors);
    sections.algorithm=std::move(controls);

}

} // namespace SF::Binding
