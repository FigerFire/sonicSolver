/// @file SF_howConfig.cpp
/// @brief 读取 HOW 预制所消费的压力迭代和线性求解参数。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include "private/SF_casePath.h"
#include "app/application/model/SF_configParser.h"
#include "app/application/model/SF_bindingParts.h"
#include "solver/system/SF_declarations.h"
#include <algorithm>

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
    auto parseLinear = [&](const char* name, FDM::LinearSolverConfig& target) {
        const P* block = optionBlock(linear, name);
        if (!block) return;
        if (FDM::normalizeToken(optionText(block, "backend")) != "hypre") {
            fatalCaseConfig(
                std::string("linear solver '") + name
                + "' requires backend hypre.");
        }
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
        if (equilibration.empty() || equilibration == "none") {
            target.equilibration = FDM::LinearEquilibration::None;
        } else if (equilibration == "rowmax") {
            target.equilibration = FDM::LinearEquilibration::RowMax;
        } else {
            fatalCaseConfig(
                std::string("linear solver '") + name
                + "' equilibration supports none or rowMax.");
        }
        readOption(block, "maxIterations", target.maxIterations);
        readOption(block, "krylovDimension", target.krylovDimension);
        readOption(block, "structureRebuildInterval",
                 target.structureRebuildInterval);
        readOption(block, "rebuildInterval", target.structureRebuildInterval);
        readOption(block, "preconditionerRefreshInterval",
                 target.preconditionerRefreshInterval);
        if(target.preconditioner==FDM::LinearPreconditioner::ILU) {
            if (!readOption(block, "iluType", target.iluType)
                    || !readOption(block, "iluLevelOfFill", target.iluLevelOfFill))
                fatalCaseConfig(std::string("linear solver '") + name
                                + "' with ILU requires explicit iluType and iluLevelOfFill.");
        }
        readOption(block, "relativeTolerance", target.relativeTolerance);
        readOption(block, "absoluteTolerance", target.absoluteTolerance);
        readOption(block, "amgCoarsenType",target.amgCoarsenType);
        readOption(block, "amgRelaxType",target.amgRelaxType);
        readOption(block, "amgSweeps",target.amgSweeps);
        readOption(block, "amgMaxLevels",target.amgMaxLevels);
        readOption(block, "amgStrongThreshold",target.amgStrongThreshold);
        readOption(block, "schurDenseLimit",target.schurDenseLimit);
    };
    parseLinear("pressure", config.linear.pressure);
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
    factories.add("algorithmRegistry",{{{"Explicit","object"},{"SIMPLE","object"},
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
    composition.outerCorrectors=controls.value("outerCorrectors",1);
    composition.pressureCorrectors=controls.value("correctors",controls.value("pressureCorrectors",1));
    composition.nonOrthogonalCorrectors=controls.value("nonOrthogonalCorrectors",0);
    sections.algorithm=std::move(controls);

}

} // namespace SF::Binding
