#pragma once

/// @file
/// @brief 一次 application 绑定所需的四轴输入。模型完成解码后才解析 WHAT。
#include "compatibility/SF_compatibility.h"
#include "solver/system/SF_declarations.h"

#include <set>

namespace SF::Binding {

struct Input {
    const Model::Description& model;
    EquationCompositionConfig composition;
    System::SystemContribution nativeContribution;
    System::FormulaSymbols symbols;
    std::set<std::string> mathematicalSymbols;
    std::set<std::string> modelSymbols, modelFields;
    // 借用本次 build 的原始 WHAT 对象，待模型签名就绪后解析公式。
    const Model::ObjectDescriptor* what = nullptr;
    std::optional<System::ExecutionProgram> authoredExecution, defaultExecution;
    std::vector<System::NumericalBinding> authoredNumerics;
    Model::Parameters algorithmParameters = Model::Parameters::object();
    bool numericalBindingsDeclared = false;
    bool residualDefinitionsDeclared = false;
    std::string equationSource;
};

using Factory = Model::FactoryRegistry<Input>;

/// @brief 核验两相材料、边界和算法所需输入；保留独立的线性后端配置。
void bindImmiscible(CaseConfig&,const NativeCaseSections&);
void registerState(Factory& factories);
void registerWhat(Factory& factories);
void registerHow(Factory& factories);
void registerWhich(Factory& factories);
void applyWhatDefaults(Input& input, const Factory& factories);
void parseMathematics(Input& input);
void collectFieldSignatures(Input& input);
void collectModelSignatures(Input& input, const CaseConfig& config);
void bindState(Input& input, const CaseConfig& config);
void prepareNumerics(NativeCaseSections& sections, const Model::Parameters& numerics);
void selectHow(Input& input, const Factory& factories);
void prepareHow(NativeCaseSections& sections, Input& input);
void loadCaseSettings(NativeCaseSections& sections, const Model::Description& input);
ThermophysicalContract parseThermophysical(const Model::ObjectDescriptor& object);
void applyThermophysical(CaseConfig& config, std::optional<ThermophysicalContract> thermophysical,
                        const Model::Parameters& numerics);

} // namespace SF::Binding
