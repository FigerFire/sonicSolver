/// @file SF_pressureProviderBinding.cpp
/// @brief One-time construction from the selected method and actual resource contract.

#include "solver/algorithm/SF_pressureProviderBinding.h"
#include "core/system/SF_operationIds.h"
#include "solver/system/SF_numericalCompiler.h"

#include <algorithm>
#include <stdexcept>

namespace SF::SolverAlgorithm {

PressureProviderBinding bindPressureProvider(const System::Program& program,FaceFluxExecution* faces) {
    const auto binding=std::find_if(program.runtime.operationBindings.begin(),program.runtime.operationBindings.end(),
        [](const auto& item){return item.operation==System::OpIds::PressurePrepare;});
    if (binding==program.runtime.operationBindings.end() || binding->status!=System::BindingStatus::Resolved)
        throw std::runtime_error("Pressure prepare has no resolved operation binding.");
    PressureProviderBinding result;
    if (const auto* inputs=System::requiredPressureInputs(program)) {
        if(!faces)throw std::runtime_error("Pressure response occurrence has no bound cell instance");
        result.constant=std::make_unique<Pressure::PressureOperators>(*inputs,*faces);
    } else if (binding->provider=="flow.conservative") {
        const auto& inputs=System::NumericalCompiler::requireConservativeInputs(program.numerics);
        if(!inputs.pressureCorrection)
            throw std::runtime_error("Conservative pressure correction has no compiled numerical inputs.");
        result.conservative=std::make_unique<PressureBased::Corrector>(
            program.numerics.boundaryInputs().exteriorBoundary.pressure,*inputs.pressureCorrection,inputs.caloricGamma);
    } else {
        throw std::runtime_error("Pressure operation binding has no supported resource contract: "+binding->operation);
    }
    return result;
}

} // namespace SF::SolverAlgorithm
