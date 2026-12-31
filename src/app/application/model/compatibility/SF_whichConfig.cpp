/// @file SF_whichConfig.cpp
/// @brief 将已登记的时间 recipe、算子与线性控制译为数值配置。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include "app/application/model/SF_configParser.h"
#include "app/application/model/SF_bindingParts.h"
#include "infrastructure/io/case/SF_boundaryInput.h"

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

void CaseAdapter::decodeNumericsSection() {
    const auto* input = &sections_.numerics;
    const auto* boundary = option(input, "boundaryReconstruction");
    const auto source = (sections_.numericsSource.empty() ? "solvers/numerics.yaml" : sections_.numericsSource)
        + std::string("/boundaryReconstruction");
    caseConfig_.solver.boundaries.reconstruction = CaseIO::BoundaryInput::exterior(boundary, source);
    caseConfig_.solver.boundaries.patchReconstruction = CaseIO::BoundaryInput::exteriorPatches(boundary, source);
    if (boundary) caseConfig_.solver.boundaries.reconstructionOrigin = source;
    auto& numerics = caseConfig_.solver.numerics;
    if (const auto* selection=option(input,"smoothFlux")) {
        Model::Schema{{{"method","string",true}},false}.validate(*selection,"numerics/smoothFlux");
        if (optionText(selection,"method")!="central6")
            throw std::invalid_argument("numerics/smoothFlux/method must be central6.");
        numerics.smoothFlux=FDM::SmoothFlux::Central6;
    }
    if (const auto* selection=option(input,"positivity")) {
        Model::Schema{{{"method","string",true},{"reserve","number",false}},false}
            .validate(*selection,"numerics/positivity");
        if (optionText(selection,"method")!="convexFlux")
            throw std::invalid_argument("numerics/positivity/method must be convexFlux.");
        FDM::ConvexFluxLimiting limiting;
        if (selection->contains("reserve") && !readOption(selection,"reserve",limiting.reserve))
            throw std::invalid_argument("numerics/positivity/reserve must be a dimensionless number.");
        numerics.positivity=limiting;
    }
    const auto time = optionText(optionBlock(input, "time"), "default");
    if (!time.empty()) {
        numerics.timeRecipe = FDM::resolveTimeRecipe(time);
        numerics.timeRecipeDeclared = true;
    }

    if (const auto* terms = optionBlock(input, "terms")) {
        // 显式 WHICH 选择中缺失的离散项保留为未绑定。
        numerics.termRecipesDeclared = true;
        numerics.recipes.convection.reset();
        numerics.recipes.diffusion.reset();
        const auto convection = optionText(terms, "convection");
        if (!convection.empty()) {
            numerics.recipes.convection = FDM::resolveConvectionTermRecipe(convection);
            const auto& recipe = *numerics.recipes.convection;
            numerics.convection = recipe.convection();
            numerics.reconstruction = recipe.reconstruction();
            numerics.flux = recipe.flux();
            if (recipe.id() == FDM::TermRecipeId::PrimitiveUpwind1)
                numerics.formulation = FDM::EquationFormulation::PrimitiveDifferential;
        }
        const auto diffusion = optionText(terms, "diffusion");
        if (!diffusion.empty()) {
            numerics.recipes.diffusion = FDM::resolveDiffusionTermRecipe(diffusion);
            numerics.viscous = numerics.recipes.diffusion->diffusion();
        }
    }

    // 仍在用的分项 WHICH 输入在本层解析为相同的数值配置。
    if (const auto* convection = optionBlock(input, "convection")) {
        const auto method = optionText(convection, "method");
        if (convection->contains("method") && method!="FDWENO" && method!="StateWENO")
            throw std::runtime_error("numerics.convection.method must be FDWENO or StateWENO.");
        if (method=="FDWENO") {
            if (convection->contains("flux") || optionText(convection,"default")!="WENO5"
                || optionText(convection,"reconstruction")!="characteristic"
                || !convection->contains("fluxSplit"))
                throw std::runtime_error("FDWENO requires WENO5, characteristic reconstruction and fluxSplit; flux is for StateWENO.");
            const auto splitName=optionText(convection,"fluxSplit");
            if (splitName.empty())
                throw std::runtime_error("FDWENO fluxSplit must name LaxFriedrichs or StegerWarming.");
            auto speed=FDM::WaveSpeed::None;
            if (convection->contains("waveSpeed")) {
                if (const auto value=optionText(convection,"waveSpeed"); value=="stencilMax")
                    speed=FDM::WaveSpeed::StencilMax;
                else if (value=="characteristicStencilMax")
                    speed=FDM::WaveSpeed::CharacteristicStencilMax;
                else throw std::runtime_error("FDWENO waveSpeed must be stencilMax or characteristicStencilMax.");
            }
            numerics.recipes.convection=FDM::fdWeno5Recipe(FDM::parseFluxSplitter(splitName),speed);
            numerics.flux=numerics.recipes.convection->flux();
        } else if (convection->contains("fluxSplit") || convection->contains("waveSpeed")) {
            throw std::runtime_error("fluxSplit and waveSpeed require numerics.convection.method: FDWENO.");
        }
        if (const auto value = optionText(convection, "default"); !value.empty())
            numerics.convection = FDM::parseConvectionScheme(value);
        if (const auto value = optionText(convection, "formulation"); !value.empty())
            numerics.formulation = FDM::parseEquationFormulation(value);
        if (const auto value = optionText(convection, "reconstruction"); !value.empty())
            numerics.reconstruction = FDM::parseReconstructionVariable(value);
        if (const auto value = optionText(convection, "flux"); !value.empty())
            numerics.flux = FDM::parseFluxSplitter(value);
        if (const auto value = optionText(convection, "interfaceFlux"); !value.empty())
            numerics.interfaceFlux = FDM::parseInterfaceFluxPolicy(value);
    }
    if (const auto diffusion = optionText(optionBlock(input, "diffusion"), "default"); !diffusion.empty())
        numerics.viscous = FDM::parseViscousScheme(diffusion);

    if (const auto* transport = optionBlock(input, "transport")) {
        if (const auto type = optionText(transport, "type"); !type.empty())
            numerics.viscous = FDM::parseViscousScheme(type);
        readOption(transport, "enable", numerics.viscousEnabled);
        readOption(transport, "mu", numerics.dynamicViscosity);
        readOption(transport, "Pr", numerics.prandtl);
    }
}

} // namespace SF

/// @brief 读取 WHICH 绑定与数值分组规则。


namespace SF::Binding {
using P = Model::Parameters;

void registerWhich(Factory& factories) {
    factories.add("providerBindings",{{{"bindings","array",true}},false},
        [](const Model::ObjectDescriptor& object, Input& input) {
            auto& numericalBindingsDeclared = input.numericalBindingsDeclared;
            auto& authoredNumerics = input.authoredNumerics;
            if (numericalBindingsDeclared) throw std::runtime_error("Multiple authored WHICH binding collections.");
            numericalBindingsDeclared=true;
            authoredNumerics=System::Declarations::numerics(object.parameters,
                {System::OriginKind::User,object.source});
        });
}

void prepareNumerics(NativeCaseSections& sections, const P& numerics) {
    const bool hasTermRecipes=numerics.contains("terms");
    if(hasTermRecipes&&(numerics.contains("convection")||numerics.contains("diffusion")))
        throw std::runtime_error("numerics.yaml cannot mix terms with legacy convection/diffusion selection");
    for(auto it=numerics.begin();it!=numerics.end();++it) {
        const bool known=it.key()=="time"||it.key()=="convection"
            ||it.key()=="diffusion"||it.key()=="sources"
            ||it.key()=="transport"||it.key()=="positivity"||it.key()=="smoothFlux"
            ||it.key()=="terms"||it.key()=="particles"||it.key()=="electric"||it.key()=="interface"||it.key()=="boundaryReconstruction";
        if(it.key()=="ILW"||it.key()=="ilw"||it.key()=="ilwOrder")
            CaseIO::BoundaryInput::rejectOldExterior("solvers/numerics.yaml/"+it.key());
        if(it.key()=="pressureCorrection")
            throw std::runtime_error("Move pressure correction parameters from numerics into the selected HOW algorithm.");
        if(!known)throw std::runtime_error("numerics.yaml: unknown operator group "+it.key());
        if(it.key()=="time" || it.key()=="sources")
            Model::Schema{{{"default","string",true}},false}.validate(it.value(),"numerics/"+it.key());
        if(it.key()=="terms") {
            if(!it.value().is_object())throw std::runtime_error("numerics.yaml: terms must be a mapping");
            for(auto term=it.value().begin();term!=it.value().end();++term)
                if(term.key()!="convection"&&term.key()!="diffusion")
                    throw std::runtime_error("numerics.yaml: unknown term recipe role "+term.key());
        }
    }
    sections.numerics=numerics;
}

} // namespace SF::Binding
