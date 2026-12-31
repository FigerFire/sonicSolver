/// @file SF_turbulenceConfig.cpp
/// @brief 解读湍流模型选择与闭合参数。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include "app/application/model/SF_configParser.h"
#include "private/SF_casePath.h"

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

void CaseAdapter::decodeTurbulenceSection() {
    if (!sections_.hasTurbulence) return;
    const std::string context = "models/turbulence.yaml";
    const P* text = &sections_.turbulence;
    FDM::TurbulenceConfig& turbulence = caseConfig_.solver.turbulence;

    std::string value;
    turbulence.enabled = modelEnabled(text);
    if (!turbulence.enabled) {
        turbulence.family = FDM::TurbulenceFamily::DNS;
        turbulence.model = FDM::TurbulenceModelKind::DNS;
        return;
    }

    value = jsonValueAfterKey(text, "simulationType");
    if (value.empty()) value = jsonValueAfterKey(text, "type");
    if (value.empty()) {
        fatalCaseConfig(
            "models/turbulence.yaml has enabled=true but no "
            "simulationType/type. Use RAS, LES, or DNS.");
    }
    std::string family;
    std::string familyText;
    if (!value.empty()) {
        familyText = valueUnquote(value);
        family = upperToken(familyText);
        if (family == "LAMINAR" || family == "DNS") {
            turbulence.enabled = false;
            turbulence.family = FDM::TurbulenceFamily::DNS;
            turbulence.model = FDM::TurbulenceModelKind::DNS;
            return;
        }
        if (family != "RAS" && family != "LES") {
            fatalCaseConfig(
                "models/turbulence.yaml simulationType must be "
                "RAS, LES, or DNS; received '" + familyText + "'.");
        }
        turbulence.family = FDM::parseTurbulenceFamily(familyText);
    }

    const P* modelBlock = jsonBlockAfterKey(text,family);
    if (!modelBlock) {
        fatalCaseConfig(
            "models/turbulence.yaml selects "+familyText
            +" but has no matching "+family+" model block.");
    }
    if (modelBlock) {
        value = jsonValueAfterKey(modelBlock, "model");
        if (value.empty()) value = jsonValueAfterKey(modelBlock, "type");
        if (value.empty()) {
            fatalCaseConfig(
                "models/turbulence.yaml RAS/LES block must provide "
                "model/type.");
        }
        turbulence.model =
            FDM::parseTurbulenceModelKind(valueUnquote(value));

        auto setCoeff = [&](const char* key, double& target) {
            readLegacy(modelBlock, key, target);
        };
        FDM::TurbulenceCoefficients& coefficients = turbulence.coefficients;
        setCoeff("Cmu", coefficients.cMu);
        setCoeff("cMu", coefficients.cMu);
        setCoeff("C1", coefficients.c1);
        setCoeff("c1", coefficients.c1);
        setCoeff("C2", coefficients.c2);
        setCoeff("c2", coefficients.c2);
        setCoeff("sigmaK", coefficients.sigmaK);
        setCoeff("sigmaEpsilon", coefficients.sigmaEpsilon);
        setCoeff("betaStar", coefficients.betaStar);
        setCoeff("beta1", coefficients.beta1);
        setCoeff("gamma1", coefficients.gamma1);
        setCoeff("a1", coefficients.a1);
        setCoeff("sigmaOmega1", coefficients.sigmaOmega1);
        setCoeff("cSmagorinsky", coefficients.cSmagorinsky);
        setCoeff("filterScale", coefficients.filterScale);
        setCoeff("kFloor", coefficients.kFloor);
        setCoeff("epsilonFloor", coefficients.epsilonFloor);
        setCoeff("omegaFloor", coefficients.omegaFloor);
    }
    turbulence.phaseNames =
        valueWordList(jsonValueAfterKey(text, "phases"));
    turbulence.wallPatches =
        valueWordList(jsonValueAfterKey(text, "walls"));
    turbulence.closureDensity=valueUnquote(jsonValueAfterKey(text,"closureDensity"));
    turbulence.closureVelocity=valueUnquote(jsonValueAfterKey(text,"closureVelocity"));
    if(turbulence.closureDensity.empty()!=turbulence.closureVelocity.empty())throw std::runtime_error("SST closureDensity/closureVelocity must be selected together");
    value=jsonValueAfterKey(text,"transportMethod");
    if(!value.empty()) {
        const auto method=valueUnquote(value);
        if(method!="stageConservative" && method!="legacyOnceStep" && method!="fixedVolume")throw std::runtime_error("Unknown turbulence transportMethod: "+method);
        turbulence.stageConservativeTransport=method=="stageConservative";
        turbulence.fixedVolumeTransport=method=="fixedVolume";
        turbulence.sharedVolumeFlux=valueUnquote(jsonValueAfterKey(text,"sharedVolumeFlux"));
    }
    if(sections_.turbulence.contains("momentumStress")) {
        const auto& target=sections_.turbulence.at("momentumStress");
        Model::Schema{{{"equation","string",true},{"occurrence","string",true}},false}.validate(target,"turbulence/momentumStress");
        turbulence.stressEquation=target.at("equation").get<std::string>();
        turbulence.stressOccurrence=target.at("occurrence").get<std::string>();
        if(turbulence.stressEquation.empty() || turbulence.stressOccurrence.empty())
            throw std::runtime_error("turbulence/momentumStress requires nonempty equation and occurrence");
    }
    turbulence.viscosityOutput=sections_.turbulence.value("viscosityOutput",std::string{});
    turbulence.viscosityEquation=sections_.turbulence.value("viscosityEquation",std::string{});
    for(const auto key:{"viscosityOutput","viscosityEquation"})
        if(sections_.turbulence.contains(key) && sections_.turbulence.at(key).get<std::string>().empty())
            throw std::runtime_error(std::string("turbulence/")+key+" requires a nonempty reference");
    value = jsonValueAfterKey(text, "turbulentPrandtl");
    if (!value.empty()) {
        turbulence.turbulentPrandtl =
            valueDoubleValue(value, turbulence.turbulentPrandtl);
    }
    value = jsonValueAfterKey(text, "coupleMomentum");
    if (!value.empty()) {
        turbulence.coupleMomentum =
            valueBoolValue(value, turbulence.coupleMomentum);
    }
    value = jsonValueAfterKey(text, "coupleEnergy");
    if (!value.empty()) {
        turbulence.coupleEnergy =
            valueBoolValue(value, turbulence.coupleEnergy.value_or(true));
    }
}

} // namespace SF
