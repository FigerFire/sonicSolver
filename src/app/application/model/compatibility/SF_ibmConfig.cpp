/// @file SF_ibmConfig.cpp
/// @brief 读取 IBM 几何、壁面和强制约束参数。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include "private/SF_casePath.h"
#include "app/application/model/SF_configParser.h"
#include "infrastructure/io/case/SF_boundaryInput.h"
#include <algorithm>
#include <cmath>
#include <cctype>
#include <limits>

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

namespace {

struct IBMGeometryToken {
    std::string value;
    bool explicitPath = false;
};

/// @brief 解析 IBM STL 列表并保留“是否带引号”的路径语义。
std::vector<IBMGeometryToken> ibmGeometryTokens(const std::string& text) {
    std::vector<IBMGeometryToken> tokens;
    std::size_t pos = 0;
    auto separator = [](char c) {
        return std::isspace(static_cast<unsigned char>(c))
            || c == '(' || c == ')' || c == '[' || c == ']'
            || c == ',' || c == ';';
    };

    while (pos < text.size()) {
        while (pos < text.size() && separator(text[pos])) ++pos;
        if (pos >= text.size()) break;

        IBMGeometryToken token;
        if (text[pos] == '"' || text[pos] == '\'') {
            token.explicitPath = true;
            const char quote = text[pos++];
            const std::size_t begin = pos;
            while (pos < text.size() && text[pos] != quote) ++pos;
            if (pos >= text.size()) {
                fatalIBMConfig(
                    "IBM geometryFiles contains an unterminated quoted path.");
            }
            token.value = text.substr(begin, pos - begin);
            ++pos;
        } else {
            const std::size_t begin = pos;
            while (pos < text.size() && !separator(text[pos])) ++pos;
            token.value = text.substr(begin, pos - begin);
        }
        if (!token.value.empty()) tokens.push_back(std::move(token));
    }
    return tokens;
}

} // namespace

void CaseAdapter::addIBMGeometryFile(const std::string& fileName,
                            bool explicitPath) {
    std::string clean = stripTokenQuotes(fileName);
    if (clean.empty()) return;

    // geometry 路径是 case-relative 语义，不按历史目录改写；未给出路径即 fail fast。
    if (!explicitPath && !isPlainRelativeFileName(clean)) {
        fatalIBMConfig(
            "IBM geometry entry must be a case-relative path such as "
            "\"mesh/geometry/cylinder.stl\". Got: " + clean);
    }

    const std::string absPath = resolveCaseFile(caseDir_, clean);
    if (!fileExists(absPath)) {
        fatalIBMConfig("IBM geometry file not found: " + absPath);
    }

    if (std::find(ibmGeometryFiles_.begin(), ibmGeometryFiles_.end(), clean)
        == ibmGeometryFiles_.end()) {
        ibmGeometryFiles_.push_back(clean);
    }
}

void CaseAdapter::decodeIBMSection() {
    if (!sections_.hasIbm) return;
    const auto context = sections_.ibmSource.empty() ? "models/IBM.yaml" : sections_.ibmSource;
    const auto* block = &CaseIO::BoundaryInput::ibmBody(sections_.ibm, context);
    std::string value = jsonValueAfterKey(block, "enabled");
    if (value.empty()) value = jsonValueAfterKey(block, "enable");
    caseConfig_.solver.ibm.enabled = value.empty() || valueBoolValue(value, false);
    if (!caseConfig_.solver.ibm.enabled) {
        ibmGeometryFiles_.clear();
        return;
    }

    value = jsonValueAfterKey(block, "type");
    try {
        ibmMethod_ = value.empty()
            ? FDM::IBMMethod::Ghost
            : FDM::parseIBMMethod(valueUnquote(value));
    } catch (const std::exception& error) {
        fatalIBMConfig(error.what());
    }
    const auto wall=valueUnquote(jsonValueAfterKey(block,"wallClosure"));
    if (wall.empty() || wall=="eulerSlip")
        caseConfig_.solver.ibm.wallClosure=FDM::ImmersedWallClosure::EulerSlip;
    else if (wall=="noSlipAdiabatic" || wall=="stationaryNoSlipAdiabatic" || wall=="stationaryNoSlip")
        caseConfig_.solver.ibm.wallClosure=FDM::ImmersedWallClosure::StationaryNoSlip;
    else fatalIBMConfig("Unknown immersed wallClosure: "+wall);
    if (ibmMethod_!=FDM::IBMMethod::Ghost && !wall.empty())
        fatalIBMConfig("wallClosure belongs to Ghost boundary; forcing does not implement this wall closure.");
    auto& ibm = caseConfig_.solver.ibm;
    const auto thermal=block->find("temperature");
    if (wall=="stationaryNoSlip" && thermal==block->end()) {
        // 无温度条件只能绑定独立的 U,p。守恒能量方程在组合时必须取得热定律。
        ibm.wallTemperature.reset();
    } else if (wall=="stationaryNoSlip") {
        if (!thermal->is_object() || !thermal->contains("type"))
            fatalIBMConfig(context+": expected a wall temperature law with an explicit type.");
        const auto& type=thermal->at("type");
        using Law=FDM::WallTemperature::Law;
        if (type=="adiabatic" || type=="zeroGradient") {
            if (thermal->size()!=1) fatalIBMConfig(context+": adiabatic requires only type.");
        } else {
            if (type!="fixedValue" && type!="fixedGradient")
                fatalIBMConfig(context+": unknown wall temperature law.");
            if (thermal->size()!=2 || !thermal->contains("value") || !thermal->at("value").is_number())
                fatalIBMConfig(context+": wall temperature requires one numeric value.");
            const double value=thermal->at("value").get<double>();
            if (!std::isfinite(value) || (type=="fixedValue" && value<=0.))
                fatalIBMConfig(context+": invalid wall temperature or gradient.");
            ibm.wallTemperature=FDM::WallTemperature{type=="fixedValue"?Law::FixedValue:Law::FixedGradient,value};
        }
    } else if (thermal!=block->end()) {
        fatalIBMConfig(context+": temperature requires wallClosure stationaryNoSlip.");
    }
    const auto* nearWall = option(block, "nearWallFlux");
    const auto* nearWallMethod = option(block, "nearWallFluxMethod");
    const auto* reconstruction = option(block, "boundaryReconstruction");
    const auto normalSearch = block->find("normalSearch");
    if (ibmMethod_ == FDM::IBMMethod::Ghost) {
        if (!reconstruction)
            fatalIBMConfig(context + ": IBM.boundaryReconstruction must explicitly select "
                "ConstrainedPolynomial, ViscousCompatibility, SlipReflection or EulerILW.");
        ibm.boundaryReconstruction = CaseIO::BoundaryInput::ghost(*reconstruction, context + "/IBM.boundaryReconstruction");
        if (nearWall) {
            if (*nearWall == "FluidLinear")
                ibm.nearWallFlux = FDM::IBMNearWallFlux::FluidLinear;
            else if (*nearWall == "LowOrder")
                ibm.nearWallFlux = FDM::IBMNearWallFlux::LowOrder;
            else
                fatalIBMConfig(context + ": IBM.nearWallFlux=" + nearWall->dump() + "; supported values are LowOrder and FluidLinear.");
        }
        if (nearWallMethod) {
            if (*nearWallMethod == "LaxFriedrichs")
                ibm.nearWallFluxMethod = FDM::FluxSplitter::LaxFriedrichs;
            else if (*nearWallMethod == "Rusanov")
                ibm.nearWallFluxMethod = FDM::FluxSplitter::Rusanov;
            else if (*nearWallMethod == "Roe")
                ibm.nearWallFluxMethod = FDM::FluxSplitter::Roe;
            else if (*nearWallMethod == "HLLC")
                ibm.nearWallFluxMethod = FDM::FluxSplitter::HLLC;
            else
                fatalIBMConfig(context + ": IBM.nearWallFluxMethod=" + nearWallMethod->dump()
                    + "; supported values are LaxFriedrichs, Rusanov, Roe and HLLC.");
        }
        FDM::validateGhostBoundary(ibm, context);

        if (normalSearch != block->end()) {
            if (ibm.boundaryReconstruction.usesViscousCompatibility())
                fatalIBMConfig(context + ": normalSearch specifies the legacy normal-ray sampler, incompatible with ViscousCompatibility.");
            if (!normalSearch->is_object())
                fatalIBMConfig(context + ": IBM.normalSearch must contain donor search settings.");
            const auto read = [&](const char* key, auto& target) {
                if (normalSearch->contains(key) && !readOption(&*normalSearch, key, target))
                    fatalIBMConfig(context + ": IBM.normalSearch." + key + "=" + normalSearch->at(key).dump());
            };
            read("angle", ibm.normalAngleDegrees);
            read("minLayers", ibm.normalSearchMinLayers);
            read("maxLayers", ibm.normalSearchMaxLayers);
            read("targetCandidates", ibm.normalSearchTargetCandidates);
            read("keepSamples", ibm.normalSearchKeepSamples);
            if (!std::isfinite(ibm.normalAngleDegrees) || ibm.normalAngleDegrees < 0 || ibm.normalAngleDegrees > 90)
                fatalIBMConfig(context + ": IBM.normalSearch.angle must be in [0,90].");
            if (ibm.normalSearchMinLayers < 1 || (ibm.normalSearchMaxLayers > 0
                && ibm.normalSearchMaxLayers < ibm.normalSearchMinLayers))
                fatalIBMConfig(context + ": IBM.normalSearch requires minLayers >= 1 and maxLayers >= minLayers or <= 0 for auto.");
            if (ibm.normalSearchKeepSamples < 1 || ibm.normalSearchTargetCandidates < ibm.normalSearchKeepSamples)
                fatalIBMConfig(context + ": IBM.normalSearch requires 1 <= keepSamples <= targetCandidates.");
        }
    } else if (nearWall || nearWallMethod || reconstruction || normalSearch != block->end()) {
        fatalIBMConfig(context + ": IBM near-wall flux, boundaryReconstruction and normalSearch belong to Ghost.");
    }
    if (block->contains("rotationRPMY"))
        fatalIBMConfig("Use IBM.kinematics.rotation with axis and rpm");
    if (block->contains("kinematics")) {
        const auto& k=block->at("kinematics");
        auto& choice=ibm.boundaryReconstruction;
        if (wall!="noSlipAdiabatic" || choice.method!=FDM::GhostReconstruction::Method::ConstrainedPolynomial ||
            k.at("rigidBodyMotion")!="prescribed" || k.at("deformation")!="none")
            fatalIBMConfig("Only prescribed rigid motion without deformation on quadratic noSlipAdiabatic is supported");
        auto vector=[](const P& a) {
            if (!a.is_array() || a.size()!=3) fatalIBMConfig("Expected three motion components");
            Math::Vector3 v;
            for(int i=0;i<3;++i) {
                if(!a.at(i).is_number()) fatalIBMConfig("Expected numeric motion component");
                v[i]=a.at(i).get<double>();
            }
            if (!std::isfinite(Math::norm(v))) fatalIBMConfig("Invalid motion vector");
            return v;
        };
        auto& motion=choice.motion;
        const auto& law=k.at("prescribed");
        motion.origin=vector(law.at("origin"));
        if(law.contains("translation")) {
            const auto& t=law.at("translation");
            if(t.at("type")!="constantVelocity") fatalIBMConfig("Expected constantVelocity");
            motion.translation=vector(t.at("velocity"));
        }
        if(law.contains("rotation")) {
            const auto& r=law.at("rotation");
            if(r.at("type")!="constantRPM" || !r.at("rpm").is_number()) fatalIBMConfig("Expected constantRPM and numeric rpm");
            const auto axis=vector(r.at("axis"));
            if(!(Math::norm(axis)>0.)) fatalIBMConfig("Zero rotation axis");
            motion.axis=axis/Math::norm(axis);
            motion.rate=r.at("rpm").get<double>()*(std::acos(-1.)/30.);
        }
        const auto update=k.value("geometryUpdate",std::string("stage"));
        if(update!="stage" && update!="step") fatalIBMConfig("geometryUpdate must be stage or step");
        choice.stepGeometry=update=="step";
        choice.motionCFL=k.value("motionCFL",0.5);
        if(!std::isfinite(motion.rate) || !(choice.motionCFL>0. && choice.motionCFL<=1.) ||
           (!law.contains("rotation") && !law.contains("translation")))
            fatalIBMConfig("Require prescribed law, finite rpm and 0 < motionCFL <= 1");
    }
    if (option(block,"forcing")) fatalIBMConfig("Ghost does not accept a forcing block.");
    value = jsonValueAfterKey(block, "geometry");
    if (value.empty()) value = jsonValueAfterKey(block, "geometryFiles");
    if (value.empty()) value = jsonValueAfterKey(block, "sheet");
    for (const IBMGeometryToken& file : ibmGeometryTokens(value)) {
        addIBMGeometryFile(file.value, file.explicitPath);
    }

    const P* boundary = jsonBlockAfterKey(block, "boundary");
    value = jsonValueAfterKey(boundary, "geometry");
    if (value.empty()) value = jsonValueAfterKey(boundary, "geometryFiles");
    if (value.empty()) value = jsonValueAfterKey(boundary, "sheet");
    for (const IBMGeometryToken& file : ibmGeometryTokens(value)) {
        addIBMGeometryFile(file.value, file.explicitPath);
    }
    if (ibmGeometryFiles_.empty()) {
        fatalIBMConfig(
            "models/IBM.yaml has enabled=true but no geometryFiles.");
    }
}

} // namespace SF
