/// @file SF_thermalConfig.cpp
/// @brief 读取独立温度输运设置。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include "app/application/model/SF_bindingParts.h"
#include <algorithm>
#include <cmath>

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

namespace {
bool readTemperatureOptions(const P* block, Physics::Multiphase::TemperatureOptions& temperature) {
    const bool explicitEnabled = readOption(block, {"enabled", "enable", "solve",
                                                    "solveTemperature", "solveEnergy"},
                                            temperature.enabled);
    readOption(block, {"fieldName", "name"}, temperature.fieldName);
    readOption(block, {"defaultValue", "defaultTemperature", "T0"}, temperature.defaultValue);
    readOption(block, {"transport", "transportEnabled", "convection", "convectionEnabled"},
               temperature.transportEnabled);
    readOption(block, {"diffusion", "diffusionEnabled", "conduction", "heatConduction"},
               temperature.diffusionEnabled);
    if (readOption(block, {"diffusivity", "thermalDiffusivity", "alpha", "DT", "D"}, temperature.diffusivity))
        temperature.diffusionEnabled = temperature.diffusivity > 0.0;
    readOption(block, "bounded", temperature.bounded);
    readOption(block, {"boundMode", "boundsMode"}, temperature.boundMode);
    readOption(block, {"lowerBound", "min"}, temperature.lowerBound);
    readOption(block, {"upperBound", "max"}, temperature.upperBound);
    const auto bounds = valueNumbers(optionToken(block, "bounds"));
    if (bounds.size() >= 2) {
        temperature.lowerBound = bounds[0];
        temperature.upperBound = bounds[1];
    }
    return explicitEnabled || temperature.diffusionEnabled;
}
} // namespace

void CaseAdapter::decodeThermoDynamicsSection() {
    if (!sections_.hasThermoDynamics && !sections_.thermal) return;
    namespace MP = Physics::Multiphase;
    MP::TemperatureOptions temperature;
    if (sections_.thermal) {
        const auto* body = &*sections_.thermal;
        const auto* group = optionBlock(body, "multiPhase");
        if (!group) group = body;
        readTemperatureOptions(group, temperature);
        const auto* nested = optionBlock(body, "temperature");
        if (!nested) nested = optionBlock(group, "temperature");
        if (nested) readTemperatureOptions(nested, temperature);
    }
    bool active = sections_.thermal.has_value();
    if (sections_.hasThermoDynamics) {
        const auto* body = &sections_.thermoDynamics;
        const auto* group = optionBlock(body, "temperature");
        if (!group) group = optionBlock(body, "thermal");
        if (!group) group = optionBlock(body, "thermophysical");
        if (readTemperatureOptions(group ? group : body, temperature))
            active = active || temperature.enabled;
    }
    if (!active) return;

    // 独立热输运当前仍借用 thermal 配置槽位承载参数。
    multiPhaseConfig_.enabled = true;
    multiPhaseConfig_.type = "thermal";
    multiPhaseConfig_.temperature = std::move(temperature);
    MP::validateMultiPhaseConfig(multiPhaseConfig_, "temperature transport");
    multiPhaseLoaded_ = true;
}

} // namespace SF

namespace SF::Binding {
using P = Model::Parameters;

// Native coefficients are mandatory; only historical input normalization uses defaults.
ThermophysicalContract parseThermophysical(const Model::ObjectDescriptor& object) {
    const auto& input=object.parameters;
    const std::string source=object.source.empty()?object.category+"/"+object.name:object.source;
    Model::Schema{{{"enabled","boolean"},{"thermoDynamics","object",true},{"properties","object",true}},false}.validate(input,source);
    const auto& selection=input.at("thermoDynamics");
    if (selection.contains("energy")) throw std::runtime_error(source+": energy is WHAT; select it in equations registry.");
    Model::Schema{{{"equationOfState","string",true},{"thermo","string"},{"transport","string"}},false}.validate(selection,source+"/thermoDynamics");
    ThermophysicalContract t;t.native=true;t.source=source;
    t.selection.equationOfState=selection.at("equationOfState").get<std::string>();
    t.selection.thermo=selection.value("thermo",std::string());
    t.selection.transport=selection.value("transport",std::string());
    const auto& props=input.at("properties");
    Model::Schema{{{"equationOfState","object",true},{"thermo","object"},{"transport","object"}},false}.validate(props,source+"/properties");
    const auto number=[&](const P& p,const std::string& name,const std::string& group) {
        const auto* entry = IOPrivate::option(&p, name.c_str());
        double v = 0;
        if (!entry || !entry->is_number() || !IOPrivate::readFieldValue(*entry, v))
            throw std::runtime_error(source+": missing required numeric properties."+group+"."+name);
        if(!std::isfinite(v))throw std::runtime_error(source+": nonfinite properties."+group+"."+name);
        t.provenance[name]=source+"/properties."+group+"."+name;
        return v;
    };
    const auto& eos=props.at("equationOfState");
    if(t.selection.equationOfState=="perfectGas") {
        Model::Schema{{{"gamma","number",true},{"R","number",true}},false}.validate(eos,source+"/properties.equationOfState");
        t.gamma=number(eos,"gamma","equationOfState");t.gasConstant=number(eos,"R","equationOfState");
    } else if(t.selection.equationOfState=="rhoConst") {
        Model::Schema{{{"rho","number",true}},false}.validate(eos,source+"/properties.equationOfState");
        t.selection.constantDensity=number(eos,"rho","equationOfState");
    } else throw std::runtime_error(source+": unknown equationOfState '"+t.selection.equationOfState+"'.");
    if(!t.selection.transport.empty()) {
        if(!props.contains("transport"))throw std::runtime_error(source+": missing required properties.transport (mu/Pr).");
        const auto& tr=props.at("transport");
        if(t.selection.transport=="sutherland") {
            Model::Schema{{{"As","number",true},{"Ts","number",true},{"Pr","number",true}},false}
                .validate(tr,source+"/properties.transport");
            t.sutherland=SutherlandLaw{number(tr,"As","transport"),number(tr,"Ts","transport")};
            // Existing scalar configuration slots hold the 300 K reference only.
            t.dynamicViscosity=t.sutherland->viscosity(300.);
        } else {
            Model::Schema{{{"mu","number",true},{"Pr","number",true}},false}.validate(tr,source+"/properties.transport");
            t.dynamicViscosity=number(tr,"mu","transport");
        }
        t.prandtl=number(tr,"Pr","transport");
    } else if(props.contains("transport"))throw std::runtime_error(source+": properties.transport has no selected transport model.");
    t.validate();
    if(props.contains("thermo")) {
        const auto& caloric=props.at("thermo");
        Model::Schema{{{"cp","number"},{"cv","number"}},false}.validate(caloric,source+"/properties.thermo");
        if(t.selection.equationOfState!="perfectGas"||t.selection.thermo!="hConst")
            throw std::runtime_error(source+": explicit cp/cv validation requires perfectGas+hConst.");
        for(const auto* name:{"cp","cv"})if(caloric.contains(name)) {
            const double v=number(caloric,name,"thermo");const double expected=std::string(name)=="cp"?t.cp():t.cv();
            if(v<=0.||std::abs(v-expected)>1.e-12*std::max(1.,std::abs(expected)))
                throw std::runtime_error(source+": inconsistent cp/cv with gamma/R; cp-cv=R and gamma=cp/cv are required.");
        }
    }
    return t;
}

void applyThermophysical(CaseConfig& config, std::optional<ThermophysicalContract> thermophysical, const P& numerics) {
    if(thermophysical) {
        if(thermophysical->native && numerics.contains("transport")) {
            const auto& legacy=numerics.at("transport");
            if(thermophysical->sutherland && legacy.contains("mu"))
                throw std::invalid_argument("Sutherland cannot also prescribe a constant numerics.transport.mu");
            for(const auto* name:{"mu","Pr"})if(legacy.contains(name)) {
                const double v=legacy.at(name).get<double>();
                const double expected=std::string(name)=="mu"?thermophysical->dynamicViscosity:thermophysical->prandtl;
                if(!std::isfinite(v)||v!=expected)throw std::runtime_error("Native/legacy thermophysical parameter conflict: "+std::string(name));
                thermophysical->provenance[name]+="; equal legacy numerics.transport."+std::string(name);
            }
        }
        auto& n=config.solver.numerics;
        if(thermophysical->selection.equationOfState=="perfectGas") {
            n.idealGasGamma=thermophysical->gamma;n.idealGasConstant=thermophysical->gasConstant;
        }
        n.dynamicViscosity=thermophysical->dynamicViscosity;n.prandtl=thermophysical->prandtl;
        config.solver.boundaries.thermalDynamicViscosity=n.dynamicViscosity;
        config.solver.boundaries.thermalPrandtl=n.prandtl;
        config.solver.turbulence.laminarDynamicViscosity=n.dynamicViscosity;
        const bool selectedDiffusion=n.recipes.diffusion.has_value()
            || (numerics.contains("diffusion") && numerics.at("diffusion").contains("default"));
        // Native operator selection drives the old enable projection; transport
        // coefficients no longer have to masquerade as numerical configuration.
        const bool legacyDiffusionDisabled=numerics.contains("transport")
            && numerics.at("transport").contains("enable")
            && !numerics.at("transport").at("enable").get<bool>();
        if (thermophysical->native && selectedDiffusion && !legacyDiffusionDisabled) n.viscousEnabled=true;
        if (legacyDiffusionDisabled)
            thermophysical->provenance["diffusion activation"]="legacy numerics.transport.enable=false; declared scheme remains inactive";
        if (thermophysical->native && n.viscousEnabled) {
            if (thermophysical->selection.transport.empty())
                throw std::runtime_error(thermophysical->source+": diffusion requires a selected transport provider.");
            if (thermophysical->selection.equationOfState=="perfectGas" && thermophysical->dynamicViscosity==0.)
                throw std::runtime_error(thermophysical->source+": current viscous heat-flux provider requires positive conductivity; mu=0 with diffusion is unsupported.");
        }
        config.solver.thermophysical=std::make_shared<const ThermophysicalContract>(*thermophysical);
        config.solver.boundaries.thermophysical=config.solver.thermophysical;
        config.solver.validateThermophysicalProjection();
    }
}

} // namespace SF::Binding
