/// @file SF_fieldConfig.cpp
/// @brief 在需要初值与边界时，将字段数据交给实际消费者。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include "private/SF_casePath.h"
#include <cmath>
#include <type_traits>
#include <set>
#include "infrastructure/io/mesh/SF_sfmMesh.h"

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

namespace {
template<class T>
void decodeField(const Model::FieldDescriptor& field,
                 std::vector<BCSetting<T>>& initial,
                 std::vector<BCSetting<T>>& boundaries, T* uniform) {
    constexpr bool vector = std::is_same_v<T, Vector3>;
    std::vector<BCSetting<T>> ic;
    std::vector<BCSetting<T>> bc;
    T value{};
    if (readFieldValue(field.initial, value)) {
        if (uniform) *uniform = value;
        ic.push_back({"all", FIXED_VALUE, value});
    }
    for (const auto& [name, block] : jsonChildBlocks(&field.sets)) {
        T regionValue{};
        readOption(block, "value", regionValue);
        ic.push_back({name, valueBCTypeValue(optionText(block, "type"), FIXED_VALUE), regionValue});
    }
    for (const auto& [name, block] : jsonChildBlocks(&field.boundaries)) {
        T patchValue{};
        const bool hasValue = readOption(block, "value", patchValue);
        const auto type = optionText(block, "type");
        if constexpr (vector) {
            const auto wall = valueLower(type);
            if (wall == "noslip" || wall == "noslipwall" || wall == "slip" || wall == "slipwall") {
                if (block->contains("value") && (!hasValue || patchValue.x != 0.
                        || patchValue.y != 0. || patchValue.z != 0.))
                    throw std::runtime_error(field.name + ": boundary '" + name + "' uses stationary "
                                             + wall + " and cannot prescribe a nonzero or malformed wall velocity.");
                patchValue = {};
            }
        }
        bc.push_back({name, valueBCTypeValue(type, ZERO_GRADIENT, vector), patchValue});
    }
    if (!ic.empty()) initial = std::move(ic);
    if (!bc.empty()) boundaries = std::move(bc);
}
} // namespace

void CaseAdapter::prepareFields(const std::vector<Model::FieldDescriptor>& fields) {
    std::set<std::string> patchNames;
    for (const auto& field : fields) {
        if (field.initial.is_null() && field.boundaries.empty()) continue;
        auto copy = field;
        auto& boundaries = copy.boundaries;
        if (boundaries.is_object() && boundaries.contains("default")) {
            // 所有字段共享同一套网格 patch。首次使用 default 时读取一次。
            if (patchNames.empty()) {
                SFMMeshIO mesh(caseDir_);
                for (const auto& file : meshFiles_) {
                    std::map<std::string, std::vector<int>> sets;
                    if (mesh.readSetsOnly(file, sets))
                        for (const auto& entry : sets) patchNames.insert(entry.first);
                }
                if (patchNames.empty())
                    throw std::runtime_error("boundary default requires readable mesh patch sets");
            }
            const auto fallback = boundaries.at("default");
            boundaries.erase("default");
            for (const auto& patch : patchNames)
                if (!boundaries.contains(patch)) boundaries[patch] = fallback;
        }
        sections_.fields.push_back(std::move(copy));
    }
}

void CaseAdapter::decodeFields() {
    // 定值速度和定压开口各自只接受一组独立边界数据。
    for (const auto& [name,selection]:caseConfig_.solver.boundaries.patchReconstruction) {
        if (!selection.usesViscousCompatibility()) continue;
        const auto source="ViscousCompatibility patch "+name;
        for(const auto* key:{"rho","rhoE","rhoU"}) {
            const auto* other=sections_.field(key);
            if(other && other->boundaries.contains(name))
                throw std::invalid_argument(source+" determines the wall state; remove the separate "+key+" condition");
        }
        const auto* u=sections_.field("U");
        if(!u || !u->boundaries.contains(name))throw std::invalid_argument(source+" requires a velocity condition");
        const auto& wall=u->boundaries.at(name);
        Model::Schema{{{"type","string",true},{"value","array",false}},false}.validate(wall,source+" U");
        const auto type=wall.at("type").get<std::string>();
        const auto* pressure=sections_.field("p");
        const bool hasPressure=pressure && pressure->boundaries.contains(name);
        if(type=="zeroGradient") {
            if(wall.contains("value") || !hasPressure)
                throw std::invalid_argument(source+" requires U.zeroGradient without value and a matching p.fixedValue");
            const auto& law=pressure->boundaries.at(name);
            Model::Schema{{{"type","string",true},{"value","number",true}},false}.validate(law,source+" p");
            if(law.at("type")!="fixedValue" || !std::isfinite(law.at("value").get<double>()))
                throw std::invalid_argument(source+" requires a finite uniform p.fixedValue with U.zeroGradient");
            if(const auto* t=sections_.field("T");t && t->boundaries.contains(name))
                throw std::invalid_argument(source+" has no thermal port for a pressure opening");
            continue;
        }
        if(hasPressure)
            throw std::invalid_argument(source+" determines pressure from velocity. Remove the separate p condition");
        if(type=="fixedValue") {
            if(!wall.contains("value") || wall.at("value").size()!=3)
                throw std::invalid_argument(source+" requires three constant velocity components");
            for(const auto& part:wall.at("value"))
                if(!part.is_number() || !std::isfinite(part.get<double>()))
                    throw std::invalid_argument(source+" requires finite numeric velocity components");
        } else if(type!="noSlip" && type!="noSlipWall")
            throw std::invalid_argument(source+" requires noSlip, uniform fixedValue velocity or zeroGradient with prescribed p");
        else if(wall.contains("value") && wall.at("value")!=P::array({0.,0.,0.}))
            throw std::invalid_argument(source+" noSlip requires stationary velocity [0,0,0]");
        if(const auto* t=sections_.field("T");t && t->boundaries.contains(name)) {
            const auto& heat=t->boundaries.at(name);
            const auto law=heat.value("type",std::string{});
            if(law=="heatFlux")
                Model::Schema{{{"type","string",true},{"q","number",true}},false}.validate(heat,source+" T");
            else if(law=="fixedTemperature" || law=="fixedValue")
                Model::Schema{{{"type","string",true},{"value","number",true}},false}.validate(heat,source+" T");
            else if(law=="zeroGradient" || law=="adiabatic")
                Model::Schema{{{"type","string",true}},false}.validate(heat,source+" T");
            else throw std::invalid_argument(source+" needs fixedTemperature, adiabatic, zeroGradient or heatFlux");
        }
    }
    // field 的存在性就是它的语义声明；不再从 <startTime>/ 目录名或文件
    // 后缀推断，也不存在第二条 field authority。
    if (const Model::FieldDescriptor* field = sections_.field("U")) {
        decodeField<Vector3>(*field, caseConfig_.solver.initial.velocity,
                          caseConfig_.solver.boundaries.velocity, nullptr);
    }
    if (const Model::FieldDescriptor* field = sections_.field("p")) {
        auto pressure=*field;
        auto& boundaries=caseConfig_.solver.boundaries;
        for(const auto& [name,block]:field->boundaries.items()) {
            using Kind=FDM::CharacteristicPatch::Kind;
            const auto type=block.value("type",std::string{});
            if(type!="totalInlet" && type!="staticPressureOutlet" && type!="nonReflectingOutlet") continue;
            const auto path="fields/boundaries.yaml p."+name;
            for(const auto* key:{"rho","U","T","rhoE","rhoU"}) {
                const auto* other=sections_.field(key);
                if(other && other->boundaries.contains(name))
                    throw std::invalid_argument(path+" already supplies the coupled state including "+key);
            }
            FDM::CharacteristicPatch bc{};
            bc.name=name;
            if(type=="totalInlet") {
                Model::Schema{{{"type","string",true},{"totalPressure","number",true},
                    {"totalTemperature","number",true},{"direction","array",true}},false}.validate(block,path);
                bc.kind=Kind::TotalInlet;
                bc.pressure=block.at("totalPressure").get<double>();
                bc.temperature=block.at("totalTemperature").get<double>();
                const auto& d=block.at("direction");
                if(d.size()!=3 || !std::all_of(d.begin(),d.end(),[](const auto& x){return x.is_number();}))
                    throw std::invalid_argument(path+" requires a three-component direction");
                bc.direction=d.get<std::array<double,3>>();
                const double length=std::hypot(bc.direction[0],bc.direction[1],bc.direction[2]);
                if(!std::isfinite(length) || length<=0.) throw std::invalid_argument(path+" invalid direction");
                for(auto& x:bc.direction) x/=length;
            } else if(type=="staticPressureOutlet") {
                Model::Schema{{{"type","string",true},{"pressure","number",true}},false}.validate(block,path);
                bc.kind=Kind::StaticOutlet;
                bc.pressure=block.at("pressure").get<double>();
            } else {
                Model::Schema{{{"type","string",true},{"referenceTemperature","number",true},
                    {"referenceNormalVelocity","number",true},{"meanPressure","number",false},
                    {"relaxationTime","number",false}},false}.validate(block,path);
                bc.kind=Kind::NonReflectingOutlet;
                bc.temperature=block.at("referenceTemperature").get<double>();
                bc.normalVelocity=block.at("referenceNormalVelocity").get<double>();
                if(block.contains("meanPressure")!=block.contains("relaxationTime"))
                    throw std::invalid_argument(path+" requires meanPressure and relaxationTime together");
                if(block.contains("meanPressure"))
                    bc.meanPressure=FDM::CharacteristicPatch::MeanPressure{
                        block.at("meanPressure").get<double>(),block.at("relaxationTime").get<double>()};
            }
            if((bc.kind!=Kind::NonReflectingOutlet && !(bc.pressure>0.)) ||
               (bc.kind!=Kind::StaticOutlet && !(bc.temperature>0.)) || !std::isfinite(bc.pressure) ||
               !std::isfinite(bc.temperature) || !std::isfinite(bc.normalVelocity))
                throw std::invalid_argument(path+" requires positive finite pressures and temperatures");
            boundaries.characteristics.push_back(bc);
            pressure.boundaries.erase(name);
        }
        decodeField<double>(pressure,caseConfig_.solver.initial.pressure,boundaries.pressure,nullptr);
    }
    if (const Model::FieldDescriptor* field = sections_.field("rho")) {
        decodeField<double>(*field, caseConfig_.solver.initial.density,
                          caseConfig_.solver.boundaries.density, nullptr);
    }
    if (const Model::FieldDescriptor* field = sections_.field("rhoE")) {
        std::vector<BCSetting<double>> unusedBoundary;
        decodeField<double>(*field, caseConfig_.solver.initial.energy,
                          unusedBoundary, nullptr);
    }
    if (const Model::FieldDescriptor* field = sections_.field("T")) {
        decodeTemperatureField(*field);
    }
    if (const Model::FieldDescriptor* field = sections_.field("k")) {
        decodeField<double>(*field,
                          caseConfig_.solver.turbulence.scalars.kInitial,
                          caseConfig_.solver.turbulence.scalars.kBoundary,
                          nullptr);
    }
    if (const Model::FieldDescriptor* field = sections_.field("epsilon")) {
        decodeField<double>(
            *field,
            caseConfig_.solver.turbulence.scalars.epsilonInitial,
            caseConfig_.solver.turbulence.scalars.epsilonBoundary,
            nullptr);
    }
    if (const Model::FieldDescriptor* field = sections_.field("omega")) {
        decodeField<double>(
            *field,
            caseConfig_.solver.turbulence.scalars.omegaInitial,
            caseConfig_.solver.turbulence.scalars.omegaBoundary,
            nullptr);
    }
    if (multiPhaseLoaded_ && multiPhaseConfig_.temperature.fieldName != "T") {
        if (const auto* field=sections_.field(multiPhaseConfig_.temperature.fieldName))
            decodeField<double>(*field,multiPhaseConfig_.temperature.initialConditions,
                multiPhaseConfig_.temperature.boundaryConditions,&multiPhaseConfig_.temperature.defaultValue);
    }
}

void CaseAdapter::decodeTemperatureField(const Model::FieldDescriptor& field) {
    std::vector<BCSetting<double>> ic;
    std::vector<ThermalBCSetting> bc;
    wallHeatBoundarySettings_.clear();

    double value = 0.0;
    std::string raw;
    if (readFieldValue(field.initial, value)) {
        ic.push_back({"all", FIXED_VALUE, value});
        if (multiPhaseLoaded_) {
            multiPhaseConfig_.temperature.defaultValue = value;
        }
    }

    const P* sets = &field.sets;
    for (const auto& [name, block] : jsonChildBlocks(sets)) {
        raw = optionToken(block, "value");
        double setValue = 0.0;
        valueScalarValue(raw, &setValue);
        ic.push_back({name, FIXED_VALUE, setValue});
    }

    const P* patches = &field.boundaries;
    for (const auto& [name, block] : jsonChildBlocks(patches)) {
        const std::string typeText = optionToken(block, "type");
        if (valueWallHeatSourceType(typeText)) {
            WallHeatSetting setting;
            setting.patch = name;
            setting.mode = valueUnquote(typeText);
            raw = optionToken(block, "q");
            if (raw.empty()) raw = optionToken(block, "wallHeatFlux");
            if (raw.empty()) raw = optionToken(block, "heatFlux");
            if (raw.empty()) raw = optionToken(block, "value");
            if (raw.empty()) {
                fatalCaseConfig(field.name + ": patch '" + name
                                + "' uses wallHeatFlux but does not provide q.");
            }
            setting.heatFlux = valueDoubleValue(raw, setting.heatFlux);
            raw = optionToken(block, "coupleEnergy");
            if (raw.empty()) raw = optionToken(block, "energyCoupling");
            if (!raw.empty()) setting.coupleEnergy = valueBoolValue(raw, true);
            wallHeatBoundarySettings_.push_back(setting);
            // 热流作为独立能量源收集，热边界保持原零梯度语义。
            bc.push_back({name, ThermalBCType::ZeroGradient, 0.0});
            continue;
        }

        const ThermalBCType type = valueThermalBCTypeValue(
            typeText,
            ThermalBCType::ZeroGradient);
        double patchValue = 0.0;
        if (type == ThermalBCType::HeatFlux) {
            raw = optionToken(block, "q");
            if (raw.empty()) raw = optionToken(block, "heatFlux");
            if (raw.empty()) raw = optionToken(block, "value");
        } else {
            raw = optionToken(block, "value");
        }
        if ((type==ThermalBCType::HeatFlux || type==ThermalBCType::FixedTemperature)
            && (!valueScalarValue(raw,&patchValue) || !std::isfinite(patchValue)))
            throw std::runtime_error(field.name+": thermal boundary "+name+" requires a finite prescribed value.");
        bc.push_back({name, type, patchValue});
    }

    std::vector<BCSetting<double>> scalarBC;
    scalarBC.reserve(bc.size());
    for (const ThermalBCSetting& condition : bc) {
        switch (condition.type) {
        case ThermalBCType::FixedTemperature:
            scalarBC.push_back({condition.name, FIXED_VALUE,
                                condition.value});
            break;
        case ThermalBCType::ZeroGradient:
        case ThermalBCType::Adiabatic:
            scalarBC.push_back({condition.name, ZERO_GRADIENT, 0.0});
            break;
        case ThermalBCType::Empty:
            scalarBC.push_back({condition.name, EMPTY, 0.0});
            break;
        case ThermalBCType::HeatFlux:
            break;
        }
    }
    temperatureOutputBC_ = scalarBC;
    if (multiPhaseLoaded_ && multiPhaseConfig_.temperature.fieldName == "T") {
        multiPhaseConfig_.temperature.initialConditions = ic;
        multiPhaseConfig_.temperature.boundaryConditions = scalarBC;
        return;
    }

    if (!ic.empty()) caseConfig_.solver.initial.temperature = ic;
    if (!bc.empty()) caseConfig_.solver.boundaries.thermal = bc;
}

} // namespace SF
