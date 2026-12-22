/// @file SF_scalarResources.cpp
/// @brief 将已编译的命名标量需求绑定到唯一物理数组；时间循环仍由 executeEquations 执行。
#include "SF_scalarResources.h"
#include "methods/numerics/scalar/SF_scalarTransport.h"
#include "solver/system/SF_resolvedSimulationSystem.h"
#include "solver/system/SF_stateRealizer.h"
#include "core/state/SF_stateBundle.h"
#include "core/field/SF_scalarField.h"
#include "core/state/SF_state.h"
#include "core/mesh/SF_dimension.h"
#include "core/interfaces/SF_log.h"
#include "infrastructure/io/SF_caseConfig.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <set>
namespace SF::Application::Execution::Detail {
namespace {
double finiteValue(const Model::Parameters& value,const std::string& source) {
    if(!value.is_number() || !std::isfinite(value.get<double>()))throw std::runtime_error(source+": finite scalar value required.");
    return value.get<double>();
}
std::vector<double> fieldValue(const Model::Parameters& value,int components,const std::string& source) {
    if(components==1)return {finiteValue(value,source)};
    if(!value.is_array() || value.size()!=static_cast<std::size_t>(components))throw std::runtime_error(source+": explicit vector components required.");
    std::vector<double> result;for(const auto& c:value)result.push_back(finiteValue(c,source));return result;
}
FDM::ScalarEquationData boundaryData(const Field& field,const Model::FieldDescriptor& descriptor,int components,bool cellVolume=false) {
    FDM::ScalarEquationData data;data.target=descriptor.symbol;
    const int g=field.NG(),shape[3]={field.NX(),field.NY(),field.NZ()};
    for(const auto& item:descriptor.boundaries.items())if(item.value().value("type",std::string())=="empty") {
        const auto set=field.getAllSets().find(item.key());
        if(set==field.getAllSets().end() || set->second.empty())throw std::runtime_error("Missing empty boundary set: "+item.key());
        bool matched=false;
        for(int axis=0;axis<3;++axis) {
            bool plane=true;
            for(int cell:set->second){int i,j,k;field.getIJK(cell,i,j,k);const int at[3]={i,j,k};plane=plane && (at[axis]<=g || at[axis]>=g+shape[axis]-1);}
            if(plane){data.activeDimensions[axis]=false;matched=true;}
        }
        if(!matched)throw std::runtime_error("Empty boundary must cover inactive coordinate planes");
    }
    if(cellVolume) {
        for(const auto& item:descriptor.boundaries.items()) {
            const auto type=item.value().at("type").get<std::string>();
            if(item.value().contains("timeDerivative"))
                throw std::invalid_argument("Cell boundary has no time-dependent data port: "+descriptor.symbol+"/"+item.key());
            if(type=="empty")continue;
            const bool stationary=descriptor.symbol=="U" && components==3 && (type=="noSlip" || type=="noSlipWall");
            if(!stationary && type!="fixedValue" && type!="zeroGradient")
                throw std::runtime_error("Cell boundary supports fixedValue/zeroGradient and stationary noSlip for U only: "+descriptor.symbol);
            FDM::CellBoundaryData bc;
            bc.patch=item.key();
            bc.kind=type=="zeroGradient"?FDM::ScalarBoundaryKind::ZeroGradient:FDM::ScalarBoundaryKind::FixedValue;
            bc.cells=field.getSet(item.key());
            if(type=="fixedValue")bc.value=fieldValue(item.value().at("value"),components,"fields/"+descriptor.name+"/"+item.key());
            if(stationary) {
                Model::Schema{{{"type","string",true},{"value","array",false}},false}.validate(
                    item.value(),"fields/"+descriptor.name+"/"+item.key());
                if(item.value().contains("value") && item.value().at("value")!=Model::Parameters::array({0.,0.,0.}))
                    throw std::invalid_argument("Cell noSlip requires stationary zero velocity: "+item.key());
                bc.value.assign(3,0.);
            }
            data.cellBoundary.push_back(std::move(bc));
        }
        return data;
    }
    for(const auto& item:descriptor.boundaries.items()) {
        const auto source="fields/"+descriptor.name+"/boundaries/"+item.key();
        Model::Schema{{{"type","string",true},{"value","any"},{"timeDerivative","any"},{"q","number"}},false}.validate(item.value(),source);
        const auto type=item.value().at("type").get<std::string>();
        if(type=="empty") {
            const auto set=field.getAllSets().find(item.key());
            if(set==field.getAllSets().end() || set->second.empty())throw std::runtime_error(source+": missing empty boundary set");
            for(int cell:set->second) {
                int i,j,k;field.getIJK(cell,i,j,k);const int at[3]={i,j,k};bool inactive=false;
                for(int axis=0;axis<3;++axis)if(!data.activeDimensions[axis] && (at[axis]<=g || at[axis]>=g+shape[axis]-1))inactive=true;
                if(!inactive)throw std::runtime_error(source+": empty may only label an inactive dimension face");
            }continue;
        }
        using Kind=FDM::ScalarBoundaryKind;
        const bool noSlip=type=="noSlipWall" || type=="noSlip";
        std::optional<ThermalBCType> thermal;
        if(type=="fixedTemperature") thermal=ThermalBCType::FixedTemperature;
        if(type=="adiabatic") thermal=ThermalBCType::Adiabatic;
        if(type=="heatFlux") thermal=ThermalBCType::HeatFlux;
        if (thermal && components!=1) throw std::runtime_error(source+": thermal boundary needs scalar STATE.");
        if (noSlip && components!=3) throw std::runtime_error(source+": noSlipWall needs velocity STATE.");
        const bool fixed=type=="fixedValue" || noSlip || thermal==ThermalBCType::FixedTemperature;
        if (!fixed && !thermal && type!="zeroGradient" && type!="symmetry")
            throw std::runtime_error(source+": unsupported nodal boundary "+type);
        const auto kind=fixed?Kind::FixedValue:type=="symmetry"?Kind::Symmetry:Kind::ZeroGradient;
        if((!fixed || noSlip) && item.value().contains("timeDerivative"))
            throw std::runtime_error(source+": timeDerivative requires time-prescribed Dirichlet data.");
        if (fixed && !noSlip && !item.value().contains("value"))
            throw std::runtime_error(source+": prescribed value is required.");
        const auto value=kind==Kind::FixedValue && item.value().contains("value")
            ? fieldValue(item.value().at("value"),components,source) : std::vector<double>(components,0.);
        if (noSlip && std::any_of(value.begin(),value.end(),[](double part){return part!=0.;}))
            throw std::runtime_error(source+": noSlipWall has zero prescribed velocity.");
        const auto rate=item.value().contains("timeDerivative")
            ? fieldValue(item.value().at("timeDerivative"),components,source+"/timeDerivative")
            : std::vector<double>(components,0.);
        const auto flux=thermal==ThermalBCType::HeatFlux
            ? finiteValue(item.value().at(item.value().contains("q")?"q":"value"),source+"/q") : 0.;
        const auto found=field.getAllSets().find(item.key());
        if(found==field.getAllSets().end())throw std::runtime_error(source+": mesh boundary set absent.");
        std::set<int> physical,covered;
        for(int cell:found->second) {
            int i,j,k;field.getIJK(cell,i,j,k);
            if(i>=g && i<g+shape[0] && j>=g && j<g+shape[1] && k>=g && k<g+shape[2])physical.insert(cell);
        }
        for(int axis=0;axis<3;++axis)if(shape[axis]>1 && data.activeDimensions[axis])for(int side=0;side<2;++side) {
            std::set<int> face;
            for(int cell:physical) {int i,j,k;field.getIJK(cell,i,j,k);const int at[3]={i,j,k};if(at[axis]==g+(side?shape[axis]-1:0))face.insert(cell);}
            if(face.size()!=static_cast<std::size_t>(shape[(axis+1)%3])*shape[(axis+2)%3])continue;
            auto& bc=data.boundary[2*axis+side];
            if(bc.kind!=FDM::ScalarBoundaryKind::Unspecified)throw std::runtime_error(source+": overlapping scalar boundary face.");
            bc.kind=kind;
            bc.patch=item.key();
            bc.thermal=thermal;
            bc.heatFlux=flux;
            bc.stationaryNoSlip=noSlip;
            if(kind==Kind::FixedValue) {
                bc.timeDerivative=rate;
                if(components==1)bc.value=[v=value[0],r=rate[0]](double,double,double,double t){return v+r*t;};
                else bc.componentValue=[value,rate](double,double,double,double t,int c){return value.at(c)+rate.at(c)*t;};
            }
            covered.insert(face.begin(),face.end());
        }
        if(physical.empty() || covered!=physical)throw std::runtime_error(source+": complete axis-aligned boundary face(s) required.");
    }
    for(int axis=0;axis<3;++axis)if(shape[axis]>1 && data.activeDimensions[axis])for(int side=0;side<2;++side)
        if(data.boundary[2*axis+side].kind==FDM::ScalarBoundaryKind::Unspecified)
            throw std::runtime_error("Missing scalar boundary backing: "+descriptor.symbol+" axis="+std::to_string(axis)+" side="+std::to_string(side));
    return data;
}
}
ScalarResources bindScalarResources(Field& geometry,State::StateBundle& state,
        const System::ResolvedSimulationSystem& system,const CaseConfig& input,int block,
        const std::vector<System::ResourceView>& alreadyBound) {
    ScalarResources resources;
    const auto descriptor=[&](const std::string& id)->const Model::FieldDescriptor& {
        if (!input.modelDescription) throw std::runtime_error("Native scalar resources require registered field declarations.");
        const auto& fields=input.modelDescription->fields;
        const auto found=std::find_if(fields.begin(),fields.end(),[&](const auto& f){return f.symbol==id || f.name==system.executableSystem.state.at(id).storageKey;});
        if(found==fields.end())throw std::runtime_error("Missing registered storage backing: "+id);
        return *found;
    };
    std::map<std::string,std::string> allocated;
    std::vector<State::DistributedFieldView> pending;
    std::set<std::string> occurrences;
    const auto metricOptions=[&](const std::string& id)->std::optional<FDM::ScalarBoundaryOptions> {
        std::optional<FDM::ScalarBoundaryOptions> result;
        for(const auto& call:system.solvePlan.compiledProgram.steps)for(const auto& port:call.physicalResources)
            if(port.fields && port.fields->target==id && port.fields->setBoundaryOptions) {
                if(result)throw std::runtime_error("Multiple set-boundary initialization owners: "+id);
                result=port.fields->setBoundaryOptions;
            }
        return result;
    };
    const auto settings=[&](const std::string& id,int component) {
        const auto& symbol=system.executableSystem.state.at(id);
        if(symbol.fieldInput)return symbol.fieldInput->boundaries;
        std::vector<BCSetting<double>> result;
        for(const auto& item:descriptor(id).boundaries.items()) {
            if(item.value().contains("timeDerivative"))
                throw std::runtime_error("Algebraic/metric scalar boundary cannot consume timeDerivative: "+id+"/"+item.key());
            const auto type=item.value().at("type").get<std::string>();
            const auto law=type=="fixedValue"?FIXED_VALUE:type=="zeroGradient"?ZERO_GRADIENT:type=="symmetry"?SYMMETRY:type=="empty"?EMPTY:
                throw std::runtime_error("Unsupported set scalar boundary: "+id+" / "+type);
            const auto value=law==FIXED_VALUE?fieldValue(item.value().at("value"),symbol.components,id).at(component):0;
            result.push_back({item.key(),law,value});
        }return result;
    };
    const auto allocate=[&](const std::string& id) {
        const auto& symbol=system.executableSystem.state.at(id);
        if (symbol.storageBinding!=System::StorageBinding::NamedDistributed || (symbol.components!=1 && symbol.components!=3)
            || symbol.componentOffset!=0)
            throw std::runtime_error("Unsupported native physical storage binding: "+symbol.id);
        const auto [previous,inserted]=allocated.emplace(symbol.storageKey,id);
        if (!inserted) {
            if (previous->second!=id) throw std::runtime_error("Conflicting native initialization owners for storage: "+symbol.storageKey);
            return;
        }
        const auto existing=state.distributed.select(symbol.storageKey,State::HaloSyncStage::None);
        State::DistributedFieldView* backing=nullptr;
        for(auto* view:existing)if(view->blockId==block) {
            if(backing || view->geometry!=&geometry || view->components!=symbol.components || !view->read || !view->write)
                throw std::runtime_error("Conflicting existing STATE backing shape/layout/owner: "+id);
            view->validate();if(view->requireReadable)view->requireReadable();backing=view;
        }
        if(backing)return;
        for(const auto& other:system.executableSystem.state.symbols())if(other.id!=id && other.producer && other.storageKey==symbol.storageKey)
            throw std::runtime_error("Named physical owner conflicts with derived backing: "+id+" / "+other.id);
        const auto options=metricOptions(id);
        const auto* found=symbol.fieldInput?nullptr:&descriptor(id);
        const auto initial=found?fieldValue(found->initial,symbol.components,"fields/"+found->name+"/initial"):std::vector<double>{symbol.fieldInput->initial};
        std::vector<ScalarField*> components;
        for(int c=0;c<symbol.components;++c) {
            auto physical=std::make_unique<ScalarField>();
            physical->setupLike(geometry,symbol.storageKey,initial[c]);
            if(found)for(const auto& item:found->sets.items()) {
                const auto source="fields/"+found->name+"/initial/"+item.key();
                Model::Schema{{{"type","string",true},{"value","any",true}},false}.validate(item.value(),source);
                if(item.value().at("type")!="fixedValue")throw std::runtime_error(source+": unsupported field initialization.");
                const auto value=fieldValue(item.value().at("value"),symbol.components,source);
                const auto set=geometry.getAllSets().find(item.key());
                if(set==geometry.getAllSets().end() || set->second.empty())throw std::runtime_error(source+": initialization mesh set absent.");
                for(int cell:set->second)physical->values().at(cell)=value[c];
            }
            if(symbol.fieldInput)FDM::Scalar::applyInitialConditions(geometry,*physical,symbol.fieldInput->initialConditions);
            if(options) {
                FDM::Scalar::applyBoundaryConditions(geometry,*physical,settings(id,c),options->reconstruction);
                FDM::Scalar::applyBounds(geometry,*physical,options->bounds);
            }
            if(symbol.fieldInput && symbol.fieldInput->positiveInitial)Math::forInterior(geometry,[&](int i,int j,int k){
                if(geometry.CellFlag(i,j,k)==FLUID_CELL && (!std::isfinite((*physical)(i,j,k)) || (*physical)(i,j,k)<=0))throw std::runtime_error("Positive initial field coverage required: "+id);
            });
            components.push_back(physical.get());resources.arrays.push_back(std::move(physical));
        }
        auto view=State::scalarComponentsView(symbol.storageKey,block,geometry,components,geometry.NG(),State::HaloSyncStage::None);
        // A named velocity can serve a metric operator without packed Q/EOS.
        // Preparation writes its own component arrays, not another physical view.
        const bool metricInput=std::any_of(system.solvePlan.compiledProgram.steps.begin(),system.solvePlan.compiledProgram.steps.end(),[&](const auto& call){return std::any_of(call.physicalResources.begin(),call.physicalResources.end(),[&](const auto& port){return port.fields && port.fields->setBoundaryOptions && std::find(port.fields->boundaries.begin(),port.fields->boundaries.end(),id)!=port.fields->boundaries.end() && port.fields->target!=id;});});
        const bool cellInput=std::any_of(system.solvePlan.compiledProgram.steps.begin(),system.solvePlan.compiledProgram.steps.end(),[&](const auto& call){return std::any_of(call.physicalResources.begin(),call.physicalResources.end(),[&](const auto& port){return port.fields && port.fields->target==id && port.fields->cellVolumeBoundary;});});
        const bool spatialInput=std::any_of(system.solvePlan.compiledProgram.steps.begin(),system.solvePlan.compiledProgram.steps.end(),[&](const auto& call){return std::any_of(call.physicalResources.begin(),call.physicalResources.end(),[&](const auto& port){return port.fields && std::find(port.fields->boundaries.begin(),port.fields->boundaries.end(),id)!=port.fields->boundaries.end();});});
        if((metricInput || spatialInput) && !cellInput && !symbol.fieldInput) {
            (void)boundaryData(geometry,descriptor(id),symbol.components);
            if(std::any_of(descriptor(id).boundaries.begin(),descriptor(id).boundaries.end(),[](const auto& bc) {
                    const auto type=bc.value("type",std::string{});
                    return bc.contains("timeDerivative") || type=="fixedTemperature"
                        || type=="adiabatic" || type=="heatFlux" || type=="noSlip" || type=="noSlipWall";
                }) && metricInput)
                throw std::runtime_error("Metric spatial input requires its supported constant algebraic boundary: "+id);
            const bool algebraic=std::all_of(descriptor(id).boundaries.begin(),descriptor(id).boundaries.end(),[](const auto& bc) {
                const auto type=bc.value("type",std::string{});
                return !bc.contains("timeDerivative") &&
                    (type=="fixedValue" || type=="zeroGradient" || type=="symmetry" || type=="empty");
            });
            if (algebraic) {
                std::vector<std::vector<BCSetting<double>>> boundary;
                for(int c=0;c<symbol.components;++c)boundary.push_back(settings(id,c));
                view.prepareSpatial=[&geometry,&state,storage=symbol.storageKey,components,boundary](double){
                    for(std::size_t c=0;c<components.size();++c)
                        FDM::Scalar::applyBoundaryConditions(geometry,*components[c],boundary[c]);
                    state.distributed.markModified(storage);
                };
            }
        }
        pending.push_back(std::move(view));
    };
    for(const auto& call:system.solvePlan.compiledProgram.steps) for(const auto& required:call.physicalResources) {
        if (required.owner!="native.scalar" && required.owner!="model.scalar") continue;
        if(required.type!=typeid(FDM::ScalarEquationData)
            || required.writable || !occurrences.insert(required.id).second)
            throw std::runtime_error("Unsupported/duplicate physical resource contract: "+required.id+" owner="+required.owner);
        if(!required.fields)throw std::runtime_error("Missing compiled field resource requirements: "+required.id);
        const auto& need=*required.fields;
        for(const auto& id:need.states) {
            const auto& symbol=system.executableSystem.state.at(id);
            if(!symbol.producer && symbol.storageBinding==System::StorageBinding::NamedDistributed)allocate(id);
        }
        std::vector<const System::ResourceView*> provided;
        for(const auto& view:alreadyBound)if(view.requirement().id==required.id)provided.push_back(&view);
        if(provided.size()>1)throw std::runtime_error("Duplicate field resource backing: "+required.id);
        std::shared_ptr<const FDM::ScalarEquationData> port;
        if(!provided.empty()) {
            const auto& actual=provided.front()->requirement();
            if(actual.owner!=required.owner || actual.type!=required.type || actual.writable!=required.writable)
                throw std::runtime_error("Field port type/owner/access conflict: "+required.id);
            provided.front()->requireAvailable();port=provided.front()->read<FDM::ScalarEquationData>();
        } else {
            if(required.owner=="model.scalar")throw std::runtime_error("Missing model scalar boundary resource: "+required.id+" target="+need.target);
            auto created=std::make_shared<FDM::ScalarEquationData>();created->target=need.target;
            if(need.localOnly && system.executableSystem.state.at(need.target).storageBinding!=System::StorageBinding::ProviderDistributed
                && !descriptor(need.target).boundaries.empty())
                throw std::runtime_error("Unsupported local boundary/halo resource: "+required.id);
            if(need.setBoundaryOptions)created->setBoundary=settings(need.target,0);
            else if(need.boundaryRequired)*created=boundaryData(geometry,descriptor(need.target),system.executableSystem.state.at(need.target).components,need.cellVolumeBoundary);
            resources.views.push_back(System::ResourceView::bind(required,created,*created,required.owner));
            resources.ports.push_back(created);port=std::move(created);
        }
        if(port->target!=need.target)throw std::runtime_error("Field port target binding mismatch: "+required.id+" requires "+need.target);
        for(const auto& source:need.sources)if(!port->sources.count(source) || !port->sources.at(source))
            throw std::runtime_error("Missing known-source port binding: occurrence="+required.id+" target="+need.target+" source="+source);
        if(need.boundaryRequired && !need.cellVolumeBoundary && !need.setBoundaryOptions)for(int axis=0;axis<3;++axis) {
            const int size=axis==0?geometry.NX():axis==1?geometry.NY():geometry.NZ();
            if(size<=1 || !port->activeDimensions[axis])continue;
            for(int side=0;side<2;++side) {
                const auto& bc=port->boundary[2*axis+side];
                if(bc.kind!=FDM::ScalarBoundaryKind::FixedValue && bc.kind!=FDM::ScalarBoundaryKind::ZeroGradient
                    && bc.kind!=FDM::ScalarBoundaryKind::Symmetry)
                    throw std::runtime_error("Missing scalar boundary backing: "+need.target);
                if(bc.kind==FDM::ScalarBoundaryKind::FixedValue && !(system.executableSystem.state.at(need.target).components==1?bool(bc.value):bool(bc.componentValue)))
                    throw std::runtime_error("Missing component-correct fixedValue callback: "+need.target);
            }
        }
        resources.instances.push_back({required.id,port});
    }
    auto completeBindings=alreadyBound;
    completeBindings.insert(completeBindings.end(),resources.views.begin(),resources.views.end());
    System::validatePhysicalResources(system.solvePlan.compiledProgram,completeBindings);
    // Publish borrowed storage only after every requested array/port validates.
    // A failed bind cannot leave dangling registrations in the active state.
    for(auto& view:pending)state.distributed.add(std::move(view));
    for (const auto& instance:resources.instances)
        SF::broadcast("Bound physical resource: ",instance.occurrence+" owner=native.scalar target="+instance.data.lock()->target);
    return resources;
}
}
