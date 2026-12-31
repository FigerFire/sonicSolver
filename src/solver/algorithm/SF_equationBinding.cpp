/// @file
/// @brief 为普通方程调用查找状态视图、边界值和区间提交端口。

#include "solver/algorithm/SF_equationBinding.h"
#include <algorithm>
#include <cmath>

namespace SF::SolverAlgorithm {
const std::string& fieldPort(const System::CompiledEquationCall& call) {
    const System::ResourceViewRequirement* port=nullptr;
    for(const auto& need:call.physicalResources)if(need.fields) {
        if(port)throw std::runtime_error("Multiple field ports for one ordinary equation: "+call.source.occurrence);
        port=&need;
    }
    if(!port)throw std::runtime_error("Missing compiled field port: "+call.source.occurrence);
    return port->id;
}

void extendNearestInterior(const Field& mesh,std::vector<double>& values) {
    const int g=mesh.NG();
    for(int cell=0;cell<mesh.TotalSize();++cell) {
        int i,j,k;mesh.getIJK(cell,i,j,k);
        const int interior=mesh.getIdx(std::clamp(i,g,g+mesh.NX()-1),
            std::clamp(j,g,g+mesh.NY()-1),std::clamp(k,g,g+mesh.NZ()-1));
        values.at(cell)=values.at(interior);
    }
}

void EquationInterval::open(const State::StateBundle& state,const std::string& label) {
    if(step==state.step || !std::isfinite(state.dt) || state.dt<=0)throw std::runtime_error("Missing/new physical interval: "+label);
    step=state.step;time=state.time;dt=state.dt;
}
void EquationInterval::require(const State::StateBundle& state,const std::string& label) const {
    if(step!=state.step || time!=state.time || dt!=state.dt || !(dt>0))throw std::runtime_error("Expired physical interval: "+label);
}
State::DistributedFieldView& equationField(System::StateRealization& realized,const System::StateUse& use,
        Field& geometry,bool writable,bool unsliced) {
    const auto& base=realized.at(use.symbol);const auto& descriptor=*base.descriptor;
    if(use.version!=System::StateVersion::Current || (use.kind!=System::TargetKind::Physical && use.kind!=System::TargetKind::Working))
        throw std::runtime_error("Ordinary field port requires implemented Current Physical/Working backing: "+use.symbol);
    const auto& fields=use.kind==System::TargetKind::Physical?base.fields:realized.view(use.symbol,System::StateViewKind::Working).fields;
    const int offset=use.kind==System::TargetKind::Physical?descriptor.componentOffset:0;
    if(fields.size()!=1 || !fields[0] || fields[0]->geometry!=&geometry || !fields[0]->read || (writable && !fields[0]->write)
        || fields[0]->components<offset+descriptor.components || (unsliced && (offset || fields[0]->components!=descriptor.components)))
        throw std::runtime_error("Ordinary field geometry/shape/access/offset mismatch: "+use.symbol);
    return *fields[0];
}
const FDM::ScalarInstanceData& equationData(const FDM::SolverServices& services,const std::string& id) {
    const FDM::ScalarInstanceData* result=nullptr;
    for(const auto& entry:services.scalarInstances)if(entry.occurrence==id) {
        if(result)throw std::runtime_error("Ambiguous ordinary field resource: "+id);result=&entry;
    }
    if(!result || result->data.expired())throw std::runtime_error("Missing/expired ordinary field resource: "+id);
    return *result;
}
void bindVariableCommits(Run::OpRegistry& ops,const System::ExecutionScope& root,
        State::StateBundle& state,System::StateRealization& realized) {
    const auto bindCommit=[&](const auto& self,const System::ExecutionScope& scope)->void {
        if(!scope.commitSources.empty()) {
            struct Copy {State::DistributedFieldView source,destination;int components;};
            std::vector<Copy> copies;
            for(std::size_t i=0;i<scope.commitSources.size();++i) {
                const auto& src=scope.commitSources[i];const auto& dst=scope.commitTargets.at(i);
                const auto kind=src.kind==System::TargetKind::Working?System::StateViewKind::Working:System::StateViewKind::Correction;
                const auto& view=realized.view(src.symbol,kind);const auto& physical=realized.at(dst.symbol);
                if(view.fields.size()!=1 || physical.fields.size()!=1 || !physical.fields[0]->write
                    || view.fields[0]->geometry!=physical.fields[0]->geometry || view.fields[0]->components!=physical.descriptor->components)
                    throw std::runtime_error("Variable Commit resource/layout missing: "+scope.id);
                copies.push_back({*view.fields[0],*physical.fields[0],physical.descriptor->components});
            }
            ops.bind(System::instanceOperation("state.commit",scope.id),"execution.state",[copies,&state]{
                auto& mesh=state.singlePatch();const int g=mesh.NG();std::vector<std::vector<double>> pending(copies.size());
                for(std::size_t n=0;n<copies.size();++n) {
                    const auto& copy=copies[n];
                    if(copy.source.requireReadable)copy.source.requireReadable();if(copy.destination.requireReadable)copy.destination.requireReadable();
                    for(int k=g;k<g+mesh.NZ();++k)for(int j=g;j<g+mesh.NY();++j)for(int i=g;i<g+mesh.NX();++i)for(int c=0;c<copy.components;++c){double value=copy.source.read(mesh.getIdx(i,j,k),c);if(!std::isfinite(value))throw std::runtime_error("Nonfinite variable Commit; physical targets unmodified");pending[n].push_back(value);}
                }
                for(std::size_t n=0;n<copies.size();++n){const auto& copy=copies[n];std::size_t at=0;for(int k=g;k<g+mesh.NZ();++k)for(int j=g;j<g+mesh.NY();++j)for(int i=g;i<g+mesh.NX();++i)for(int c=0;c<copy.components;++c)copy.destination.write(mesh.getIdx(i,j,k),c,pending[n].at(at++));state.distributed.markModified(copy.destination.name,copy.destination.blockId);}
            });
        }
        for(const auto& child:scope.children)self(self,child);
    };bindCommit(bindCommit,root);
}

} // namespace SF::SolverAlgorithm
