/// @file SF_planarFields.cpp
/// @brief 持有平面两相或稳恒导体所声明的物理数组，几何与物性由实际操作在网格就绪后求值。
#include "SF_planarFields.h"
#include "solver/system/SF_resolvedSimulationSystem.h"
#include "core/state/SF_stateBundle.h"

namespace SF::Application::Execution::Detail {
NamedCellFields::NamedCellFields(Field& mesh,State::StateBundle& state,
        const System::ResolvedSimulationSystem& system,int block) {
    const int total=mesh.TotalSize();
    const auto& symbols=system.executableSystem.state;
    for(const auto& s:symbols.symbols()) {
        if(!s.runtimeStorageRequired || s.storageBinding!=System::StorageBinding::NamedDistributed)continue;
        auto& values=storage_[s.storageKey];
        values.resize(std::size_t(s.components)*total);
        state.distributed.add(State::workspaceView(s.storageKey,block,mesh,values,s.components));
    }
}
}
