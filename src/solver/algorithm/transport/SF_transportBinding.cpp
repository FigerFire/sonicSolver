/// @file SF_transportBinding.cpp
/// @brief 将输运场边界、初始化和校正操作绑定到运行计划。

#include "SF_transportBinding.h"
#include "core/system/SF_operationIds.h"
#include <stdexcept>
namespace SF::SolverAlgorithm {
namespace {
void advanceTransport(const std::vector<Field*>& fields, State::StateBundle& state,
                      const FDM::SolverServices& services) {
    const auto reads = services.transportModel->distributedReadFields();
    const auto writes = services.transportModel->distributedWriteFields();
    const int haloDepth = services.transportModel->distributedHaloDepth();
    auto writeContract = [&](const char* name) {
        std::vector<Execution::FieldAccess> accesses;
        for (const auto& fieldName : writes) {
            accesses.push_back(Execution::writeOwned(fieldName));
        }
        if (services.executionRuntime && !accesses.empty()) {
            services.executionRuntime->finalize({name, accesses});
        }
    };
    auto readContract = [&](const char* name) {
        if (reads.empty()) return;
        if (haloDepth <= 0) {
            throw std::runtime_error(
                "Transport model declared distributed reads without "
                "a positive stencil halo depth.");
        }
        std::vector<Execution::FieldAccess> accesses;
        for (const auto& fieldName : reads) {
            accesses.push_back(Execution::readHalo(fieldName, haloDepth));
        }
        if (services.executionRuntime) {
            services.executionRuntime->prepare({name, accesses});
        }
    };
    for (Field* field : fields) {
        if (!field) continue;
        applyTransportBoundary(*field,*services.transportModel);
        writeContract("transport boundary update");
        readContract("transport correction stencil");
        updateOnceStepTransport(*field,*services.transportModel,state.dt);
        applyTransportBoundary(*field,*services.transportModel);
        writeContract("transport corrected state");
        readContract("transport diffusion stencil");
    }
}
}
void refreshTransportClosure(State::StateBundle& state,FDM::ITransportModel& model,FDM::IExecutionRuntime& runtime,int depth) {
    runtime.prepare({"eddy viscosity velocity gradient",{Execution::readHalo("conservative",1)}});
    for(auto* field:state.patches)model.refreshClosure(*field);
    runtime.finalize({"eddy viscosity owner update",{Execution::writeOwned("mu_t")}});
    runtime.prepare({"eddy viscosity face coefficients",{Execution::readHalo("mu_t",depth)}});
}
void bindTransportOperations(Run::OpRegistry& operations,
                            const System::RuntimeRequirements& requirements,int eddyHaloWidth,
                            State::StateBundle& state,
                            const FDM::SolverServices& services) {
    for (const auto& binding:requirements.operationBindings) {
        if (binding.status!=System::BindingStatus::Resolved) continue;
        if (binding.provider!="flow.turbulence" && binding.provider!="flow.turbulence-closure") continue;
        if (!services.transportModel || !services.executionRuntime)
            throw std::runtime_error("Missing frozen turbulence closure service for provider '"+binding.provider+"', operation '"+binding.operation+"'.");
        const bool advance=binding.operation==System::OpIds::TurbulenceAdvance;
        if(!advance && binding.operation!=System::OpIds::TurbulenceClosureRefresh)
            throw std::runtime_error("Unimplemented transport operation '"+binding.operation+"' for provider '"+binding.provider+"'.");
        const auto data=services.transportModel->onceStepTransport();
        if(advance) {
            if(!data.variables[0] || !data.variables[1])
                throw std::runtime_error("flow.turbulence requires both transported RAS fields for the selected pair.");
            if(state.patches.size()!=1 || (services.executionRuntime && services.executionRuntime->distributed()))
                throw std::runtime_error("flow.turbulence requires its bound transport service and one serial patch.");
        } else if(data.variables[0] || data.variables[1])
            throw std::runtime_error("turbulence.closure.refresh requires an algebraic closure without a transported RAS pair.");
        // 由已编译操作决定是否用 dt。服务只提供状态与闭合，不能通过数组的存在改变时间语义。
        operations.bind(binding.operation,binding.provider,[&state,&services,advance,eddyHaloWidth] {
            if(advance)advanceTransport(state.patches,state,services);
            else refreshTransportClosure(state,*services.transportModel,*services.executionRuntime,eddyHaloWidth);
        });
    }
}
}
