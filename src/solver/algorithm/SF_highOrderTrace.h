/// @file SF_highOrderTrace.h
/// @brief 读取阶段状态、残差和面数组以追踪高阶离散与界面发布的首次差异。
///
/// @par 接口约定
/// 跟踪读取已有数据，按物理步、阶段与点位对齐。诊断输出不构成下一步的状态发布。

#pragma once

// 临时高阶回归追踪：只读现有 state/workspace，默认关闭（SF_HIGH_ORDER_TRACE=1）。

#include "core/field/SF_field.h"
#include "core/flux/SF_flux.h"
#include "core/interfaces/SF_equationCoupling.h"
#include "core/residual/SF_residual.h"
#include "solver/algorithm/SF_patchWorkspace.h"
#include "solver/system/SF_compiledTimeRecipe.h"
#include "methods/numerics/structured/SF_structured.h"
#include "core/state/SF_fluidStateModel.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <unistd.h>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::SolverAlgorithm::HighOrderTrace {

/// @brief 若配置界面追踪，读取刚发布的 phi。stageTime 保留 RHS 求值时刻，outputTime
/// 是所写状态的配方时刻（秒）。此处只借用登记场，不触发 halo 或改变状态代次。
inline void levelSetStage(const std::vector<Field*>& fields, const State::StateBundle& state,
                          FDM::IEquationSystemCoupling* equations, int stage,
                          const System::CompiledTimeRecipe& recipe) {
    const char* directory = std::getenv("SF_LEVEL_SET_CHECKPOINT_DIR");
    if (!directory) return;
    static unsigned long long sequence = 0;
    const char* rank = std::getenv("OMPI_COMM_WORLD_RANK");
    const double rhsTime = state.time + recipe.stage(stage).abscissa * state.dt;
    const double outputTime = state.time + recipe.outputAbscissa(stage) * state.dt;
    std::ofstream out(std::string(directory) + "/stage-" + std::to_string(getpid())
                      + "-" + std::to_string(sequence++) + ".csv");
    if (!out) throw std::runtime_error("Cannot write registered scalar stage checkpoint.");
    out << std::setprecision(17)
        << "step,stage,time,stageTime,patch,rank,id,ownerRank,owner,i,j,k,x,y,z,phi,outputTime\n";
    for (Field* field : fields) {
        if (!field) continue;
        const auto* registry = equations ? equations->variables(*field) : nullptr;
        if (!registry && fields.size() == 1) registry = &state.transported;
        if (!registry) continue;
        for (const auto& variable : registry->variables()) {
            if (variable.descriptor.name != "phi") continue;
            const auto& phi = *variable.value;
            Math::forInterior(*field, [&](int i, int j, int k) {
                out << state.step << ',' << stage << ',' << state.time << ',' << rhsTime << ','
                    << reinterpret_cast<std::uintptr_t>(field) << ',' << (rank ? rank : "0") << ','
                    << field->globalDofId(i,j,k) << ',' << field->globalDofOwnerRank(i,j,k) << ','
                    << field->isGlobalDofOwner(i,j,k) << ',' << i << ',' << j << ',' << k << ','
                    << field->X(i,j,k) << ',' << field->Y(i,j,k) << ',' << field->Z(i,j,k) << ','
                    << phi(i,j,k) << ',' << outputTime << '\n';
            });
        }
    }
}

inline bool enabled() {
    static const bool value = [] {
        const char* env = std::getenv("SF_HIGH_ORDER_TRACE");
        return env && std::string(env) == "1";
    }();
    return value;
}

inline std::int64_t selectedStep() {
    static const std::int64_t value = [] {
        const char* env = std::getenv("SF_HIGH_ORDER_TRACE_STEP");
        if (!env || *env == '\0') return std::int64_t{0};
        char* end = nullptr;
        errno = 0;
        const long long parsed = std::strtoll(env, &end, 10);
        if (errno != 0 || end == env || *end != '\0' || parsed < 0) {
            throw std::runtime_error(
                "SF_HIGH_ORDER_TRACE_STEP must be a non-negative integer.");
        }
        return static_cast<std::int64_t>(parsed);
    }();
    return value;
}

struct Context {
    std::int64_t step = -1;
    int stage = -1;
    double stageTime = 0.0;
};

inline Context& context() {
    static Context value;
    return value;
}

inline void beginPhysicalStep(std::int64_t step) {
    if (!enabled()) return;
    context() = {step, -1, 0.0};
}

inline void beginStage(std::int64_t step, double stageTime) {
    if (!enabled()) return;
    Context& value = context();
    if (value.step != step) value = {step, -1, 0.0};
    ++value.stage;
    value.stageTime = stageTime;
}

inline bool activeFor(std::int64_t step) {
    return enabled() && step == selectedStep();
}

inline std::ostream& printPrefix(std::ostream& output) {
    output << "[SF TRACE]";
    const Context& value = context();
    if (value.step >= 0) output << " step=" << value.step;
    if (value.stage >= 0) {
        output << " stage=" << value.stage
               << " stage-time=" << std::setprecision(17) << value.stageTime;
    }
    return output << ' ';
}

struct Statistics {
    std::size_t count = 0;
    double sum = 0.0;
    double l1 = 0.0;
    double l2 = 0.0;
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    double checksum = 0.0;

    void add(double value, std::size_t index) {
        ++count;
        sum += value;
        l1 += std::abs(value);
        l2 += value * value;
        minimum = std::min(minimum, value);
        maximum = std::max(maximum, value);
        checksum += static_cast<double>(index + 1) * value;
    }
};

inline void printStatistics(const char* label, int component,
                            const Statistics& values) {
    if (!values.count) {
        printPrefix(std::cout)<<label<<" component="<<component<<" count=0 (no samples)\n";
        return;
    }
    printPrefix(std::cout << std::setprecision(17))
              << label << " component=" << component
              << " count=" << values.count
              << " sum=" << values.sum
              << " l1=" << values.l1
              << " l2=" << std::sqrt(values.l2)
              << " min=" << values.minimum
              << " max=" << values.maximum
              << " checksum=" << values.checksum << '\n';
}

inline std::ofstream pointOutput(const char* label) {
    static std::size_t sequence=0;
    const std::string path=std::string(std::getenv("SF_HIGH_ORDER_CHECKPOINT_DIR"))+"/flow-"
        +std::to_string(getpid())+"-"+std::to_string(sequence++)+"-"+label+".csv";
    std::ofstream out(path);
    if(!out)throw std::runtime_error("Cannot write flow checkpoint: "+path);
    out<<std::setprecision(17)<<"step,"<<context().step<<",stage,"<<context().stage<<",time,"<<context().stageTime<<'\n';
    return out;
}
inline bool pointEnabled() {return std::getenv("SF_HIGH_ORDER_CHECKPOINT_DIR")!=nullptr;}

inline void conservative(const char* checkpoint,
                         const std::vector<Field*>& fields,
                         bool includeGhost = false) {
    if (!enabled()) return;
    for (std::size_t patch = 0; patch < fields.size(); ++patch) {
        const Field* field = fields[patch];
        if (!field) continue;
        if(pointEnabled()) {
            auto out=pointOutput(checkpoint);out<<"x,y,z,id,owner,flag,boundary,interior,communicationHalo";
            for(int v=0;v<field->NVar();++v)out<<",Q"<<v;out<<'\n';
            const int ng=field->NG();
            const int lower=includeGhost?0:ng;
            for(int k=lower;k<(includeGhost?field->MZ():ng+field->NZ());++k)
                for(int j=lower;j<(includeGhost?field->MY():ng+field->NY());++j)
                    for(int i=lower;i<(includeGhost?field->MX():ng+field->NX());++i) {
                const bool interior=i>=ng && i<ng+field->NX() && j>=ng && j<ng+field->NY() && k>=ng && k<ng+field->NZ();
                out<<field->X(i,j,k)<<','<<field->Y(i,j,k)<<','<<field->Z(i,j,k)<<','<<field->globalDofId(i,j,k)<<','
                   <<field->isGlobalDofOwner(i,j,k)<<','<<field->CellFlag(i,j,k)<<','<<field->isSolverBoundaryPoint(i,j,k)<<','<<interior<<','<<field->isCommunicationHalo(i,j,k);
                for(int v=0;v<field->NVar();++v)out<<','<<(*field)(i,j,k,v);out<<'\n';
            }
        }
        std::vector<Statistics> q(static_cast<std::size_t>(field->NVar()));
        Statistics pressure;
        std::vector<Statistics> ghostQ(static_cast<std::size_t>(field->NVar()));
        Statistics ghostPressure;
        const auto add = [&](int i, int j, int k) {
            const std::size_t point = static_cast<std::size_t>(field->getIdx(i, j, k));
            for (int v = 0; v < field->NVar(); ++v) {
                q[static_cast<std::size_t>(v)].add((*field)(i, j, k, v), point);
            }
            pressure.add(field->thermodynamicState(i, j, k).pressure, point);
        };
        if (includeGhost) {
            for (int k = 0; k < field->MZ(); ++k)
                for (int j = 0; j < field->MY(); ++j)
                    for (int i = 0; i < field->MX(); ++i) {
                        add(i, j, k);
                        if (i < field->NG() || i >= field->MX() - field->NG()
                            || j < field->NG() || j >= field->MY() - field->NG()
                            || k < field->NG() || k >= field->MZ() - field->NG()) {
                            const std::size_t point = static_cast<std::size_t>(
                                field->getIdx(i, j, k));
                            for (int v = 0; v < field->NVar(); ++v) {
                                ghostQ[static_cast<std::size_t>(v)].add(
                                    (*field)(i, j, k, v), point);
                            }
                            ghostPressure.add(
                                field->thermodynamicState(i, j, k).pressure, point);
                        }
                    }
        } else {
            Math::forFluidInterior(*field, add);
        }
        printPrefix(std::cout) << checkpoint << " patch=" << patch
                  << " field=" << static_cast<const void*>(field)
                  << " region=" << (includeGhost ? "storage" : "interior") << '\n';
        for (int v = 0; v < field->NVar(); ++v) {
            printStatistics("Q", v, q[static_cast<std::size_t>(v)]);
        }
        printStatistics("pressure", 0, pressure);
        if (includeGhost) {
            for (int v = 0; v < field->NVar(); ++v) {
                printStatistics("ghost-Q", v, ghostQ[static_cast<std::size_t>(v)]);
            }
            printStatistics("ghost-pressure", 0, ghostPressure);
        }
        const int i0 = field->NG();
        const int i1 = field->MX() - field->NG() - 1;
        const int j = field->NG();
        const int k = field->NG();
        printPrefix(std::cout) << checkpoint << " patch=" << patch
                  << " x-samples physical-left=";
        for (int v = 0; v < field->NVar(); ++v) std::cout << (*field)(i0, j, k, v) << ' ';
        std::cout << " physical-right=";
        for (int v = 0; v < field->NVar(); ++v) std::cout << (*field)(i1, j, k, v) << ' ';
        std::cout << " ghost-left=";
        for (int v = 0; v < field->NVar(); ++v) std::cout << (*field)(i0 - 1, j, k, v) << ' ';
        std::cout << " ghost-right=";
        for (int v = 0; v < field->NVar(); ++v) std::cout << (*field)(i1 + 1, j, k, v) << ' ';
        std::cout << '\n';
    }
}

inline void flux(const char* checkpoint, const std::vector<Field*>& fields,
                 const std::vector<PatchWorkspace*>& workspaces) {
    if (!enabled()) return;
    for (std::size_t patch = 0; patch < fields.size(); ++patch) {
        const Field* field = fields[patch];
        const PatchWorkspace* workspace = workspaces[patch];
        if (!field || !workspace) continue;
        const FluxField& flux = workspace->faceFlux;
        if(pointEnabled()) {
            auto out=pointOutput(checkpoint);out<<"dir,x,y,z";
            for(int v=0;v<flux.variableCount();++v)out<<",F"<<v;out<<'\n';
            const int ng=field->NG();
            for(int d=0;d<3;++d)for(int k=ng;k<ng+field->NZ();++k)for(int j=ng;j<ng+field->NY();++j)for(int i=ng;i<ng+field->NX();++i) {
                out<<d<<','<<field->X(i,j,k)<<','<<field->Y(i,j,k)<<','<<field->Z(i,j,k);
                auto face=static_cast<std::size_t>(d)*field->TotalSize()+field->getIdx(i,j,k);
                for(int v=0;v<flux.variableCount();++v)out<<','<<flux(face,v);out<<'\n';
            }
        }
        printPrefix(std::cout) << checkpoint << " patch=" << patch
                  << " faces=" << flux.faceCount() << " nVar=" << flux.variableCount() << '\n';
        for (int dir = 0; dir < 3; ++dir) {
            for (int v = 0; v < flux.variableCount(); ++v) {
                Statistics values;
                for (int cell = 0; cell < field->TotalSize(); ++cell) {
                    const std::size_t face = static_cast<std::size_t>(dir)
                        * static_cast<std::size_t>(field->TotalSize())
                        + static_cast<std::size_t>(cell);
                    values.add(flux(face, v), static_cast<std::size_t>(cell));
                }
                printStatistics(dir == 0 ? "flux-XI" : dir == 1 ? "flux-ETA" : "flux-ZETA",
                                v, values);
            }
        }
        const int j = field->NG();
        const int k = field->NG();
        const int faces[] = {field->NG(), field->NG() + field->NX() / 2 - 1,
                             field->NG() + field->NX() / 2,
                             field->NG() + field->NX() / 2 + 1};
        for (int i : faces) {
            const std::size_t face = static_cast<std::size_t>(field->getIdx(i, j, k));
            printPrefix(std::cout) << checkpoint << " patch=" << patch
                      << " fixed-face=XI(" << i << ',' << j << ',' << k << ") F=";
            for (int v = 0; v < flux.variableCount(); ++v) std::cout << flux(face, v) << ' ';
            std::cout << '\n';
        }
    }
}

inline void residual(const char* checkpoint, const std::vector<Field*>& fields,
                     const std::vector<PatchWorkspace*>& workspaces,
                     bool local, bool global) {
    if (!enabled()) return;
    for (std::size_t patch = 0; patch < fields.size(); ++patch) {
        const Field* field = fields[patch];
        const PatchWorkspace* workspace = workspaces[patch];
        if (!field || !workspace) continue;
        const Residual& residual = workspace->residual;
        if(pointEnabled()) {
            auto out=pointOutput(checkpoint);out<<"x,y,z,id,owner,hasGlobal";
            for(int v=0;v<field->NVar();++v)out<<",RX"<<v<<",RY"<<v<<",RZ"<<v;
            if(residual.hasBoundaryFlux())for(int v=0;v<field->NVar();++v)out<<",Rwall"<<v;
            if(local)for(int v=0;v<field->NVar();++v)out<<",RL"<<v;
            if(global)for(int v=0;v<field->NVar();++v)out<<",RG"<<v;
            out<<'\n';
            Math::forFluidInterior(*field,[&](int i,int j,int k) {
                const bool hasGlobal=residual.hasGlobal(i,j,k);
                out<<field->X(i,j,k)<<','<<field->Y(i,j,k)<<','<<field->Z(i,j,k)<<','
                   <<field->globalDofId(i,j,k)<<','<<field->isGlobalDofOwner(i,j,k)<<','<<hasGlobal;
                for(int v=0;v<field->NVar();++v)out<<','<<residual.x(i,j,k,v)<<','<<residual.y(i,j,k,v)<<','<<residual.z(i,j,k,v);
                if(residual.hasBoundaryFlux())for(int v=0;v<field->NVar();++v)out<<','<<residual.boundaryFlux(i,j,k,v);
                if(local)for(int v=0;v<field->NVar();++v)out<<','<<residual.local(i,j,k,v);
                if(global)for(int v=0;v<field->NVar();++v)out<<','<<(hasGlobal?residual.global(i,j,k,v):0.);
                out<<'\n';
            });
        }
        std::vector<Statistics> x(static_cast<std::size_t>(field->NVar()));
        std::vector<Statistics> y(static_cast<std::size_t>(field->NVar()));
        std::vector<Statistics> z(static_cast<std::size_t>(field->NVar()));
        std::vector<Statistics> wall(static_cast<std::size_t>(field->NVar()));
        std::vector<Statistics> localValues(static_cast<std::size_t>(field->NVar()));
        std::vector<Statistics> globalValues(static_cast<std::size_t>(field->NVar()));
        std::size_t globalMask = 0;
        Math::forFluidInterior(*field, [&](int i, int j, int k) {
            const std::size_t point = static_cast<std::size_t>(field->getIdx(i, j, k));
            for (int v = 0; v < field->NVar(); ++v) {
                x[static_cast<std::size_t>(v)].add(residual.x(i, j, k, v), point);
                y[static_cast<std::size_t>(v)].add(residual.y(i, j, k, v), point);
                z[static_cast<std::size_t>(v)].add(residual.z(i, j, k, v), point);
                if (residual.hasBoundaryFlux()) wall[v].add(residual.boundaryFlux(i,j,k,v),point);
                if (local) localValues[static_cast<std::size_t>(v)].add(
                    residual.local(i, j, k, v), point);
                if (global && residual.hasGlobal(i, j, k)) {
                    globalValues[static_cast<std::size_t>(v)].add(
                        residual.global(i, j, k, v), point);
                }
            }
            if (global && residual.hasGlobal(i, j, k)) ++globalMask;
        });
        std::cout << "[SF TRACE] " << checkpoint << " patch=" << patch << '\n';
        for (int v = 0; v < field->NVar(); ++v) {
            if (residual.hasBoundaryFlux()) printStatistics("residual-wall",v,wall[v]);
            printStatistics("residual-XI", v, x[static_cast<std::size_t>(v)]);
            printStatistics("residual-ETA", v, y[static_cast<std::size_t>(v)]);
            printStatistics("residual-ZETA", v, z[static_cast<std::size_t>(v)]);
            if (local) printStatistics("residual-local", v, localValues[static_cast<std::size_t>(v)]);
            if (global) printStatistics("residual-global", v, globalValues[static_cast<std::size_t>(v)]);
        }
        if (global) std::cout << "[SF TRACE] " << checkpoint << " patch=" << patch
                              << " globalMask=" << globalMask << '\n';
        const int j = field->NG();
        const int k = field->NG();
        const int cells[] = {field->NG(), field->NG() + field->NX() / 2 - 1,
                             field->NG() + field->NX() / 2,
                             field->NG() + field->NX() / 2 + 1};
        for (int i : cells) {
            printPrefix(std::cout) << checkpoint << " patch=" << patch
                      << " fixed-cell=(" << i << ',' << j << ',' << k << ")"
                      << " residual=";
            for (int v = 0; v < field->NVar(); ++v) {
                std::cout << '[' << residual.x(i, j, k, v) << ','
                          << residual.y(i, j, k, v) << ','
                          << residual.z(i, j, k, v) << ']';
            }
            std::cout << '\n';
        }
        if (global) {
            std::size_t reported = 0;
            Math::forFluidInterior(*field, [&](int i, int j, int k) {
                if (reported == 4 || !residual.hasGlobal(i, j, k)
                    || field->globalDofId(i, j, k) < 0) return;
                printPrefix(std::cout) << checkpoint << " patch=" << patch
                          << " GlobalDofId=" << field->globalDofId(i, j, k)
                          << " owner-rank=" << field->globalDofOwnerRank(i, j, k)
                          << " local=";
                for (int v = 0; v < field->NVar(); ++v) {
                    std::cout << residual.local(i, j, k, v) << ' ';
                }
                std::cout << " global=";
                for (int v = 0; v < field->NVar(); ++v) {
                    std::cout << residual.global(i, j, k, v) << ' ';
                }
                std::cout << '\n';
                ++reported;
            });
        }
    }
}

struct ZeroStatistics {
    std::size_t count = 0;
    std::size_t nonZeroCount = 0;
    double l1 = 0.0;
    double linf = 0.0;
    bool hasFirstNonZero = false;
    std::string firstLocation;
    double firstValue = 0.0;

    void add(double value, std::string location) {
        ++count;
        const double magnitude = std::abs(value);
        l1 += magnitude;
        linf = std::max(linf, magnitude);
        if (value == 0.0) return;
        ++nonZeroCount;
        if (!hasFirstNonZero) {
            hasFirstNonZero = true;
            firstLocation = std::move(location);
            firstValue = value;
        }
    }
};

inline void printZeroStatistics(const char* storage, const ZeroStatistics& values) {
    printPrefix(std::cout << std::setprecision(17))
        << "workspace-after-clear " << storage
        << " count=" << values.count
        << " l1=" << values.l1
        << " linf=" << values.linf
        << " non-zero-count=" << values.nonZeroCount;
    if (values.hasFirstNonZero) {
        std::cout << " first-non-zero=" << values.firstLocation
                  << " value=" << values.firstValue;
    }
    std::cout << '\n';
}

/// Flux/Residual are scratch storage.  A non-zero value immediately after
/// System::begin means a stale stage can enter the next numerical assembly.
inline void workspaceAfterClear(const Field& field,
                                const PatchWorkspace& workspace,
                                std::size_t patch) {
    if (!enabled()) return;

    const FluxField& flux = workspace.faceFlux;
    const Residual& residual = workspace.residual;
    ZeroStatistics fluxValues;
    ZeroStatistics residualValues;
    for (std::size_t face = 0; face < flux.faceCount(); ++face) {
        for (int variable = 0; variable < flux.variableCount(); ++variable) {
            fluxValues.add(flux(face, variable),
                "face=" + std::to_string(face)
                + ",component=" + std::to_string(variable));
        }
    }
    for (int k = 0; k < field.MZ(); ++k) {
        for (int j = 0; j < field.MY(); ++j) {
            for (int i = 0; i < field.MX(); ++i) {
                const std::string point = "cell=(" + std::to_string(i) + ','
                    + std::to_string(j) + ',' + std::to_string(k) + ')';
                if (residual.hasGlobal(i, j, k)) {
                    residualValues.add(1.0, point + ",global-mask");
                }
                for (int variable = 0; variable < field.NVar(); ++variable) {
                    const std::string component = ",component="
                        + std::to_string(variable);
                    residualValues.add(residual.x(i, j, k, variable),
                        point + ",XI" + component);
                    residualValues.add(residual.y(i, j, k, variable),
                        point + ",ETA" + component);
                    residualValues.add(residual.z(i, j, k, variable),
                        point + ",ZETA" + component);
                    if (residual.hasBoundaryFlux())
                        residualValues.add(residual.boundaryFlux(i,j,k,variable),point+",boundaryFlux"+component);
                    residualValues.add(residual.source(i, j, k, variable),
                        point + ",source" + component);
                    residualValues.add(residual.local(i, j, k, variable),
                        point + ",local" + component);
                    if (residual.hasGlobal(i, j, k)) {
                        residualValues.add(residual.global(i, j, k, variable),
                            point + ",global" + component);
                    }
                }
            }
        }
    }
    printPrefix(std::cout) << "workspace-after-clear patch=" << patch
        << " field=" << static_cast<const void*>(&field)
        << " workspace=" << static_cast<const void*>(&workspace)
        << " flux=" << static_cast<const void*>(&flux)
        << " residual=" << static_cast<const void*>(&residual) << '\n';
    printZeroStatistics("FluxField", fluxValues);
    printZeroStatistics("Residual", residualValues);
    if (fluxValues.nonZeroCount != 0 || residualValues.nonZeroCount != 0) {
        std::ostringstream message;
        message << "Workspace clear invariant failed at step=" << context().step
                << ", stage=" << context().stage
                << ", patch=" << patch
                << ", field=" << static_cast<const void*>(&field)
                << ", workspace=" << static_cast<const void*>(&workspace)
                << ", flux=" << static_cast<const void*>(&flux)
                << ", residual=" << static_cast<const void*>(&residual)
                << "; FluxField nonZeroCount=" << fluxValues.nonZeroCount
                << ", Residual nonZeroCount=" << residualValues.nonZeroCount;
        if (fluxValues.hasFirstNonZero) {
            message << ", first FluxField entry=" << fluxValues.firstLocation
                    << " value=" << fluxValues.firstValue;
        }
        if (residualValues.hasFirstNonZero) {
            message << ", first Residual entry=" << residualValues.firstLocation
                    << " value=" << residualValues.firstValue;
        }
        throw std::runtime_error(message.str());
    }
}

inline void gamma(const Physics::FluidStateModel::Model& equations) {
    if (!enabled()) return;
    const auto equationGamma = equations.perfectGasGamma();
    printPrefix(std::cout << std::setprecision(17))
              << "thermodynamics bound-model-gamma=" << (equationGamma ? *equationGamma : -1.0)
              << " equation-gamma=" << (equationGamma ? *equationGamma : -1.0)
              << " selected-divDispatch-gamma="
              << (equationGamma ? *equationGamma : -1.0) << '\n';
}

} // namespace SF::SolverAlgorithm::HighOrderTrace
