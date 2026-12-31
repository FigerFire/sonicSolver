/// @file SF_caseConfig.cpp
/// @brief 读取单次算例的时间区间、输出与分区设置。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include <algorithm>
#include <array>
#include "app/application/model/SF_bindingParts.h"

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

void CaseAdapter::decodeRuntimeSection() {
    const auto* runtime = &sections_.runtime;
    readOption(runtime, "createMesh", caseConfig_.createMesh);
    auto& time = caseConfig_.time;
    readOption(runtime, "startTime", time.startTime);
    readOption(runtime, "endTime", time.endTime);
    readOption(runtime, "endStep", time.endStep);
    time.endStep = std::max(0, time.endStep);
    readOption(runtime, "CFL", caseConfig_.solver.numerics.cfl);
    readOption(runtime, "maxDeltaT", caseConfig_.solver.numerics.maxDeltaT);
    if(runtime->contains("stepAlignment")) {
        const auto name=optionText(runtime,"stepAlignment");
        if(name==Time::toString(Time::StepAlignment::Clip))
            caseConfig_.solver.numerics.stepAlignment=Time::StepAlignment::Clip;
        else if(name==Time::toString(Time::StepAlignment::BisectTail))
            caseConfig_.solver.numerics.stepAlignment=Time::StepAlignment::BisectTail;
        else throw std::runtime_error("solvers/runtime.yaml stepAlignment requires clip or bisectTail, got "+name);
    }
    readOption(runtime, "writeInitial", caseConfig_.writeInitial);

    const auto control = valueLower(optionText(runtime, "writeControl"));
    if (control != "timestep" && control != "runtime")
        throw std::runtime_error("solvers/runtime.yaml requires writeControl timeStep or runTime.");
    time.writeByStep = control == "timestep";
    if (time.writeByStep) {
        readOption(runtime, "writeInterval", time.writeIntervalSteps);
        time.writeIntervalSteps = std::max(1, time.writeIntervalSteps);
    } else {
        readOption(runtime, "writeInterval", time.writeIntervalTime);
    }
}

void CaseAdapter::decodeOutputSection() {
    jobName_ = optionText(&sections_.output, "jobName");
    outputDir_ = optionText(&sections_.output, "outputDir");
    if (jobName_.empty() || outputDir_.empty())
        throw std::runtime_error("solvers/runtime.yaml output must declare jobName and outputDir.");
}

void CaseAdapter::decodeParallelSection() {
    if (!sections_.hasParallel) return;
    const auto* parallel = &sections_.parallel;
    auto& config = caseConfig_.parallel;
    readOption(parallel, "enabled", config.enabled);
    readOption(parallel, "nProcs", config.processCount);
    std::array<int, 3> split{};
    const auto splitOption = optionToken(parallel, "split");
    if (valueIntegerTriple(splitOption, &split)) {
        config.partitionSplit = split;
        config.automaticPartition = false;
        config.processCount = split[0] * split[1] * split[2];
    } else if (valueLower(optionText(parallel, "split")) == "auto") {
        config.automaticPartition = true;
    }
    readOption(parallel, "haloTolerance", config.haloTolerance);
}

} // namespace SF

/// @brief 读取算例通用设置并准备语义块。


namespace SF::Binding {
using P = Model::Parameters;

void loadCaseSettings(NativeCaseSections& sections, const Model::Description& m) {
    Model::Schema{{{"startTime","number"},{"endTime","number"},{"endStep","integer"},
        {"CFL","number"},{"maxDeltaT","number"},{"stepAlignment","string"},{"writeControl","string",true},
        {"writeInterval","number",true},{"writeInitial","boolean"},{"createMesh","boolean"},
        {"parallel","object"},{"output","object",true}},false}.validate(m.runtime,"runtime.yaml");
    // 每个语义对象直接落到自己的 typed slot；不经过任何磁盘布局名字。
    Model::validateMeshRegistry(m.mesh,"mesh/mesh.yaml");
    sections.runtime=m.runtime;
    sections.output=m.runtime.at("output");
    if(m.runtime.contains("parallel")) { sections.parallel=m.runtime.at("parallel");sections.hasParallel=true; }
    sections.algorithm=m.solver;
}

} // namespace SF::Binding
