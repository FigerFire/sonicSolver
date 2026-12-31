/// @file
/// @brief 在既有应用配置与算例描述之间转换输入数据。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#include "SF_compatibility.h"
#include "app/application/model/SF_configParser.h"
#include "core/interfaces/SF_log.h"
#include "SF_cellFaceMesh.h"
#include "core/mesh/SF_dimension.h"
#include "SF_meshGen.h"
#include "private/SF_casePath.h"
#include <fstream>
#include <filesystem>
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <regex>
#include <initializer_list>
#include <unordered_map>
#include <sys/stat.h>

namespace SF {

using namespace IOPrivate;

 
// ============================================================
//  构造 & 顶层加载
// ============================================================

CaseAdapter::CaseAdapter(const std::string& caseFilePath) : caseFilePath_(caseFilePath) {
    if (logFromThisProcess()) {
        std::cout << std::string(60, '=') << "\n"
                  << "Welcome To SonicSolver\n"
                  << "*copyright by Li Pengfei*\n"
                  << std::string(60, '=') << "\n";
    }

    const std::string cleanPath = stripTrailingSlash(caseFilePath);
    if (isDirectoryPath(cleanPath)) {
        caseDir_ = cleanPath.empty() ? "." : cleanPath;
        caseName_ = basePathNameNoExtension(caseDir_);
        caseFilePath_ = caseDir_;
    } else {
        // 分离目录和文件名
        size_t sep = cleanPath.find_last_of("/\\");
        if (sep != std::string::npos) {
            caseDir_  = cleanPath.substr(0, sep);
            caseName_ = cleanPath.substr(sep + 1);
        } else {
            caseDir_  = ".";
            caseName_ = cleanPath;
        }
        // 去掉扩展名
        size_t dot = caseName_.find_last_of('.');
        if (dot != std::string::npos) caseName_ = caseName_.substr(0, dot);
    }
}

namespace {
void resolveWallDistance(const Model::Parameters& block,FDM::SolverConfig& solver) {
    auto& c=solver.boundaries.wallDistance;
    auto& ghost=solver.ibm.boundaryReconstruction;
    const bool sst=solver.turbulence.enabled && solver.turbulence.model==FDM::TurbulenceModelKind::kOmegaSST;
    if(block.empty()) {
        if(!sst) return;
        c.patches=solver.turbulence.wallPatches;
        c.physical=!c.patches.empty();
        c.immersed=solver.ibm.enabled;
    } else {
        for(auto it=block.begin();it!=block.end();++it) {
            const auto& key=it.key();
            if(key!="method" && key!="sources" && key!="patches" && key!="fastSweeping")
                throw std::invalid_argument("Unknown wallDistance parameter "+key);
        }
        const auto method=block.at("method").get<std::string>();
        if(method!="exact" && method!="fastSweeping") throw std::invalid_argument("Expected exact or fastSweeping wallDistance");
        c.sweep=method=="fastSweeping";
        for(const auto& source:block.at("sources").get<std::vector<std::string>>()) {
            if(source=="physicalWalls" && !c.physical) c.physical=true;
            else if(source=="immersedWalls" && !c.immersed) c.immersed=true;
            else throw std::invalid_argument("Invalid or duplicate wallDistance source: "+source);
        }
        if(c.physical) c.patches=block.value("patches",solver.turbulence.wallPatches);
        if((c.physical && c.patches.empty()) || (!c.physical && block.contains("patches")))
            throw std::invalid_argument("physicalWalls needs explicit nonempty patches or turbulence walls");
        if(block.contains("fastSweeping")) {
            const auto& options=block.at("fastSweeping");
            if(!c.sweep || !options.is_object()) throw std::invalid_argument("Unexpected fastSweeping options");
            for(auto it=options.begin();it!=options.end();++it) {
                if(it.key()=="tolerance" && it->is_number()) c.tolerance=it->get<double>();
                else if(it.key()=="exactBand" && it->is_number_integer()) c.band=it->get<int>();
                else if(it.key()=="maxIterations" && it->is_number_integer()) c.iterations=it->get<int>();
                else throw std::invalid_argument("Invalid fastSweeping parameter "+it.key());
            }
        }
    }
    if(!c.physical && !c.immersed) throw std::invalid_argument("wallDistance requires wall sources; specify SST walls");
    if(c.immersed && (!solver.ibm.enabled || (!ghost.usesViscousCompatibility() &&
       ghost.method!=FDM::GhostReconstruction::Method::ConstrainedPolynomial)))
        throw std::invalid_argument("immersedWalls needs active no-slip Ghost geometry");
    if(solver.ibm.enabled && !c.immersed)
        throw std::invalid_argument("Shared wallDistance must include active immersedWalls");
    if(c.band<1 || c.iterations<1 || !(c.tolerance>0.) || !std::isfinite(c.tolerance))
        throw std::invalid_argument("Invalid wallDistance band, iterations or tolerance");
    if(c.sweep && c.immersed && ghost.usesViscousCompatibility()) ghost.seedLayers=c.band;
    c.requested=true;
}
}

void CaseAdapter::buildCaseConfig() {
    caseConfig_.caseDir = caseDir_;
    caseConfig_.caseName = caseName_;
    caseConfig_.jobName = jobName_;
    caseConfig_.meshParameters = meshParameters_;
    caseConfig_.meshFiles = meshFiles_;
    caseConfig_.ibmGeometryFiles = ibmGeometryFiles_;
    caseConfig_.multiPhase = multiPhaseConfig_;
    caseConfig_.multiPhaseEnabled = multiPhaseLoaded_;

    // typed solver 配置由 decode*() 逐语义块写入（runtime/numerics/
    // algorithm/turbulence/ILW/IBM/sources/fields）。这里只补齐跨语义块的
    // 派生量，不构造任何"typed → legacy globals → typed"往返。
    FDM::SolverConfig& solver = caseConfig_.solver;
    if (sections_.hasIlw && sections_.ilw.value("enabled",true)) {
        const auto& settings=sections_.ilw;
        for (auto it=settings.begin();it!=settings.end();++it)
            if (it.key()!="enabled" && it.key()!="projectionCoefficient")
                throw std::invalid_argument("Unknown models/ILW parameter "+it.key());
        const auto& value=settings.at("projectionCoefficient");
        if (!value.is_number() || !std::isfinite(value.get<double>()) || value.get<double>()<0.)
            throw std::invalid_argument("ILW projectionCoefficient must be finite and nonnegative");
        const double alpha=value.get<double>();
        solver.ibm.boundaryReconstruction.projectionCoefficient=alpha;
        solver.boundaries.reconstruction.projectionCoefficient=alpha;
        for (auto& patch:solver.boundaries.patchReconstruction)
            patch.second.projectionCoefficient=alpha;
    }
    solver.numerics.startTime = caseConfig_.time.startTime;
    if (solver.ibm.boundaryReconstruction.motion.moving() && caseConfig_.time.startTime!=0.)
        throw std::invalid_argument("Prescribed reference geometry requires startTime=0 until pose restart is supported");
    solver.ibm.method = ibmMethod_;
    if(!caseConfig_.createMesh) resolveWallDistance(sections_.wallDistance,solver);
    solver.ibm.forcing = ibmForcingConfig_;
    // transport 常量解码完成后再投影到消费它的 typed 位置。
    solver.boundaries.thermalDynamicViscosity = solver.numerics.dynamicViscosity;
    solver.boundaries.thermalPrandtl = solver.numerics.prandtl;
    solver.turbulence.laminarDynamicViscosity =
        solver.numerics.dynamicViscosity;
    if (!solver.numerics.termRecipesDeclared) {
        // scheme 选择是 typed authority，recipe 由它派生。
        if (!solver.numerics.recipes.convection || !solver.numerics.recipes.convection->fdWeno())
            solver.numerics.recipes.convection = FDM::builtInConvectionRecipe(
                solver.numerics.convection, solver.numerics.flux);
        solver.numerics.recipes.diffusion = solver.numerics.viscousEnabled
            ? std::optional<FDM::TermRecipe>(
                  FDM::builtInDiffusionRecipe(solver.numerics.viscous))
            : std::nullopt;
    }
    FDM::validateNumericsConfig(solver.numerics);

    caseConfig_.output = resultWriterConfig();
}

ResultWriterConfig CaseAdapter::resultWriterConfig() const {
    ResultWriterConfig config;
    config.caseDir = caseDir_;
    config.caseName = caseName_;
    config.jobName = jobName_;
    config.outputDir = outputDir_;
    config.densityBoundary = densityOutputBC_;
    config.velocityBoundary = velocityOutputBC_;
    config.pressureBoundary = pressureOutputBC_;
    config.temperatureBoundary = temperatureOutputBC_;
    config.ibmOutputEnabled = ibmOutputEnabled_;
    for (const auto& patch : caseConfig_.solver.boundaries.fixedStates)
        config.prescribedStateBoundaries.push_back(patch.name);
    return config;
}

} // namespace SF
