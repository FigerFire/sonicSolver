/// @file
/// @brief 在既有应用配置与算例描述之间转换输入数据。
///
/// @par 接口约定
/// 这些接口用于兼容输入。文本、读取位置及默认值由调用者提供；解析结果交还配置层。能读入某个名称不能证明相应的数值方法已经接通。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once
#include <string>
#include <vector>
#include <optional>
#include <map>
#include "core/model/SF_model.h"
#include "SF_valueTypes.h"
#include "SF_multiphase.h"
#include "SF_config.h"
#include "SF_caseConfig.h"

// 前向声明 (避免循环依赖 SF_IO ↔ SF_meshGen)
namespace SF { struct MeshParameters; }

namespace SF {

/// @brief 原生 case 的 typed section 集合。
///
/// 每个 slot 对应一个已声明的语义对象（solvers/*.yaml、models/*.yaml）。
/// 这里不构造 controlDict / outputDict / solverProperties / fvSchemes /
/// fvSolution / constant/* 形状的中间字典：那些名字只描述 OpenFOAM 的磁盘
/// 布局而不是数值语义，把它们当作解码入口会重新引入一层翻译。
struct NativeCaseSections {
    Model::Parameters runtime{Model::Parameters::object()};
    Model::Parameters output{Model::Parameters::object()};
    Model::Parameters parallel{Model::Parameters::object()};
    Model::Parameters algorithm{Model::Parameters::object()};
    Model::Parameters wallDistance{Model::Parameters::object()};
    Model::Parameters numerics{Model::Parameters::object()};
    Model::Parameters thermoDynamics{Model::Parameters::object()};
    std::optional<Model::Parameters> thermal, immiscible, particles, electromagnetics, axialMagnetics, planarFaces;
    std::optional<FDM::LinearSolverConfig> magneticLinear; ///< 轴向磁矢势的独立代数行配置。
    std::optional<FDM::LinearSolverConfig> selfFieldLinear; ///< 三维面磁矢势的均值和半差投影。
    std::optional<FDM::LinearSolverConfig> heatConductionLinear; ///< 给定导体内体焦耳热驱动的稳态温度约束。
    std::optional<FDM::LinearSolverConfig> electricLinear; ///< 由同一个线性配置解码器读取，随后交给电势约束。
    Model::Parameters turbulence{Model::Parameters::object()};
    Model::Parameters ibm{Model::Parameters::object()};
    Model::Parameters gravity{Model::Parameters::object()};
    Model::Parameters mrf{Model::Parameters::object()};
    Model::Parameters wallHeat{Model::Parameters::object()};
    /// field 的语义名字就是它的解码入口。`boundaries` 已按 mesh patch set
    /// 展开 `default`，因此解码阶段不再做目录名或文件路径推断。
    std::vector<Model::FieldDescriptor> fields;

    bool hasParallel = false;
    bool hasThermoDynamics = false;
    bool hasTurbulence = false;
    std::string ibmSource, numericsSource;
    Model::Parameters ilw{Model::Parameters::object()};
    bool hasIlw=false;
    bool hasIbm = false;
    bool hasGravity = false;
    bool hasMrf = false;
    bool hasWallHeat = false;

    /// @brief 按语义名字查 field；未声明返回 nullptr。
    const Model::FieldDescriptor* field(const std::string& name) const {
        for (const auto& f : fields) {
            if (f.name == name) return &f;
        }
        return nullptr;
    }
};

/// @brief 原生 case reader facade。
///
/// 只负责把已解析的原生语义对象绑定成 CaseConfig；网格加载和结果输出由
/// 独立模块负责。绑定过程不产生第二套文档形状的 authority。
class CaseAdapter {
public:
    explicit CaseAdapter(const std::string& caseFilePath);

    /// @brief 将原生语义对象直接绑定成 CaseConfig。
    CaseConfig build(const Model::Description& description);
    /// @brief 已绑定的 typed section 集合。
    ///
    /// OWNERSHIP: 只读观察入口，供 explain 与回归测试确认"语义对象 -> typed
    /// section"是直接映射；它不构成第二份配置 authority。
    const NativeCaseSections& sections() const { return sections_; }
    bool fileExists(const std::string& path) const;
    bool isDirectoryPath(const std::string& path) const;

    // ── 初始化 (解析 case 目录, 但不立即加载网格/大文件) ──
    /// @brief 从 build() 存入的 typed section 解码完整强类型配置。
    /// @return 成功时返回 CaseConfig；输入缺失时返回 std::nullopt。
    std::optional<CaseConfig> decodeNativeCase();

private:
    NativeCaseSections sections_;
    std::string caseFilePath_;
    std::string caseDir_;
    std::string caseName_;
    std::string jobName_;       ///< 来自 `#job` 词条, 用于PVD/VTM/VTS文件命名
    std::string outputDir_;
    /// mesh generator 的相对路径；由 mesh/mesh.yaml 的 generator 提供。
    std::shared_ptr<const MeshParameters> meshParameters_;

    std::vector<std::string> meshFiles_;
    std::vector<std::string> ibmGeometryFiles_;
    std::vector<WallHeatSetting> wallHeatBoundarySettings_;
    std::vector<BCSetting<double>> temperatureOutputBC_;
    std::vector<BCSetting<double>> densityOutputBC_;
    std::vector<BCSetting<Vector3>> velocityOutputBC_;
    std::vector<BCSetting<double>> pressureOutputBC_;
    bool ibmOutputEnabled_ = false;
    FDM::IBMMethod ibmMethod_ = FDM::IBMMethod::Ghost;
    FDM::IBMForcingConfig ibmForcingConfig_;
    // 独立温度输运沿用现有 thermal 类型的运行时配置槽位。
    Physics::Multiphase::MultiPhaseConfig multiPhaseConfig_;
    CaseConfig caseConfig_;
    bool multiPhaseLoaded_ = false;

    void buildCaseConfig();
    ResultWriterConfig resultWriterConfig() const;
    void decodeNativeSections();
    void decodeRuntimeSection();
    void decodeOutputSection();
    void decodeNumericsSection();
    void decodeParallelSection();
    void decodeAlgorithmSection();
    void decodeThermoDynamicsSection();
    void decodeTurbulenceSection();
    void decodeIBMSection();
    void prepareFields(const std::vector<Model::FieldDescriptor>& fields);
    void decodeFields();
    void decodeTemperatureField(const Model::FieldDescriptor& field);
    void decodeSourceSettings();
    void decodeGravitySection();
    void decodeMRFSection();
    void decodeWallHeatSection();
    void addIBMGeometryFile(const std::string& fileName,
                            bool explicitPath);

};

} // namespace SF
