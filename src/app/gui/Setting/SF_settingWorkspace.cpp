/// @file
/// @brief 将设置页的模型选择、预制和结果视口接到同一工作区。

#include "SF_settingWorkspace.h"

#include "SF_toolbar.h"
#include "SF_VTKView.h"

#include <QComboBox>
#include <QFileInfo>
#include <QInputDialog>
#include <QMessageBox>
#include <QLabel>
#include <QPushButton>
#include <QSignalBlocker>
#include <QVBoxLayout>
#include <yaml-cpp/yaml.h>

#include <utility>

namespace SF::GUI {

SettingWorkspace::SettingWorkspace()
{
    auto* layout = new QVBoxLayout(this);
    layout->setContentsMargins(0, 0, 0, 0);
    view_ = new QComboBox(this);
    view_->addItems({QStringLiteral("网格模型"), QStringLiteral("后处理")});
    view_->setAccessibleName(QStringLiteral("Setting 显示内容"));
    layout->addWidget(view_, 0, Qt::AlignLeft);
    toolbar_ = new ViewerToolbar(this);
    layout->addWidget(toolbar_);
    sceneStatus_ = new QLabel(this);
    sceneStatus_->setWordWrap(true);
    sceneStatus_->hide();
    layout->addWidget(sceneStatus_);
    viewer_ = new VTKView(toolbar_, this);
    layout->addWidget(viewer_, 1);
    connect(view_, qOverload<int>(&QComboBox::currentIndexChanged),
            this, [this] { refresh(); });
    connect(viewer_, &VTKView::statusMessage, this, &WorkspacePage::logMessage);
}

bool SettingWorkspace::showsModule(const ProjectModule& module, const ConfigEntry* header) const
{
    if (!header) return module.kind == ProjectModuleKind::Output;
    return header->section != "mesh" && (header->section != "solver"
        || header->sectionLabel == "algorithm" || header->sectionLabel == "equations");
}

QWidget* SettingWorkspace::createSidebar(QWidget* parent)
{
    auto* panel = new QWidget(parent);
    auto* layout = new QVBoxLayout(panel);
    layout->setContentsMargins(0, 0, 0, 0);
    auto* initialise = new QPushButton(QStringLiteral("填充缺失的默认设置"), panel);
    layout->addWidget(initialise);
    connect(initialise, &QPushButton::clicked, this, &WorkspacePage::defaultSettingsRequested);
    if (solverEditingAvailable_) {
        composition_ = new QComboBox(panel);
        composition_->addItems({QStringLiteral("预制模型 / 算法（锁定 Solver）"),
                                QStringLiteral("自定义四轴（允许编辑 Solver）")});
        layout->addWidget(composition_);
        connect(composition_, qOverload<int>(&QComboBox::activated), this, [this](int index) {
            if (index == 0) emit defaultSettingsRequested();
            emit customSolverRequested(index == 1);
        });
    }
    return panel;
}

void SettingWorkspace::setSolverEditingAvailable(bool available)
{
    solverEditingAvailable_ = available;
}

void SettingWorkspace::lockSolver()
{
    if (composition_) composition_->setCurrentIndex(0);
    emit customSolverRequested(false);
}

bool SettingWorkspace::editDocument(int document, int entry, const ConfigDocument& config)
{
    const auto& header = config.entries().at(entry);
    if (header.section != "solver") return false;

    bool accepted = false;
    try {
        auto node = YAML::Load(header.value.toStdString());
        if (header.sectionLabel == "equations") {
            const auto preset = QInputDialog::getItem(this, QStringLiteral("预制方程"),
                QStringLiteral("基础方程"), {"Continuity + Momentum + Energy", "Continuity + Momentum"},
                0, false, &accepted);
            if (!accepted) return true;
            for (auto field : node) {
                const auto key = field.first.as<std::string>();
                if (key != "SonicFile" && key != "Continuity" && key != "Momentum" && key != "Energy")
                    throw std::runtime_error("该文档包含自定义 WHAT，请在 Solver 编辑。");
                if (key != "SonicFile" && (!field.second.IsScalar() || field.second.Scalar() != "default"))
                    throw std::runtime_error("预制选择无法覆盖已有的显式方程声明。");
            }
            node["Continuity"] = "default";
            node["Momentum"] = "default";
            if (preset.contains("Energy")) node["Energy"] = "default";
            else node.remove("Energy");
        } else if (header.sectionLabel == "algorithm") {
            const auto choice = QInputDialog::getItem(this, QStringLiteral("预制算法"),
                QStringLiteral("算法"), {"Explicit", "SIMPLE", "PISO", "PIMPLE"}, 0, false, &accepted);
            if (!accepted) return true;
            node["algorithm"] = choice.toStdString();
        } else {
            return true;
        }
        lockSolver();
        emit documentEdited(document, entry, QString::fromStdString(YAML::Dump(node)));
    } catch (const std::exception& error) {
        QMessageBox::warning(this, QStringLiteral("预制配置"), QString::fromUtf8(error.what()));
    }
    return true;
}

void SettingWorkspace::setSceneInputs(const WorkspaceSceneInputs& inputs)
{
    const bool resultsChanged = inputs_.results != inputs.results;
    if (resultsChanged) selectedResult_.clear();
    modelOverride_.clear();
    inputs_ = inputs;
    if (resultsChanged || view_->currentIndex() == MeshModel) refresh();
}

void SettingWorkspace::setActive(bool active)
{
    if (active_ == active) return;
    active_ = active;
    if (active_) {
        refresh();
    } else {
        viewer_->watchResultDirectory({});
        viewer_->clearScene();
    }
}

void SettingWorkspace::resetCase()
{
    inputs_ = {};
    modelOverride_.clear();
    selectedResult_.clear();
    lockSolver();
    showMesh();
}

bool SettingWorkspace::vtkAvailable() const
{
    return viewer_->vtkAvailable();
}

void SettingWorkspace::showMesh()
{
    const QSignalBlocker blocker(view_);
    view_->setCurrentIndex(MeshModel);
    refresh();
}

void SettingWorkspace::showLatestResult()
{
    selectedResult_.clear();
    const QSignalBlocker blocker(view_);
    view_->setCurrentIndex(PostProcessing);
    refresh();
}

bool SettingWorkspace::loadModel(const QString& path, QString* error)
{
    modelOverride_ = path;
    const QSignalBlocker blocker(view_);
    view_->setCurrentIndex(MeshModel);
    return refresh(error);
}

bool SettingWorkspace::loadResult(const QString& path, QString* error, bool activate)
{
    selectedResult_ = path;
    if (!activate && (!active_ || view_->currentIndex() != PostProcessing)) return true;
    const QSignalBlocker blocker(view_);
    view_->setCurrentIndex(PostProcessing);
    return refresh(error);
}

void SettingWorkspace::refreshResult()
{
    if (active_ && view_->currentIndex() == PostProcessing) viewer_->refreshResult();
}

void SettingWorkspace::setLoadedHandler(std::function<void(const QString&)> handler)
{
    viewer_->setVisualizationLoadedHandler(std::move(handler));
}

bool SettingWorkspace::refresh(QString* error)
{
    if (!active_) return true;
    viewer_->watchResultDirectory({});
    viewer_->clearScene();

    sceneStatus_->hide();
    QString detail;
    bool success = true;
    if (view_->currentIndex() == MeshModel) {
        toolbar_->setWorkspaceMode(ViewerWorkspaceMode::Mesh);
        if (!modelOverride_.isEmpty()) {
            success = viewer_->loadMeshModel({modelOverride_}, &detail);
        } else if (inputs_.hasRegisteredMesh()) {
            success = viewer_->loadMeshModel(inputs_.meshes, &detail);
        } else if (!inputs_.generation.isEmpty() || !inputs_.meshes.isEmpty()) {
            sceneStatus_->setText(QStringLiteral("尚无可显示的已注册网格。请在 Mesh 中生成或导入网格。"));
            sceneStatus_->show();
        }
        if (!success) {
            sceneStatus_->setText(detail);
            sceneStatus_->show();
        }
    } else {
        toolbar_->setWorkspaceMode(ViewerWorkspaceMode::PostProcessing);
        if (selectedResult_.isEmpty()) {
            viewer_->watchResultDirectory(inputs_.results);
            viewer_->refreshResult();
        } else {
            const QFileInfo file(selectedResult_);
            if (file.suffix().compare("pvd", Qt::CaseInsensitive) == 0
                && file.absolutePath() == QFileInfo(inputs_.results).absoluteFilePath()) {
                viewer_->watchResultDirectory(inputs_.results);
            }
            success = viewer_->loadFile(selectedResult_, &detail);
        }
    }
    if (error) *error = detail;
    else if (!success) emit logMessage(detail);
    return success;
}

} // namespace SF::GUI
