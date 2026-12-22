/// @file
/// @brief 让几何页与网格页分别显示和编辑同一份已注册的网格定义。
///
/// @par 接口约定
/// 编辑页面读取当前项目文档和选择。对几何定义的修改需经项目编辑入口提交；视口选择和高亮本身不改变求解网格。

#pragma once

#include "SF_workspacePage.h"

class QComboBox;
class QPushButton;

namespace SF::GUI {

class BlockMeshWorkspace;
class VTKView;
class SketchWorkspace;

/// @brief Geometry and Mesh instantiate separate canvases over the same registered generation.
class BlockPage final : public WorkspacePage {
public:
    explicit BlockPage(WorkspaceKind kind);
    bool showsModule(const ProjectModule&, const ConfigEntry* header) const override;
    QWidget* createSidebar(QWidget* parent) override;
    void setDocuments(const QVector<ConfigDocument>& documents) override;
    void setSceneInputs(const WorkspaceSceneInputs& inputs) override;
    void setActive(bool active) override;
    void setProcessRunning(bool running) override;
    void resetCase() override;
    bool vtkAvailable() const override;

private:
    void refresh();
    void updateHighlight();
    bool active_ = false;
    bool dirty_ = true;
    QString generation_;
    int selectedBlock_ = -1;
    int selectedSide_ = -1;
    int selectedAxis_ = -1;
    QStringList meshFiles_;
    QComboBox* meshSource_ = nullptr;
    QPushButton* generateMesh_ = nullptr;
    bool processRunning_ = false;
    BlockMeshWorkspace* editor_ = nullptr;
    VTKView* viewer_;
    SketchWorkspace* sketch_ = nullptr;
};

} // namespace SF::GUI
