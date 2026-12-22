/// @file
/// @brief 将设置页的模型选择、预制和结果视口接到同一工作区。
///
/// @par 接口约定
/// 工作区从控制器接收文档或编译快照，以 Qt 信号报告编辑或操作请求。页面持有的显示对象不能作为运行时方程数据使用。

#pragma once

#include "SF_workspacePage.h"

class QComboBox;
class QLabel;

namespace SF::GUI {

class ViewerToolbar;
class VTKView;

/// @brief Models, presets and the mesh/result viewport of Setting.
class SettingWorkspace final : public SettingPage {
public:
    SettingWorkspace();
    bool showsModule(const ProjectModule& module, const ConfigEntry* header) const override;
    QWidget* createSidebar(QWidget* parent) override;
    bool editDocument(int document, int entry, const ConfigDocument& config) override;
    void setSolverEditingAvailable(bool available) override;
    void setSceneInputs(const WorkspaceSceneInputs& inputs) override;
    void setActive(bool active) override;
    void resetCase() override;
    bool vtkAvailable() const override;

    void showMesh() override;
    void showLatestResult() override;
    bool loadModel(const QString& path, QString* error) override;
    bool loadResult(const QString& path, QString* error, bool activate) override;
    void refreshResult() override;
    void setLoadedHandler(std::function<void(const QString&)> handler) override;

private:
    enum View { MeshModel, PostProcessing };
    bool refresh(QString* error = nullptr);
    void lockSolver();

    QComboBox* view_;
    QLabel* sceneStatus_;
    QComboBox* composition_ = nullptr;
    ViewerToolbar* toolbar_;
    VTKView* viewer_;
    WorkspaceSceneInputs inputs_;
    QString modelOverride_;
    QString selectedResult_;
    bool active_ = false;
    bool solverEditingAvailable_ = false;
};

} // namespace SF::GUI
