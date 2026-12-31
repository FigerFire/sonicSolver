/// @file
/// @brief 主窗口选择当前工作区，并向其转交场景、设置和可视化事件。

#include "SF_mainWindow.h"

#include <QStackedWidget>
#include <QTabBar>
#include <QTreeWidget>

#include <utility>

namespace SF::GUI {

WorkspacePage* MainWindow::workspace(WorkspaceKind kind) const
{
    for (auto* page : pages_) {
        if (page->kind() == kind) return page;
    }
    return nullptr;
}

SettingPage* MainWindow::setting() const
{
    return dynamic_cast<SettingPage*>(workspace(WorkspaceKind::Setting));
}

void MainWindow::setSolverInspection(const ::SF::Application::CaseInspection& inspection)
{
    if (auto* solver = workspace(WorkspaceKind::Solver)) solver->setInspection(inspection);
}

void MainWindow::updateSolverLock()
{
    if (auto* solver = workspace(WorkspaceKind::Solver)) solver->setLocked(!customSolver_ || solverRunning_);
}

void MainWindow::showWorkspace(WorkspaceKind kind)
{
    const auto index = pages_.indexOf(workspace(kind));
    if (index >= 0) workspaceModes_->setCurrentIndex(index);
}

void MainWindow::setWorkspaceMode(int index)
{
    if (index < 0 || index >= pages_.size()) return;
    if (activePage_) activePage_->setActive(false);
    activePage_ = pages_.at(index);
    viewerStack_->setCurrentIndex(index);
    sidebarPages_->setCurrentIndex(index);
    sidebarPages_->setVisible(sidebarPages_->currentWidget()->sizePolicy().verticalPolicy()
                              != QSizePolicy::Ignored);
    filterWorkspaceModules();
    activePage_->setActive(true);
}

void MainWindow::filterWorkspaceModules()
{
    if (!activePage_) return;
    auto* selectedRoot = configTree_->currentItem();
    while (selectedRoot && selectedRoot->parent()) selectedRoot = selectedRoot->parent();
    bool hasVisibleModule = false;
    for (int i = 0; i < configTree_->topLevelItemCount(); ++i) {
        auto* root = configTree_->topLevelItem(i);
        const auto& module = modules_.at(root->data(0, ModuleRole).toInt());
        const auto* header = module.documentIndex < 0 ? nullptr
            : &documents_.at(module.documentIndex).entries().front();
        const bool visible = activePage_->showsModule(module, header);
        if (!visible && root == selectedRoot) {
            // Cocoa can resolve selected cells while rebuilding accessibility rows.
            configTree_->clearSelection();
            configTree_->setCurrentItem(nullptr);
        }
        root->setHidden(!visible);
        hasVisibleModule |= visible;
    }
    configTree_->setVisible(hasVisibleModule);
}

void MainWindow::setSceneInputs(const QString& generation, const QStringList& meshes, const QString& results)
{
    const WorkspaceSceneInputs inputs{generation, meshes, results};
    for (auto* page : pages_) page->setSceneInputs(inputs);
}

void MainWindow::showGeometryView()
{
    showWorkspace(WorkspaceKind::Geometry);
}

void MainWindow::showVisualizationView()
{
    showWorkspace(WorkspaceKind::Mesh);
}

void MainWindow::showSettingView()
{
    if (auto* page = setting()) {
        page->showMesh();
        showWorkspace(WorkspaceKind::Setting);
    }
}

void MainWindow::showOutputModule()
{
    if (auto* page = setting()) {
        page->showLatestResult();
        showWorkspace(WorkspaceKind::Setting);
        focusModule(ProjectModuleKind::Output);
    }
}

bool MainWindow::loadSettingModel(const QString& path, QString* error)
{
    if (auto* page = setting()) {
        showWorkspace(WorkspaceKind::Setting);
        return page->loadModel(path, error);
    }
    return false;
}

bool MainWindow::loadVisualization(const QString& path, QString* error, bool activate)
{
    if (auto* page = setting()) {
        if (activate) showWorkspace(WorkspaceKind::Setting);
        return page->loadResult(path, error, activate);
    }
    if (error) *error = QStringLiteral("此应用未包含 Setting 后处理。");
    return false;
}

void MainWindow::refreshVisualization()
{
    if (auto* page = setting()) page->refreshResult();
}

void MainWindow::setVisualizationLoadedHandler(std::function<void(const QString&)> handler)
{
    if (auto* page = setting()) page->setLoadedHandler(std::move(handler));
}

bool MainWindow::vtkAvailable() const
{
    for (auto* page : pages_) if (page->vtkAvailable()) return true;
    return false;
}

} // namespace SF::GUI
