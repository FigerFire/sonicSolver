/// @file
/// @brief 定义各 GUI 页面接收文档、场景和激活通知的共同接口。
///
/// @par 接口约定
/// 工作区从控制器接收文档或编译快照，以 Qt 信号报告编辑或操作请求。页面持有的显示对象不能作为运行时方程数据使用。

#pragma once

#include "SF_project.h"

#include <QStringList>
#include <QFileInfo>
#include <algorithm>
#include <QWidget>
#include <functional>

namespace SF::Application { struct CaseInspection; }

namespace SF::GUI {

enum class WorkspaceKind { Geometry, Mesh, Solver, Setting };

/// @brief Paths resolved by the case owner and borrowed by each display page.
struct WorkspaceSceneInputs {
    QString generation;
    QStringList meshes;
    QString results;

    bool hasRegisteredMesh() const {
        return !meshes.isEmpty() && std::all_of(meshes.cbegin(), meshes.cend(),
            [](const QString& path) { return QFileInfo(path).isFile(); });
    }
};

/// @brief A page plugged into either the suite or a single-workspace application.
class WorkspacePage : public QWidget {
    Q_OBJECT
public:
    WorkspacePage(WorkspaceKind kind, const QString& title, QWidget* parent = nullptr)
        : QWidget(parent), kind_(kind), title_(title) {}

    WorkspaceKind kind() const { return kind_; }
    const QString& title() const { return title_; }
    virtual bool showsModule(const ProjectModule& module, const ConfigEntry* header) const = 0;
    virtual QWidget* createSidebar(QWidget*) { return nullptr; }
    virtual void setDocuments(const QVector<ConfigDocument>&) {}
    virtual void setInspection(const ::SF::Application::CaseInspection&) {}
    virtual void setLocked(bool) {}
    virtual void setProcessRunning(bool) {}
    virtual void setSceneInputs(const WorkspaceSceneInputs&) {}
    virtual void setActive(bool) {}
    virtual void resetCase() {}
    virtual bool vtkAvailable() const { return false; }
    virtual bool editDocument(int document, int entry, const ConfigDocument&) { return false; }

signals:
    void documentEdited(int document, int entry, const QString& value);
    void operationRecorded(const QString& command, const QStringList& arguments);
    void logMessage(const QString& message);
    void outputMessage(const QString& message, bool error);
    void sidebarChanged();
    void generateMeshRequested();
    void defaultSettingsRequested();

private:
    WorkspaceKind kind_;
    QString title_;
};

/// @brief Host operations specific to the optional Setting workspace.
class SettingPage : public WorkspacePage {
    Q_OBJECT
public:
    explicit SettingPage(QWidget* parent = nullptr) : WorkspacePage(WorkspaceKind::Setting, "Setting", parent) {}
    virtual void setSolverEditingAvailable(bool available) = 0;
    virtual void showMesh() = 0;
    virtual void showLatestResult() = 0;
    virtual bool loadModel(const QString& path, QString* error) = 0;
    virtual bool loadResult(const QString& path, QString* error, bool activate) = 0;
    virtual void refreshResult() = 0;
    virtual void setLoadedHandler(std::function<void(const QString&)> handler) = 0;

signals:
    void customSolverRequested(bool enabled);
};

} // namespace SF::GUI
