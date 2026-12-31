/// @file SF_GUI.cpp
/// @brief 组装桌面 GUI 窗口及其交互连接。

#include "SF_mainWindow.h"
#include "app/gui/SF_workspaceTheme.h"

#include "SF_hotKey.h"

#include <QAbstractButton>
#include <QAction>
#include <QApplication>
#include <QIcon>
#include <QKeySequence>
#include <QMenu>
#include <QMenuBar>
#include <QPainter>
#include <QProxyStyle>
#include <QStyle>
#include <QStyleOption>
#include <QStackedWidget>
#include <QTabWidget>
#include <QTreeWidget>
#include <utility>

// GUI 控件层总装配文件：资源初始化、模块图标映射、菜单、信号连接和全局样式。
// 左侧配置树实现见 SF_mainWindowTree.cpp。
// 右侧工作区和底部输出实现见 SF_mainWindowLayout.cpp。

/// @brief 初始化 Qt Resource 中的 GUI 图标。
///
/// Qt 的 .qrc 资源在静态库里时，有时需要显式 Q_INIT_RESOURCE，
/// 否则运行时 QIcon(":/sonic/icons/...") 可能找不到图片。
static void initializeGuiResources()
{
    Q_INIT_RESOURCE(SF_resources);
}

namespace SF::GUI {
namespace {

/// @brief 把 QTreeWidget 默认的小三角展开符号改成 STAR-CCM 类似的 +/- 方框。
///
/// QProxyStyle 是 Qt 的“样式代理”。这里只拦截 PE_IndicatorBranch，
/// 也就是树节点左边的展开/收起符号；其他控件仍然交给原始 style 绘制。
class PlusMinusTreeStyle final : public QProxyStyle {
public:
    using QProxyStyle::QProxyStyle;

    void drawPrimitive(PrimitiveElement element,
                       const QStyleOption* option,
                       QPainter* painter,
                       const QWidget* widget = nullptr) const override
    {
        if (element != PE_IndicatorBranch
            || !(option->state & State_Children)) {
            QProxyStyle::drawPrimitive(element, option, painter, widget);
            return;
        }

        const QRect box(option->rect.center().x() - 6,
                        option->rect.center().y() - 6, 12, 12);
        painter->save();
        painter->setRenderHint(QPainter::Antialiasing);
        painter->setPen(QPen(QColor(133, 124, 109), 1.2));
        painter->setBrush(QColor(248, 243, 234));
        painter->drawRoundedRect(box, 2.5, 2.5);
        painter->drawLine(box.left() + 3, box.center().y(),
                          box.right() - 3, box.center().y());
        if (!(option->state & State_Open)) {
            painter->drawLine(box.center().x(), box.top() + 3,
                              box.center().x(), box.bottom() - 3);
        }
        painter->restore();
    }
};


} // namespace

QIcon MainWindow::moduleIcon(ProjectModuleKind kind)
{
    // GUI 图标都通过 src/app/gui/Resources/SF_resources.qrc 统一打包。
    // 这里把业务模块枚举映射到稳定的 :/sonic/icons/... 运行时路径。
    switch (kind) {
        case ProjectModuleKind::Geometry:
            return QIcon(QStringLiteral(":/sonic/icons/geometry.png"));
        case ProjectModuleKind::Mesh:
            return QIcon(QStringLiteral(":/sonic/icons/mesh.png"));
        case ProjectModuleKind::Solver:
            return QIcon(QStringLiteral(":/sonic/icons/solver.png"));
        case ProjectModuleKind::Turbulence:
            return QIcon(QStringLiteral(":/sonic/icons/turbulence.png"));
        case ProjectModuleKind::Multiphase:
        case ProjectModuleKind::PhaseChange:
            return QIcon(QStringLiteral(":/sonic/icons/turbulence.png"));
        case ProjectModuleKind::InitialCondition:
            return QIcon(QStringLiteral(":/sonic/icons/initial-condition.png"));
        case ProjectModuleKind::BoundaryCondition:
            return QIcon(QStringLiteral(":/sonic/icons/boundary-condition.png"));
        case ProjectModuleKind::IBM:
            return QIcon(QStringLiteral(":/sonic/icons/ibm.png"));
        case ProjectModuleKind::MRF:
            return QIcon(QStringLiteral(":/sonic/icons/mrf.png"));
        case ProjectModuleKind::Output:
            return QIcon(QStringLiteral(":/sonic/icons/output.png"));
        case ProjectModuleKind::Parallel:
            return QIcon(QStringLiteral(":/sonic/icons/parallel.png"));
    }
    return QIcon(QStringLiteral(":/sonic/icons/logo.png"));
}

MainWindow::MainWindow(QVector<WorkspacePage*> pages, QWidget* parent)
    : QMainWindow(parent), pages_(std::move(pages))
{
    // 构造顺序很重要：
    // 1. 先加载 qrc 图标资源。
    // 2. 创建控件和菜单。
    // 3. 套 stylesheet 和树展开样式。
    // 4. 最后 connect 信号，避免控件还没创建就连接。
    initializeGuiResources();
    setWindowIcon(QIcon(QStringLiteral(":/sonic/icons/logo.png")));
    buildUi();
    buildMenus();
    applyStyle();
    configTree_->setStyle(new PlusMinusTreeStyle(configTree_->style()));
    connectUi();
    if (pages_.size() > 1) {
        installDefaultModuleHotKeys(this, [this](ProjectModuleKind kind) {
            if (kind == ProjectModuleKind::Geometry) showWorkspace(WorkspaceKind::Geometry);
            else if (kind == ProjectModuleKind::Solver) showWorkspace(WorkspaceKind::Solver);
            else showWorkspace(WorkspaceKind::Setting);
            focusModule(kind);
        });
    }

    customSolver_ = setting() == nullptr;
    setWorkspaceMode(0);
    setWindowTitle(qApp->applicationName());
    resize(1440, 920);
    setMinimumSize(1060, 680);
#ifdef Q_OS_MACOS
    setUnifiedTitleAndToolBarOnMac(true);
#endif
}

void MainWindow::buildMenus()
{
    // 顶部菜单栏：大部分菜单 action 都不直接做事，只 emit 一个 signal。
    // 真正的业务动作在 Controller 层完成。
    QMenu* fileMenu = menuBar()->addMenu(QStringLiteral("文件"));

    // 文件 -> 设置工作文件夹...
    // 和左侧小文件夹按钮发同一个 workingDirectoryRequested()。
    QAction* workspaceAction =
        fileMenu->addAction(
            QIcon(QStringLiteral(":/sonic/icons/set-directory.png")),
            QStringLiteral("设置工作文件夹..."));
    workspaceAction->setShortcut(QKeySequence::Open);
    connect(workspaceAction, &QAction::triggered,
            this, &MainWindow::workingDirectoryRequested);

    // 文件 -> 保存全部
    // Controller 收到 saveAllRequested() 后写回全部 case 字典。
    QAction* saveAction = fileMenu->addAction(QStringLiteral("保存全部"));
    saveAction->setShortcut(QKeySequence::Save);
    connect(saveAction, &QAction::triggered,
            this, &MainWindow::saveAllRequested);

    fileMenu->addSeparator();
    if (setting() || workspace(WorkspaceKind::Mesh)) {
        // 文件 -> 导入 SFM 网格...
        QAction* sfmAction = fileMenu->addAction(
            moduleIcon(ProjectModuleKind::Mesh),
            QStringLiteral("导入 SFM 网格..."));
        connect(sfmAction, &QAction::triggered,
                this, &MainWindow::importSfmRequested);
    }
    if (setting()) {
        // 文件 -> 导入 IBM STL...
        QAction* stlAction = fileMenu->addAction(
            moduleIcon(ProjectModuleKind::IBM),
            QStringLiteral("导入 IBM STL..."));
        connect(stlAction, &QAction::triggered,
                this, &MainWindow::importStlRequested);
        // 文件 -> 打开 PVD/VTK 结果...
        QAction* vtkAction =
            fileMenu->addAction(
                moduleIcon(ProjectModuleKind::Mesh),
                QStringLiteral("打开 PVD/VTK 结果..."));
        connect(vtkAction, &QAction::triggered,
                this, &MainWindow::importVtkRequested);

    }

    fileMenu->addSeparator();
    QAction* quitAction = fileMenu->addAction(QStringLiteral("退出"));
    quitAction->setShortcut(QKeySequence::Quit);
    connect(quitAction, &QAction::triggered, qApp, &QApplication::quit);

    if (setting()) addOptionalModuleActions(menuBar()->addMenu(QStringLiteral("模块")));

    if (workspace(WorkspaceKind::Mesh) || workspace(WorkspaceKind::Solver) || setting()) {
        QMenu* runMenu = menuBar()->addMenu(QStringLiteral("运行"));
        if (workspace(WorkspaceKind::Mesh)) {
            connect(runMenu->addAction(QStringLiteral("检查网格")), &QAction::triggered,
                    this, &MainWindow::checkMeshRequested);
        }
        if (workspace(WorkspaceKind::Solver) || setting()) {
            auto* runAction = runMenu->addAction(moduleIcon(ProjectModuleKind::Solver),
                                                QStringLiteral("运行当前算例"));
            runAction->setShortcut(QKeySequence(QStringLiteral("Ctrl+R")));
            connect(runAction, &QAction::triggered, this, [this] { emit runRequested(false); });
            if (setting()) {
                auto* previewAction = runMenu->addAction(QStringLiteral("计算一步并预览"));
                previewAction->setShortcut(QKeySequence(QStringLiteral("Ctrl+Shift+R")));
                connect(previewAction, &QAction::triggered, this, [this] { emit runRequested(true); });
            }
        }
        // 运行 -> 停止。只有求解器正在跑时才由 setSolverRunning(true) 启用。
        stopAction_ = runMenu->addAction(QStringLiteral("停止"));
        stopAction_->setEnabled(false);
        connect(stopAction_, &QAction::triggered, this, &MainWindow::stopRequested);
    }

    if (setting()) {
        QMenu* outputMenu = menuBar()->addMenu(QStringLiteral("输出"));
        QAction* newOutputTaskAction = outputMenu->addAction(
            moduleIcon(ProjectModuleKind::Output), QStringLiteral("新建任务"));
        connect(newOutputTaskAction, &QAction::triggered,
                this, &MainWindow::requestCreateOutputTask);
        submitOutputTaskAction_ = outputMenu->addAction(
            moduleIcon(ProjectModuleKind::Solver), QStringLiteral("提交当前任务"));
        connect(submitOutputTaskAction_, &QAction::triggered, this, [this] {
            const QString taskName = currentOutputTaskName();
            if (!taskName.isEmpty()) emit outputTaskSubmitRequested(taskName);
        });
        QAction* residualAction = outputMenu->addAction(
            moduleIcon(ProjectModuleKind::Output), QStringLiteral("残差显示"));
        connect(residualAction, &QAction::triggered, this, [this] {
            const QString taskName = currentOutputTaskName();
            if (!taskName.isEmpty()) emit outputResidualRequested(taskName);
        });
    }

    QMenu* viewMenu = menuBar()->addMenu(QStringLiteral("视图"));
    if (pages_.size() > 1) for (auto* page : pages_) {
        connect(viewMenu->addAction(page->title()), &QAction::triggered, this,
                [this, kind = page->kind()] { showWorkspace(kind); });
    }
    if (setting()) {
        connect(viewMenu->addAction(QStringLiteral("Setting 后处理")), &QAction::triggered,
                this, &MainWindow::showOutputModule);
    }
    QAction* bottomAction = viewMenu->addAction(QStringLiteral("底部面板"));
    bottomAction->setCheckable(true);
    bottomAction->setChecked(true);
    connect(bottomAction, &QAction::toggled, bottomTabs_, &QWidget::setVisible);

    // “已启用”菜单不是固定内容，updateEnabledMenu() 会动态填充所有 true 开关。
    enabledMenu_ = menuBar()->addMenu(QStringLiteral("已启用"));
    enabledMenu_->menuAction()->setVisible(setting() != nullptr);
    enabledMenu_->setEnabled(false);
}

void MainWindow::connectUi()
{
    // 左侧树右键 -> showModuleContextMenu()，根据点中的 section 决定能新增什么。
    connect(configTree_, &QTreeWidget::customContextMenuRequested,
            this, &MainWindow::showModuleContextMenu);
    // 左侧树双击 -> 直接编辑第二列属性值。
    connect(configTree_, &QTreeWidget::itemDoubleClicked, this,
            [this](QTreeWidgetItem* item) { editTreeItem(item); });
    connect(configTree_, &QTreeWidget::itemChanged,
            this, &MainWindow::commitTreeItemEdit);
    // 左侧树单击 -> 同步顶部模块选择器；如果进入几何/网格模块，也同步中间视图。
    connect(configTree_, &QTreeWidget::itemClicked, this,
            [this](QTreeWidgetItem* item) {
        if (!item) return;
        if (handleOutputTreeClick(item)) return;
        QTreeWidgetItem* top = item;
        while (top->parent()) top = top->parent();
        if (!top->data(0, ModuleRole).isValid()) return;
        const int moduleIndex = top->data(0, ModuleRole).toInt();
        if (moduleIndex < 0 || moduleIndex >= modules_.size()) return;
        rememberModule(moduleIndex);
    });
}

void MainWindow::addOptionalModuleActions(QMenu* menu)
{
    // 这三个动作只发 addModuleRequested(kind)，真正注册原生模型和更新 models registry
    // 在 Controller/Project 层处理。
    QAction* ibm = menu->addAction(
        moduleIcon(ProjectModuleKind::IBM), QStringLiteral("新增 IBM"));
    connect(ibm, &QAction::triggered, this, [this] {
        emit addModuleRequested(ProjectModuleKind::IBM);
    });
    QAction* mrf = menu->addAction(
        moduleIcon(ProjectModuleKind::MRF), QStringLiteral("新增 MRF"));
    connect(mrf, &QAction::triggered, this, [this] {
        emit addModuleRequested(ProjectModuleKind::MRF);
    });
    QAction* parallel = menu->addAction(
        moduleIcon(ProjectModuleKind::Parallel),
        QStringLiteral("新增 Parallel"));
    connect(parallel, &QAction::triggered, this, [this] {
        emit addModuleRequested(ProjectModuleKind::Parallel);
    });
    QAction* multiphase = menu->addAction(
        moduleIcon(ProjectModuleKind::Multiphase),
        QStringLiteral("创建多相流 (M)"));
    connect(multiphase, &QAction::triggered, this, [this] {
        emit addModuleRequested(ProjectModuleKind::Multiphase);
    });
}

void MainWindow::applyStyle()
{
    // 这里集中写 Qt stylesheet。
    // objectName 对应 buildUi() 里 setObjectName() 设置的名字，例如 #sidebar。
    // 如果你想改某个按钮/区域的颜色，先看它有没有 objectName。
    setWindowOpacity(1.0);
    qApp->setStyleSheet(QStringLiteral(R"(
        QMainWindow, QDialog {
            background: #e9e2d7;
            color: #3d382f;
        }
        QMenuBar {
            background: #faf7ef;
            color: #3d382f;
            border-bottom: 1px solid #d2c9bb;
        }
        QMenuBar::item:selected, QMenu::item:selected {
            background: #71856f;
            color: white;
            border-radius: 7px;
        }
        QMenu {
            background: #fcf9f2;
            color: #3d382f;
            border: 1px solid #c6bdad;
            padding: 7px;
        }
        QSplitter::handle { background: #cfc4b4; }
        QSplitter::handle:horizontal { width: 1px; }
        QSplitter::handle:vertical { height: 1px; }
        #rightWorkspaceSplitter::handle:vertical {
            height: 5px;
            background: #d2c8b8;
            border-top: 1px solid #d2c9bb;
            border-bottom: 1px solid #d2c9bb;
        }
        #sidebar {
            background: #f7f2e9;
            border-right: 1px solid #d2c9bb;
        }
        #sectionTitle {
            color: #3d382f;
            font-size: 13px;
            font-weight: 700;
            letter-spacing: 1px;
        }
        #panelTitle { color: #3d382f; font-weight: 600; }
        #mutedLabel { color: #817767; }
        #workspaceButton {
            min-width: 32px;
            max-width: 32px;
            min-height: 32px;
            max-height: 32px;
            padding: 4px;
            border-radius: 10px;
        }
        QTreeWidget, QListWidget, QTableWidget {
            background: @workspaceBackground@;
            color: #4a443a;
            border: none;
            outline: none;
        }
        QTreeWidget::item { min-height: 28px; border-radius: 6px; }
        QTreeWidget::item:hover { background: #f9f5ef; }
        QTreeWidget::item:selected {
            background: #71856f;
            color: white;
        }
        QLineEdit, QPlainTextEdit {
            background: #fdf9f3;
            color: #3d382f;
            border: 1px solid #cac1b2;
            border-radius: 10px;
            padding: 7px;
            selection-background-color: #71856f;
        }
        QPushButton, QToolButton {
            background: #fcf9f2;
            color: #3d382f;
            border: 1px solid #ccc3b4;
            border-radius: 9px;
            padding: 6px 11px;
        }
        QPushButton:hover, QToolButton:hover {
            background: #fefefd;
        }
        QPushButton:pressed, QToolButton:checked {
            background: #71856f;
            color: white;
        }
        #primaryButton {
            background: #71856f;
            color: white;
            border-color: #71856f;
            font-weight: 600;
        }
        #viewerToolbar {
            background: @workspaceBackground@;
            border-bottom: 1px solid #d2c9bb;
        }
        #viewerToolbar QToolButton {
            background: #fffaf2;
            min-width: 28px;
            max-width: 28px;
            min-height: 28px;
            max-height: 28px;
            padding: 2px;
            border-radius: 7px;
        }
        #viewerToolbar QToolButton:hover {
            background: #ffffff;
        }
        #viewerToolbar QToolButton:checked {
            background: #71856f;
            color: white;
        }
        #viewerToolbar QToolButton:disabled {
            background: #f9f4eb;
            color: #b5afa5;
            border-color: #dfd8cc;
        }
        #geometryTools {
            background: @workspaceBackground@;
            border-bottom: 1px solid #d2c9bb;
        }
        #geometryTools QToolBar {
            background: @workspaceBackground@;
            border: none;
            padding: 0;
            spacing: 2px;
        }
        #geometryTools QToolBar::separator {
            width: 5px;
            margin: 4px 2px;
            border-left: 1px solid #d2c9bb;
        }
        #geometryTools QToolButton {
            background: @workspaceBackground@;
            border: 1px solid transparent;
            border-radius: 4px;
            padding: 1px;
            min-width: 21px;
            min-height: 21px;
        }
        #geometryTools QToolButton:hover, #geometryTools QToolButton:focus {
            background: #fffaf2;
            border-color: #ccc3b4;
        }
        #geometryTools QToolButton:checked, #geometryTools QToolButton:pressed {
            background: #dbe5d8;
            border-color: #9aab96;
        }
        #geometryTools QToolButton:disabled {
            background: @workspaceBackground@;
            border-color: transparent;
        }
        QComboBox {
            background: #fffaf2;
            color: #3d382f;
        }
        QComboBox QAbstractItemView {
            background: #fcf9f2;
            color: #3d382f;
            selection-background-color: #71856f;
            selection-color: white;
        }
        #viewerScalarSelector {
            background: #fffaf2;
            color: #3d382f;
            border: 1px solid #cec5b7;
            border-radius: 7px;
            padding: 2px 6px;
        }
        #viewerTimeLabel {
            color: #4a443a;
            font-weight: 600;
            padding-left: 4px;
        }
        #playbackRateLabel {
            color: #655d51;
            font-size: 11px;
            font-weight: 600;
        }
        #playbackRateSlider::groove:horizontal {
            height: 5px;
            background: #d5cbbb;
            border-radius: 2px;
        }
        #playbackRateSlider::sub-page:horizontal {
            background: #71856f;
            border-radius: 2px;
        }
        #playbackRateSlider::handle:horizontal {
            width: 13px;
            margin: -5px 0;
            background: #fffaf2;
            border: 1px solid #71856f;
            border-radius: 6px;
        }
        #slicePlanePanel {
            background: #fffaf2;
            border: 1px solid #c6bdad;
            border-radius: 8px;
        }
        #slicePlanePanel QLabel {
            color: #4a443a;
            font-weight: 600;
        }
        #slicePlanePanel QDoubleSpinBox {
            background: #ffffff;
            color: #3d382f;
            border: 1px solid #cac1b2;
            border-radius: 6px;
            padding: 1px 3px;
        }
        #slicePlanePanel QPushButton {
            padding: 1px 4px;
            border-radius: 6px;
        }
        #workspaceSurface, #workspaceCanvas, #workspacePage, #workspaceSidebarPage,
        #sidebarPages, #viewerArea,
        #viewerPlaceholder, QTabBar#workspaceTabs {
            background: @workspaceBackground@;
        }
        #viewerPlaceholder { color: #817767; }
        QTabWidget::pane {
            border: none;
            background: #f0e9dd;
        }
        #bottomOutputTabs {
            background: #eee7dc;
        }
        #bottomOutputTabs::pane {
            border-top: 1px solid #d2c9bb;
            background: #f5efe5;
        }
        #bottomOutputTabs::tab-bar {
            alignment: left;
        }
        #bottomOutputTabs QTabBar {
            background: #eee7dc;
        }
        #bottomTerminalPage {
            background: #f5efe5;
        }
        #bottomConsole {
            background: #fffdf8;
            color: #3d382f;
            border: none;
            border-radius: 0px;
            padding: 7px;
            selection-background-color: #71856f;
        }
        #bottomCommandInput {
            background: #fffdf8;
            color: #3d382f;
            border: 1px solid #aa9f8f;
            border-radius: 6px;
            padding: 7px;
            selection-background-color: #71856f;
        }
        #bottomRunButton {
            background: #fffdf8;
            color: #3d382f;
            border: 1px solid #aa9f8f;
            border-radius: 6px;
            padding: 7px 12px;
        }
        QTabBar::tab {
            background: #eae2d5;
            color: #766d5f;
            padding: 8px 15px;
            border: none;
        }
        QTabBar::tab:selected {
            color: #3d382f;
            background: #fefaf4;
            border-top: 2px solid #71856f;
        }
        QScrollBar:vertical { background: @workspaceBackground@; width: 10px; }
        QScrollBar::handle:vertical {
            background: #b8b0a3;
            border-radius: 4px;
            min-height: 24px;
        }
        QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {
            height: 0;
        }
    )").replace(QStringLiteral("@workspaceBackground@"), QString::fromLatin1(workspaceBackground)));
}

} // namespace SF::GUI
