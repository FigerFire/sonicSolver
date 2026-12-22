/// @file
/// @brief 让几何页与网格页分别显示和编辑同一份已注册的网格定义。

#include "SF_blockPage.h"

#include "SF_blockMeshWorkspace.h"
#include "SF_toolbar.h"
#include "SF_sketchWorkspace.h"
#include "SF_VTKView.h"

#include <QComboBox>
#include <QHBoxLayout>
#include <QPushButton>
#include <QSignalBlocker>
#include <QToolBar>
#include <QVBoxLayout>

namespace SF::GUI {
namespace {
enum MeshSource { RegisteredMesh, SeedPreview };
}

BlockPage::BlockPage(WorkspaceKind kind)
    : WorkspacePage(kind, kind == WorkspaceKind::Mesh ? "Mesh" : "Geometry")
{
    auto* layout = new QVBoxLayout(this);
    layout->setContentsMargins(0, 0, 0, 0);
    auto* toolbar = new ViewerToolbar(this);
    toolbar->setWorkspaceMode(kind == WorkspaceKind::Mesh
        ? ViewerWorkspaceMode::Mesh : ViewerWorkspaceMode::Geometry);
    viewer_ = new VTKView(toolbar, this);
    if (kind == WorkspaceKind::Geometry) {
        toolbar->hide();
        sketch_ = new SketchWorkspace(*viewer_,this);
        layout->addWidget(sketch_->createToolbar(this));
        layout->addWidget(viewer_, 1);
        connect(sketch_, &SketchWorkspace::operationRecorded, this, &WorkspacePage::operationRecorded);
        connect(sketch_, &SketchWorkspace::outputMessage, this, &WorkspacePage::outputMessage);
        connect(sketch_, &SketchWorkspace::documentEdited, this, &WorkspacePage::documentEdited);
        connect(sketch_, &SketchWorkspace::modeChanged, this, &BlockPage::refresh);
        connect(sketch_, &SketchWorkspace::modeChanged, this, &WorkspacePage::sidebarChanged);
    } else {
        auto* controls = new QHBoxLayout;
        controls->setContentsMargins(6, 0, 0, 0);
        meshSource_ = new QComboBox(this);
        meshSource_->setAccessibleName(QStringLiteral("网格来源"));
        controls->addWidget(meshSource_);
        controls->addWidget(toolbar, 1);
        generateMesh_ = new QPushButton(QStringLiteral("生成网格"), this);
        generateMesh_->setEnabled(false);
        generateMesh_->setToolTip(QStringLiteral("使用 mesh/generation.yaml 生成并注册 SFM。"));
        controls->addWidget(generateMesh_);
        connect(generateMesh_, &QPushButton::clicked, this, &WorkspacePage::generateMeshRequested);
        layout->addLayout(controls);
        connect(meshSource_, &QComboBox::currentIndexChanged, this, [this] {
            dirty_ = true;
            refresh();
        });
        layout->addWidget(viewer_, 1);
    }
    connect(viewer_, &VTKView::statusMessage, this, &WorkspacePage::logMessage);
}

bool BlockPage::showsModule(const ProjectModule&, const ConfigEntry*) const
{
    return false;
}

QWidget* BlockPage::createSidebar(QWidget* parent)
{
    editor_ = new BlockMeshWorkspace(parent);
    editor_->setMeshMode(kind() == WorkspaceKind::Mesh);
    connect(editor_, &BlockMeshWorkspace::operationRecorded, this, &WorkspacePage::operationRecorded);
    connect(editor_, &BlockMeshWorkspace::documentEdited, this, &WorkspacePage::documentEdited);
    if (meshSource_) {
        connect(editor_, &BlockMeshWorkspace::exteriorFaceSelected, this, [this](int block, int side) {
            selectedBlock_ = block;
            selectedSide_ = side;
            selectedAxis_ = -1;
            if (active_) updateHighlight();
        });
        connect(editor_, &BlockMeshWorkspace::seedAxisSelected, this, [this](int block, int axis) {
            const bool changed = selectedBlock_ != block || selectedAxis_ != axis || selectedSide_ >= 0;
            selectedBlock_ = block;
            selectedSide_ = -1;
            selectedAxis_ = axis;
            if (!active_ || dirty_) return;
            const int preview = meshSource_->findData(SeedPreview);
            if (axis >= 0 && preview >= 0 && meshSource_->currentIndex() != preview)
                meshSource_->setCurrentIndex(preview);
            else if (changed)
                updateHighlight();
        });
    }
    return sketch_ ? sketch_->createSidebar(parent, editor_) : editor_;
}

void BlockPage::setDocuments(const QVector<ConfigDocument>& documents)
{
    // Scene inputs are published after the document tree. Reapply selection to the new scene.
    dirty_ = true;
    editor_->setDocuments(documents);
    if (sketch_) sketch_->setDocuments(documents);
}

void BlockPage::setSceneInputs(const WorkspaceSceneInputs& inputs)
{
    generation_ = inputs.generation;
    if (generateMesh_) generateMesh_->setEnabled(!generation_.isEmpty() && !processRunning_);
    if (meshSource_) {
        meshFiles_ = inputs.meshes;
        const QSignalBlocker blocker(meshSource_);
        const auto previous = meshSource_->currentData();
        meshSource_->clear();
        if (inputs.hasRegisteredMesh())
            meshSource_->addItem(QStringLiteral("已注册网格"), RegisteredMesh);
        if (!generation_.isEmpty())
            meshSource_->addItem(QStringLiteral("布种预览"), SeedPreview);
        const int selected = meshSource_->findData(previous);
        if (selected >= 0) meshSource_->setCurrentIndex(selected);
        meshSource_->setVisible(meshSource_->count() > 0);
    }
    dirty_ = true;
    refresh();
}

void BlockPage::setActive(bool active)
{
    if (!active && sketch_) sketch_->cancelBodyOperation();
    active_ = active;
    refresh();
}

void BlockPage::setProcessRunning(bool running)
{
    processRunning_ = running;
    if (generateMesh_) generateMesh_->setEnabled(!running && !generation_.isEmpty());
}

void BlockPage::resetCase()
{
    generation_.clear();
    if (generateMesh_) generateMesh_->setEnabled(false);
    selectedBlock_ = selectedSide_ = selectedAxis_ = -1;
    meshFiles_.clear();
    if (meshSource_) {
        const QSignalBlocker blocker(meshSource_);
        meshSource_->clear();
        meshSource_->hide();
    }
    if (sketch_) sketch_->resetCase();
    dirty_ = true;
    refresh();
}

bool BlockPage::vtkAvailable() const
{
    return viewer_->vtkAvailable();
}

void BlockPage::refresh()
{
    if (!active_ || !dirty_) return;
    dirty_ = false;
    if (sketch_) {
        sketch_->refreshScene();
        return;
    }
    viewer_->clearScene();
    QString error;
    if (meshSource_ && meshSource_->currentIndex() >= 0) {
        if (meshSource_->currentData().toInt() == RegisteredMesh)
            viewer_->loadMeshModel(meshFiles_, &error);
        else
            viewer_->loadNativeGeometry(generation_, &error, true);
    } else if (!generation_.isEmpty()) {
        viewer_->loadNativeGeometry(generation_, &error);
    }
    if (!error.isEmpty()) emit logMessage(error);
    else if (meshSource_) updateHighlight();
}

void BlockPage::updateHighlight()
{
    if (dirty_) return;
    if (generation_.isEmpty() || selectedBlock_ < 0) {
        viewer_->clearHighlight();
        return;
    }
    if (selectedAxis_ >= 0) {
        if (meshSource_->currentData().toInt() == SeedPreview)
            viewer_->highlightSeedAxis(selectedBlock_, selectedAxis_);
        else
            viewer_->clearHighlight();
        return;
    }
    QString error;
    if (!viewer_->highlightExteriorFace(generation_, selectedBlock_, selectedSide_, &error)
        && !error.isEmpty()) {
        emit logMessage(error);
    }
}

} // namespace SF::GUI
