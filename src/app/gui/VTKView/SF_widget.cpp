#include "infrastructure/io/mesh/SF_meshParameters.h"
#include "infrastructure/mesh/createMesh/SF_meshGen.h"
#include "infrastructure/mesh/createMesh/SF_blockFaces.h"
#include "infrastructure/mesh/createMesh/SF_edges.h"

#include "SF_widget.h"
#include "app/gui/SF_workspaceTheme.h"
#include <QColor>

#include "SF_toolbar.h"

#include <QAbstractSpinBox>
#include <QApplication>
#include <QDir>
#include <QDoubleSpinBox>
#include <QEvent>
#include <QFile>
#include <QFileSystemWatcher>
#include <QFileInfo>
#include <QGridLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QHash>
#include <QMouseEvent>
#include <QHoverEvent>
#include <QWheelEvent>
#include <QPushButton>
#include <QRegularExpression>
#include <QSignalBlocker>
#include <QStackedLayout>
#include <QTimer>
#include <QVBoxLayout>
#include <QXmlStreamReader>

#ifdef SONIC_GUI_WITH_VTK
#include "infrastructure/mesh/MultiBlockMesh/SF_MultiBlockMesh.h"
#include <vtkAppendFilter.h>
#include <vtkCellType.h>
#include "SF_interactorStyle.h"

#include <QVTKOpenGLNativeWidget.h>
#include <vtkActor.h>
#include <vtkActor2D.h>
#include <vtkCoordinate.h>
#include <vtkCamera.h>
#include <vtkCellArray.h>
#include <vtkCellData.h>
#include <vtkCompositeDataGeometryFilter.h>
#include <vtkCutter.h>
#include <vtkDataArray.h>
#include <vtkDataSet.h>
#include <vtkDataSetSurfaceFilter.h>
#include <vtkGenericOpenGLRenderWindow.h>
#include <vtkGeometryFilter.h>
#include <vtkFieldData.h>
#include <vtkIdList.h>
#include <vtkIntArray.h>
#include <vtkLookupTable.h>
#include <vtkMath.h>

#include <vtkNew.h>
#include <vtkPlane.h>
#include <vtkPointData.h>
#include <vtkPolyData.h>
#include <vtkPolyDataMapper.h>
#include <vtkPolyDataMapper2D.h>
#include <vtkPoints.h>
#include <vtkProperty.h>
#include <vtkProperty2D.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkRenderer.h>
#include <vtkScalarBarActor.h>
#include <vtkThreshold.h>
#include <vtkIntArray.h>
#include <vtkSTLReader.h>
#include <vtkSmartPointer.h>
#include <vtkStructuredGrid.h>
#include <vtkTextProperty.h>
#include <vtkUnsignedCharArray.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLMultiBlockDataReader.h>
#include <vtkXMLStructuredGridReader.h>
#include <vtkXMLUnstructuredGridReader.h>
#endif

#include <cmath>
#include <map>
#include <algorithm>
#include <utility>

/// @file SF_widget.cpp
/// @brief GUI 右上角 VTK 3D 预览窗口实现。
///
/// 本文件只负责可视化层：读取 VTK/STL 输出、提取 surface、按标量着色、
/// 切片、相机控制和结果目录自动刷新。求解器数据生成仍在 CLI/solver 侧完成。

namespace SF::GUI {

#ifdef SONIC_GUI_WITH_VTK
namespace {

/// @brief 复制任意 vtkDataSet，避免 reader 生命周期结束后输出失效。
vtkSmartPointer<vtkDataSet> copyDataSet(vtkDataSet* input)
{
    vtkSmartPointer<vtkDataSet> output;
    if (!input) return output;
    output.TakeReference(input->NewInstance());
    output->DeepCopy(input);
    return output;
}

/// @brief 复制 vtkPolyData，统一交给 mapper 使用。
vtkSmartPointer<vtkPolyData> copyPolyData(vtkPolyData* input)
{
    auto output = vtkSmartPointer<vtkPolyData>::New();
    if (input) output->DeepCopy(input);
    return output;
}

/// @brief 从结构/非结构网格中提取外表面。
///
/// VTK mapper 最终只接收 `vtkPolyData`，因此 `.vts/.vtu` 读入后先通过
/// `vtkDataSetSurfaceFilter` 转为可渲染 surface。
vtkSmartPointer<vtkPolyData> surfaceFromDataSet(vtkDataSet* input)
{
    vtkNew<vtkDataSetSurfaceFilter> surface;
    surface->SetInputData(input);
    surface->Update();
    return copyPolyData(surface->GetOutput());
}

/// @brief 把多块 VTM 合并成一个几何 surface。
vtkSmartPointer<vtkPolyData> surfaceFromAlgorithm(vtkAlgorithmOutput* outputPort)
{
    vtkNew<vtkCompositeDataGeometryFilter> geometry;
    geometry->SetInputConnection(outputPort);
    geometry->Update();
    return copyPolyData(geometry->GetOutput());
}

/// @brief 严格判断两个时间步是否使用完全相同的点坐标和单元连接。
///
/// 只有确认拓扑完全一致才复用已有 actor/mapper；移动网格或拓扑变化会显式
/// 返回 false 并走完整重建，不能为了播放速度错误沿用旧几何。
bool sameGeometry(vtkDataSet* previous, vtkDataSet* next)
{
    if (!previous || !next
        || QString::fromLatin1(previous->GetClassName())
               != QString::fromLatin1(next->GetClassName())
        || previous->GetNumberOfPoints() != next->GetNumberOfPoints()
        || previous->GetNumberOfCells() != next->GetNumberOfCells()) {
        return false;
    }

    double previousPoint[3];
    double nextPoint[3];
    for (vtkIdType point = 0; point < previous->GetNumberOfPoints(); ++point) {
        previous->GetPoint(point, previousPoint);
        next->GetPoint(point, nextPoint);
        if (previousPoint[0] != nextPoint[0]
            || previousPoint[1] != nextPoint[1]
            || previousPoint[2] != nextPoint[2]) {
            return false;
        }
    }

    vtkNew<vtkIdList> previousIds;
    vtkNew<vtkIdList> nextIds;
    for (vtkIdType cell = 0; cell < previous->GetNumberOfCells(); ++cell) {
        previous->GetCellPoints(cell, previousIds);
        next->GetCellPoints(cell, nextIds);
        if (previousIds->GetNumberOfIds() != nextIds->GetNumberOfIds()) {
            return false;
        }
        for (vtkIdType id = 0; id < previousIds->GetNumberOfIds(); ++id) {
            if (previousIds->GetId(id) != nextIds->GetId(id)) return false;
        }
    }
    return true;
}

/// @brief 保留目标网格的 points/cells，只替换本时间步物理数组。
void copyFrameArrays(vtkDataSet* target, vtkDataSet* source)
{
    target->GetPointData()->DeepCopy(source->GetPointData());
    target->GetCellData()->DeepCopy(source->GetCellData());
    target->GetFieldData()->DeepCopy(source->GetFieldData());
    target->Modified();
}

/// @brief 按 cell-data 整数 ID 提取可直接给 vtkPolyDataMapper 的高亮几何。
vtkSmartPointer<vtkPolyData> cellsWithId(vtkDataSet* input,
                                         const char* arrayName,
                                         int id)
{
    auto threshold = vtkSmartPointer<vtkThreshold>::New();
    threshold->SetInputData(input);
    threshold->SetInputArrayToProcess(0, 0, 0,
        vtkDataObject::FIELD_ASSOCIATION_CELLS, arrayName);
    threshold->SetLowerThreshold(id);
    threshold->SetUpperThreshold(id);
    threshold->SetThresholdFunction(vtkThreshold::THRESHOLD_BETWEEN);
    threshold->Update();
    auto geometry = vtkSmartPointer<vtkGeometryFilter>::New();
    geometry->SetInputConnection(threshold->GetOutputPort());
    geometry->Update();
    return copyPolyData(geometry->GetOutput());
}

struct SfmPreview {
    vtkSmartPointer<vtkDataSet> grid;
    QStringList setLabels;
};

QString vtkSetScalarName(const QString& setName)
{
    QString sanitized = setName.trimmed();
    sanitized.replace(QRegularExpression(QStringLiteral(R"([^A-Za-z0-9_]+)")),
                      QStringLiteral("_"));
    return QStringLiteral("set_%1").arg(
        sanitized.isEmpty() ? QStringLiteral("unnamed") : sanitized);
}

vtkSmartPointer<vtkDataSet> sfmGrid(const RawMeshBlock& block)
{
    if (block.topology.points.empty()) return {};
    vtkNew<vtkPoints> points;
    points->SetDataTypeToDouble();
    points->SetNumberOfPoints(block.topology.points.size());
    for (vtkIdType i = 0; i < points->GetNumberOfPoints(); ++i) {
        const auto& p = block.topology.points[i];
        points->SetPoint(i, p.x, p.y, p.z);
    }

    if (block.topology.cells.empty()) {
        auto grid = vtkSmartPointer<vtkStructuredGrid>::New();
        grid->SetDimensions(block.nx, block.ny, block.nz);
        grid->SetPoints(points);
        return grid;
    }

    auto grid = vtkSmartPointer<vtkUnstructuredGrid>::New();
    grid->SetPoints(points);
    grid->Allocate(block.topology.cells.size());
    for (const auto& cell : block.topology.cells) {
        std::array<vtkIdType, 8> ids;
        std::copy(cell.pointIds.begin(), cell.pointIds.end(), ids.begin());
        grid->InsertNextCell(VTK_HEXAHEDRON, ids.size(), ids.data());
    }
    return grid;
}

QStringList addSfmPointSets(vtkDataSet* grid, const RawMeshBlock& block)
{
    QVector<QString> orderedNames;
    if (block.pointSets.count("all")) orderedNames.push_back(QStringLiteral("all"));
    for (const auto& [name, indices] : block.pointSets) {
        const auto label = QString::fromStdString(name);
        if (label.compare(QStringLiteral("all"), Qt::CaseInsensitive) != 0)
            orderedNames.push_back(label);
    }
    if (orderedNames.isEmpty()) return {};

    const auto pointCount = grid->GetNumberOfPoints();
    QVector<int> ids(pointCount, 0);
    QStringList labels;
    labels << QStringLiteral("0:none");
    for (int i = 0; i < orderedNames.size(); ++i) {
        const QString& name = orderedNames.at(i);
        const int id = i + 1;
        labels << QStringLiteral("%1:%2").arg(id).arg(name);
        for (int index : block.pointSets.at(name.toStdString())) {
            if (index >= 0 && index < ids.size()) ids[index] = id;
        }
    }

    vtkNew<vtkIntArray> setArray;
    setArray->SetName("SetID");
    setArray->SetNumberOfComponents(1);
    setArray->SetNumberOfTuples(ids.size());
    for (qsizetype i = 0; i < ids.size(); ++i) {
        setArray->SetValue(i, ids.at(i));
    }
    grid->GetPointData()->AddArray(setArray);
    grid->GetPointData()->SetActiveScalars("SetID");

    for (const QString& name : orderedNames) {
        QVector<int> mask(pointCount, 0);
        for (int index : block.pointSets.at(name.toStdString())) {
            if (index >= 0 && index < mask.size()) mask[index] = 1;
        }
        vtkNew<vtkIntArray> setMask;
        const QByteArray arrayName = vtkSetScalarName(name).toUtf8();
        setMask->SetName(arrayName.constData());
        setMask->SetNumberOfComponents(1);
        setMask->SetNumberOfTuples(mask.size());
        for (qsizetype i = 0; i < mask.size(); ++i) {
            setMask->SetValue(i, mask.at(i));
        }
        grid->GetPointData()->AddArray(setMask);
    }
    return labels;
}

SfmPreview readSfmPreview(const QStringList& paths, bool showPointSets, QString* error)
{
    vtkNew<vtkAppendFilter> grids;
    vtkSmartPointer<vtkDataSet> singleGrid;
    QStringList labels;
    for (const auto& path : paths) {
        std::vector<RawMeshBlock> blocks;
        if (!MultiBlockMesh::readSFMFile(path.toStdString(), blocks) || blocks.empty()) {
            if (error) *error = QStringLiteral("无法读取已注册 SFM：%1").arg(path);
            return {};
        }
        for (const auto& block : blocks) {
            // A registered set-only file carries labels without a drawable zone.
            if (block.x.empty() && (!block.pointSets.empty() || !block.topology.empty())) continue;
            auto grid = sfmGrid(block);
            if (!grid) {
                if (error) *error = QStringLiteral("SFM 区段没有有效网格点：%1").arg(path);
                return {};
            }
            if (showPointSets && blocks.size() == 1)
                labels = addSfmPointSets(grid, block);
            grids->AddInputData(grid);
            singleGrid = grid;
        }
    }
    const int count = grids->GetNumberOfInputConnections(0);
    if (!count) {
        if (error) *error = QStringLiteral("SFM 文件中没有可显示的网格区段：%1")
            .arg(paths.join(QStringLiteral(", ")));
        return {};
    }
    if (count == 1) return {singleGrid, labels};

    grids->Update();
    return {copyDataSet(grids->GetOutput()), {}};
}

/// @brief 把切片轴枚举转成数组下标。
int axisIndex(ViewerSliceAxis axis)
{
    switch (axis) {
        case ViewerSliceAxis::Y: return 1;
        case ViewerSliceAxis::Z: return 2;
        case ViewerSliceAxis::X:
        default: return 0;
    }
}

/// @brief 把数组下标转回切片轴枚举。
ViewerSliceAxis axisFromIndex(int index)
{
    switch (index) {
        case 1: return ViewerSliceAxis::Y;
        case 2: return ViewerSliceAxis::Z;
        default: return ViewerSliceAxis::X;
    }
}

/// @brief 选择包围盒最长方向作为初始切片法向。
///
/// 这样第一次打开 Slice 时，切片面通常落在模型主要尺度方向的中间位置。
ViewerSliceAxis longestAxis(const double bounds[6])
{
    const double length[3] = {
        bounds[1] - bounds[0],
        bounds[3] - bounds[2],
        bounds[5] - bounds[4]
    };
    int axis = 0;
    if (length[1] > length[axis]) axis = 1;
    if (length[2] > length[axis]) axis = 2;
    return axisFromIndex(axis);
}

/// @brief 计算 VTK bounds 的中心点。
void boundsCenter(const double bounds[6], double center[3])
{
    center[0] = 0.5 * (bounds[0] + bounds[1]);
    center[1] = 0.5 * (bounds[2] + bounds[3]);
    center[2] = 0.5 * (bounds[4] + bounds[5]);
}

/// @brief 生成沿指定坐标轴的单位法向。
void normalFromAxis(ViewerSliceAxis axis, double normal[3])
{
    normal[0] = 0.0;
    normal[1] = 0.0;
    normal[2] = 0.0;
    normal[axisIndex(axis)] = 1.0;
}

/// @brief 根据输入范围给切片坐标框一个合适的步长。
double spinStep(double minimum, double maximum)
{
    const double span = maximum - minimum;
    return span > 0.0 ? span / 100.0 : 1.0e-6;
}

/// @brief 用 vtkCutter 按点和法向生成切片 PolyData。
///
/// `origin` 是切片面经过的点，`normal` 是切片面法向。这里不改变原始数据，
/// 而是把 cutter 输出缓存到 `sliceData`，后续由显示管线决定显示整面还是切片。
vtkSmartPointer<vtkPolyData> sliceFromDataSet(vtkDataSet* input,
                                              const double origin[3],
                                              const double normal[3])
{
    auto output = vtkSmartPointer<vtkPolyData>::New();
    if (!input || input->GetNumberOfPoints() == 0) return output;

    double planeNormal[3] = {normal[0], normal[1], normal[2]};
    if (vtkMath::Normalize(planeNormal) <= 1.0e-12) {
        planeNormal[0] = 1.0;
        planeNormal[1] = 0.0;
        planeNormal[2] = 0.0;
    }

    vtkNew<vtkPlane> plane;
    plane->SetOrigin(origin);
    plane->SetNormal(planeNormal);

    vtkNew<vtkCutter> cutter;
    cutter->SetInputData(input);
    cutter->SetCutFunction(plane);
    cutter->Update();
    output->DeepCopy(cutter->GetOutput());
    return output;
}

/// @brief 收集可用于物理量着色的一维点标量数组名。
///
/// 目前工具栏只暴露单分量 PointData；`vtkGhostType` 是 VTK 内部数组，不显示给用户。
QStringList scalarNames(vtkPolyData* data)
{
    QStringList names;
    if (!data || !data->GetPointData()) return names;
    vtkPointData* pointData = data->GetPointData();
    for (int i = 0; i < pointData->GetNumberOfArrays(); ++i) {
        vtkDataArray* array = pointData->GetArray(i);
        if (!array || array->GetNumberOfComponents() != 1) continue;
        const char* name = array->GetName();
        if (!name || !*name) continue;
        const QString field = QString::fromUtf8(name);
        if (field.compare(QStringLiteral("vtkGhostType"),
                          Qt::CaseInsensitive) == 0) {
            continue;
        }
        names.push_back(field);
    }
    names.removeDuplicates();
    return names;
}

/// @brief 按用户偏好选择标量，默认优先 Pressure。
QString chooseScalar(const QStringList& names, const QString& preferred)
{
    for (const QString& name : names) {
        if (name.compare(preferred, Qt::CaseInsensitive) == 0) return name;
    }
    for (const QString& name : names) {
        if (name.compare(QStringLiteral("Pressure"),Qt::CaseInsensitive)==0
            || name.compare(QStringLiteral("p"),Qt::CaseInsensitive)==0) {
            return name;
        }
    }
    return names.isEmpty() ? QString() : names.first();
}

/// @brief 在当前 PolyData 中按名称查找点标量数组。
vtkDataArray* findScalarArray(vtkPolyData* data, const QString& scalarName)
{
    if (!data || scalarName.isEmpty() || !data->GetPointData()) return nullptr;
    vtkPointData* pointData = data->GetPointData();
    for (int i = 0; i < pointData->GetNumberOfArrays(); ++i) {
        vtkDataArray* array = pointData->GetArray(i);
        if (!array || !array->GetName()) continue;
        if (QString::fromUtf8(array->GetName()).compare(
                scalarName, Qt::CaseInsensitive) == 0) {
            return array;
        }
    }
    return nullptr;
}

/// @brief 从 actor bounds 得到相机对焦中心和包围半径。
///
/// 视角按钮、正交投影缩放都用这个半径保证模型完整落在视野内。
void boundsCenterAndRadius(vtkActor* actor, double center[3], double* radius)
{
    double bounds[6] = {-0.5, 0.5, -0.5, 0.5, -0.5, 0.5};
    if (actor) actor->GetBounds(bounds);
    center[0] = 0.5 * (bounds[0] + bounds[1]);
    center[1] = 0.5 * (bounds[2] + bounds[3]);
    center[2] = 0.5 * (bounds[4] + bounds[5]);
    const double dx = bounds[1] - bounds[0];
    const double dy = bounds[3] - bounds[2];
    const double dz = bounds[5] - bounds[4];
    *radius = 0.5 * std::sqrt(dx * dx + dy * dy + dz * dz);
    if (*radius <= 1.0e-12) *radius = 1.0;
}

} // namespace

class VTKView::Impl {
public:
    static constexpr int geometryArcSegments = 32;
    void drawSketchActor(vtkSmartPointer<vtkActor>& actor,
                         const std::vector<Math::Vector3>& vertices,
                         const std::vector<std::vector<Math::Vector3>>& paths,
                         double r, double g, double b, double width, bool fill = false);
    /// @brief Qt/VTK OpenGL 画布。
    QVTKOpenGLNativeWidget* widget = nullptr;
    bool renderPending = false;
    /// @brief VTK 渲染窗口和 renderer。
    vtkNew<vtkGenericOpenGLRenderWindow> window;
    vtkNew<vtkRenderer> renderer;
    /// @brief 当前显示对象的 mapper/actor。
    vtkSmartPointer<vtkPolyDataMapper> mapper;
    vtkSmartPointer<vtkActor> actor;
    /// @brief Geometry 工作区的持久 actor；编辑只更新 mapper 输入数据。
    vtkSmartPointer<vtkPolyDataMapper> geometryLineMapper;
    vtkSmartPointer<vtkActor> geometryLineActor;
    vtkSmartPointer<vtkActor> geometryVertexActor;
    vtkSmartPointer<vtkActor> sketchActor, sketchSelectionActor, sketchFillActor, sketchReferenceActor;
    vtkSmartPointer<vtkActor2D> sketchCursorActor;
    vtkSmartPointer<vtkPolyData> sketchCursorData;
    vtkSmartPointer<vtkPolyDataMapper> geometryPatchMapper;
    vtkSmartPointer<vtkActor> geometryPatchActor;
    vtkSmartPointer<vtkPolyDataMapper> geometryDefaultFaceMapper;
    vtkSmartPointer<vtkActor> geometryDefaultFaceActor;
    bool geometryDataReady = false;
    bool geometrySceneVisible = false;
    /// @brief 当前标量着色的 color bar。
    vtkNew<vtkScalarBarActor> scalarBar;
    /// @brief 原始数据、完整外表面、切片面和当前实际显示的数据。
    vtkSmartPointer<vtkDataSet> sourceData;
    vtkSmartPointer<vtkPolyData> surfaceData;
    vtkSmartPointer<vtkPolyData> sliceData;
    vtkSmartPointer<vtkPolyData> displayData;
    /// @brief 高亮 actor / mapper。
    vtkSmartPointer<vtkActor> highlightActor;
    vtkSmartPointer<vtkPolyDataMapper> highlightMapper;
    bool highlightActive = false;
    /// @brief geometry cell-data 数组（供 vtkThreshold 按 ID 筛选）。
    vtkSmartPointer<vtkPolyData> geometryLineData;
    vtkSmartPointer<vtkPolyData> geometryBlockData;
    vtkSmartPointer<vtkPolyData> geometryShell;
    vtkSmartPointer<vtkUnsignedCharArray> geometryFaceColors;
    vtkSmartPointer<vtkPolyData> geometryPatchData;
    std::vector<std::array<int, 8>> seedBlockVertices;
    std::map<std::pair<int, int>, std::array<vtkIdType, geometryArcSegments + 1>> seedArcPaths;
    /// @brief 物理量标量着色表。
    vtkNew<vtkLookupTable> lookupTable;
};
#endif

VTKView::VTKView(QWidget* parent)
    : VTKView(nullptr, parent)
{
}

VTKView::VTKView(ViewerToolbar* toolbar, QWidget* parent)
    : QWidget(parent)
{
    // QFileSystemWatcher 可能在一次求解输出中连续触发多次。
    // 用单次定时器合并事件，避免刚写到一半就抢读 PVD/VTK 文件。
    resultWatcher_ = new QFileSystemWatcher(this);
    resultReloadTimer_ = new QTimer(this);
    resultReloadTimer_->setSingleShot(true);
    resultReloadTimer_->setInterval(180);
    playbackTimer_ = new QTimer(this);
    playbackTimer_->setTimerType(Qt::PreciseTimer);
    playbackTimer_->setInterval(42);

    // 根布局 = VTK 画布区域。工具栏可由主窗口统一托管，也可内部创建。
    auto* root = new QVBoxLayout(this);
    root->setContentsMargins(0, 0, 0, 0);
    root->setSpacing(0);

    toolbar_ = toolbar ? toolbar : new ViewerToolbar(this);
    toolbar_->setVtkAvailable(vtkAvailable());
    toolbar_->setTimeFrameState(-1, 0, QString());
    toolbar_->setPerspectiveEnabled(true);
    toolbar_->setViewDirection(ViewerCameraDirection::PositiveZ);
    if (!toolbar) root->addWidget(toolbar_);

    viewerArea_ = new QWidget(this);
    viewerArea_->setObjectName(QStringLiteral("viewerArea"));
    viewerArea_->setAttribute(Qt::WA_StyledBackground);
    auto* viewerStack = new QStackedLayout(viewerArea_);
    viewerStack->setContentsMargins(0, 0, 0, 0);
    // StackAll 让切片输入面板叠在 VTK 画布左上角，而不是切换页面。
    viewerStack->setStackingMode(QStackedLayout::StackAll);

#ifdef SONIC_GUI_WITH_VTK
    // VTK 渲染核心：一个 OpenGL widget、一个 render window、一个 renderer。
    impl_ = new Impl;
    impl_->widget = new QVTKOpenGLNativeWidget(viewerArea_);
    impl_->widget->setMouseTracking(false);
    impl_->window->AddRenderer(impl_->renderer);
    impl_->window->SetMultiSamples(0);
    impl_->renderer->SetPreserveColorBuffer(false);
    impl_->renderer->SetPreserveDepthBuffer(false);
    impl_->renderer->SetErase(true);
    impl_->widget->setRenderWindow(impl_->window);
    auto interactorStyle = createParaViewInteractorStyle();
    interactorStyle->SetDefaultRenderer(impl_->renderer);
    // 启动时就绑定当前 renderer，避免首次鼠标进入窗口时 VTK 状态不完整。
    interactorStyle->SetCurrentRenderer(impl_->renderer);
    impl_->widget->interactor()->SetInteractorStyle(interactorStyle);
    const QColor canvas(QString::fromLatin1(workspaceBackground));
    impl_->renderer->SetBackground(canvas.redF(), canvas.greenF(), canvas.blueF());
    impl_->lookupTable->SetHueRange(0.66, 0.0);
    impl_->lookupTable->SetSaturationRange(0.86, 0.88);
    impl_->lookupTable->SetValueRange(0.92, 0.96);
    impl_->lookupTable->Build();
    impl_->scalarBar->SetLookupTable(impl_->lookupTable);
    impl_->scalarBar->SetNumberOfLabels(5);
    impl_->scalarBar->SetMaximumWidthInPixels(84);
    impl_->scalarBar->SetPosition(0.88, 0.16);
    impl_->scalarBar->SetWidth(0.08);
    impl_->scalarBar->SetHeight(0.68);
    impl_->scalarBar->GetTitleTextProperty()->SetColor(0.22, 0.20, 0.16);
    impl_->scalarBar->GetLabelTextProperty()->SetColor(0.22, 0.20, 0.16);
    impl_->scalarBar->GetTitleTextProperty()->SetFontSize(12);
    impl_->scalarBar->GetLabelTextProperty()->SetFontSize(10);
    viewerStack->addWidget(impl_->widget);

    // Slice 按钮打开的小坐标条。坐标框只负责输入切片平面经过的点，
    // 法向在点击“确定”时取当前相机朝向，贴近 ParaView 当前视角切片的使用习惯。
    slicePanel_ = new QWidget(viewerArea_);
    slicePanel_->setObjectName(QStringLiteral("slicePlanePanel"));
    slicePanel_->setFixedWidth(228);
    auto* sliceLayout = new QGridLayout(slicePanel_);
    sliceLayout->setContentsMargins(6, 5, 6, 5);
    sliceLayout->setHorizontalSpacing(4);
    sliceLayout->setVerticalSpacing(4);

    auto makeCoordinateInput = [this](const QString& name) {
        auto* input = new QDoubleSpinBox(slicePanel_);
        input->setObjectName(name);
        input->setDecimals(4);
        input->setButtonSymbols(QAbstractSpinBox::NoButtons);
        input->setKeyboardTracking(false);
        input->setFixedSize(54, 24);
        return input;
    };
    auto* xLabel = new QLabel(QStringLiteral("X"), slicePanel_);
    auto* yLabel = new QLabel(QStringLiteral("Y"), slicePanel_);
    auto* zLabel = new QLabel(QStringLiteral("Z"), slicePanel_);
    xLabel->setFixedWidth(10);
    yLabel->setFixedWidth(10);
    zLabel->setFixedWidth(10);
    sliceXInput_ = makeCoordinateInput(QStringLiteral("sliceXInput"));
    sliceYInput_ = makeCoordinateInput(QStringLiteral("sliceYInput"));
    sliceZInput_ = makeCoordinateInput(QStringLiteral("sliceZInput"));
    auto* applyButton = new QPushButton(QStringLiteral("确定"), slicePanel_);
    auto* cancelButton = new QPushButton(QStringLiteral("取消"), slicePanel_);
    applyButton->setObjectName(QStringLiteral("primaryButton"));
    applyButton->setFixedSize(42, 24);
    cancelButton->setFixedSize(42, 24);
    sliceLayout->addWidget(xLabel, 0, 0);
    sliceLayout->addWidget(sliceXInput_, 0, 1);
    sliceLayout->addWidget(yLabel, 0, 2);
    sliceLayout->addWidget(sliceYInput_, 0, 3);
    sliceLayout->addWidget(zLabel, 0, 4);
    sliceLayout->addWidget(sliceZInput_, 0, 5);
    sliceLayout->addWidget(cancelButton, 1, 3, 1, 2);
    sliceLayout->addWidget(applyButton, 1, 5);
    slicePanel_->hide();
    viewerStack->addWidget(slicePanel_);
    viewerStack->setAlignment(slicePanel_, Qt::AlignLeft | Qt::AlignTop);

    connect(applyButton, &QPushButton::clicked,
            this, &VTKView::applySliceFromPanel);
    connect(cancelButton, &QPushButton::clicked,
            this, &VTKView::closeSlicePanel);
    // 全局过滤空鼠标移动，避免普通划过 3D 窗口时触发相机动作。
    qApp->installEventFilter(this);
#else
    placeholder_ = new QLabel(
        QStringLiteral("VTK 预览尚未启用\n\n安装带 Qt 支持的 VTK 后重新配置项目，"
                       "这里会直接显示 .vts / .vtm 网格。"),
        viewerArea_);
    placeholder_->setAlignment(Qt::AlignCenter);
    placeholder_->setObjectName(QStringLiteral("viewerPlaceholder"));
    viewerStack->addWidget(placeholder_);
#endif
    root->addWidget(viewerArea_, 1);

    // 工具栏只发信号，真正的 VTK 状态切换都集中在 VTKView 内部完成。
    connect(toolbar_, &ViewerToolbar::resetCameraRequested,
            this, &VTKView::resetCamera);
    connect(toolbar_, &ViewerToolbar::sliceToggled,
            this, &VTKView::setSliceEnabled);
    connect(toolbar_, &ViewerToolbar::scalarChanged,
            this, &VTKView::setScalarField);
    connect(toolbar_, &ViewerToolbar::displayModeChanged,
            this, &VTKView::setDisplayMode);
    connect(toolbar_, &ViewerToolbar::perspectiveChanged,
            this, &VTKView::setPerspectiveEnabled);
    connect(toolbar_, &ViewerToolbar::viewDirectionRequested,
            this, &VTKView::setCameraDirection);
    connect(toolbar_, &ViewerToolbar::playbackToggled,
            this, &VTKView::setPlaybackEnabled);
    toolbar_->setPlaybackRateHandler(
        [this](int framesPerSecond) { setPlaybackRate(framesPerSecond); });
    connect(toolbar_, &ViewerToolbar::previousTimeStepRequested,
            this, &VTKView::showPreviousTimeStep);
    connect(toolbar_, &ViewerToolbar::nextTimeStepRequested,
            this, &VTKView::showNextTimeStep);
    connect(toolbar_, &ViewerToolbar::firstTimeStepRequested,
            this, &VTKView::showFirstTimeStep);
    connect(toolbar_, &ViewerToolbar::lastTimeStepRequested,
            this, &VTKView::showLastTimeStep);
    connect(resultWatcher_, &QFileSystemWatcher::directoryChanged,
            this, [this] { scheduleResultRefresh(); });
    connect(resultWatcher_, &QFileSystemWatcher::fileChanged,
            this, [this] { scheduleResultRefresh(); });
    connect(resultReloadTimer_, &QTimer::timeout,
            this, &VTKView::refreshResult);
    connect(playbackTimer_, &QTimer::timeout,
            this, &VTKView::advancePlayback);
}

VTKView::~VTKView()
{
#ifdef SONIC_GUI_WITH_VTK
    qApp->removeEventFilter(this);
    delete impl_;
#endif
}

void VTKView::requestRender()
{
#ifdef SONIC_GUI_WITH_VTK
    if (impl_->renderPending) return;
    impl_->renderPending = true;
    // A tab switch can update actors before Qt has prepared its OpenGL framebuffer.
    QTimer::singleShot(0, this, [this] {
        impl_->renderPending = false;
        auto* widget = impl_->widget;
        if (!widget->isVisible()) return;
        if (widget->isValid() && impl_->window->GetReadyForRendering())
            impl_->window->Render();
        else
            widget->update();
    });
#endif
}

bool VTKView::vtkAvailable() const
{
#ifdef SONIC_GUI_WITH_VTK
    return true;
#else
    return false;
#endif
}

bool VTKView::eventFilter(QObject* watched, QEvent* event)
{
#ifdef SONIC_GUI_WITH_VTK
    if (watched == impl_->widget && event->type() == QEvent::Show) requestRender();
    if (geometryPicking_ && watched == impl_->widget && event->type() == QEvent::MouseButtonPress) {
        const auto* mouse = static_cast<QMouseEvent*>(event);
        if (mouse->button() == Qt::LeftButton) {
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
            emit geometryPicked(mouse->position());
#else
            emit geometryPicked(mouse->localPos());
#endif
            return true;
        }
    }
    if (sketchActive_ && watched == impl_->widget) {
        auto* camera = impl_->renderer->GetActiveCamera();
        switch (event->type()) {
        case QEvent::MouseButtonPress: {
            auto* mouse = static_cast<QMouseEvent*>(event);
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
            const auto point = mouse->position();
#else
            const auto point = mouse->localPos();
#endif
            if (mouse->button() == Qt::LeftButton) emit sketchPressed(point);
            if (mouse->button() == Qt::MiddleButton) {
                sketchPanning_ = true;
                panFrom_ = point;
            }
            return true;
        }
        case QEvent::MouseButtonRelease:
            sketchPanning_ = false;
            return true;
        case QEvent::MouseButtonDblClick:
            return true;
        case QEvent::MouseMove: {
            auto* mouse = static_cast<QMouseEvent*>(event);
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
            const auto point = mouse->position();
#else
            const auto point = mouse->localPos();
#endif
            if (sketchPanning_) {
                const auto from = sketchWorldAt(panFrom_);
                const auto to = sketchWorldAt(point);
                if (from && to) {
                    const auto delta = *from - *to;
                    const auto position = camera->GetPosition();
                    const auto focal = camera->GetFocalPoint();
                    camera->SetPosition(position[0]+delta.x,position[1]+delta.y,position[2]+delta.z);
                    camera->SetFocalPoint(focal[0]+delta.x,focal[1]+delta.y,focal[2]+delta.z);
                    requestRender();
                }
                panFrom_ = point;
            }
            emit sketchMoved(point);
            return true;
        }
        case QEvent::HoverMove: {
            if (!sketchPanning_) {
                const auto* hover = static_cast<QHoverEvent*>(event);
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
                emit sketchMoved(hover->position());
#else
                emit sketchMoved(hover->posF());
#endif
            }
            return true;
        }
        case QEvent::Leave:
            emit sketchLeft();
            break;
        case QEvent::Wheel: {
            const auto* wheel = static_cast<QWheelEvent*>(event);
            const double factor = std::pow(1.12, -wheel->angleDelta().y()/120.0);
            camera->SetParallelScale(camera->GetParallelScale()*factor);
#if QT_VERSION >= QT_VERSION_CHECK(5, 14, 0)
            emit sketchMoved(wheel->position());
#else
            emit sketchMoved(wheel->posF());
#endif
            requestRender();
            return true;
        }
        case QEvent::KeyPress:
        case QEvent::NativeGesture:
        case QEvent::TabletMove:
            return true;
        default:
            break;
        }
    }
    // Filter VTK interaction on the canvas only. QWidgetWindow must receive
    // mouse moves first so Qt can dispatch them to the sketch widget.
    if (watched == impl_->widget && impl_->widget->isVisible()) {
        // QVTK 在不同平台上会把 hover/tablet/native gesture 转成相机事件。
        // 这里吞掉“没有按键”的移动类事件，保留按住左/右键时的正常交互。
        if (event->type() == QEvent::MouseMove
            || event->type() == QEvent::HoverMove
            || event->type() == QEvent::TabletMove
            || event->type() == QEvent::NativeGesture) {
            if (event->type() == QEvent::MouseMove) {
                auto* mouseEvent = static_cast<QMouseEvent*>(event);
                if (mouseEvent->buttons() != Qt::NoButton) {
                    return QWidget::eventFilter(watched, event);
                }
            } else if (QApplication::mouseButtons() != Qt::NoButton) {
                return QWidget::eventFilter(watched, event);
            }
            return true;
        }
    }
#endif
    return QWidget::eventFilter(watched, event);
}

void VTKView::lookAtSketch(Math::Vector3 origin, Math::Vector3 normal, Math::Vector3 up, double scale)
{
    sketchActive_ = true;
#ifdef SONIC_GUI_WITH_VTK
    impl_->widget->setMouseTracking(true);
    impl_->widget->setAttribute(Qt::WA_Hover, true);
    if (impl_->geometryLineActor) impl_->geometryLineActor->VisibilityOff();
    if (impl_->geometryVertexActor) impl_->geometryVertexActor->VisibilityOff();
    if (impl_->geometryDefaultFaceActor) impl_->geometryDefaultFaceActor->VisibilityOff();
    auto* camera = impl_->renderer->GetActiveCamera();
    camera->ParallelProjectionOn();
    camera->SetParallelScale(scale);
    camera->SetFocalPoint(origin.x, origin.y, origin.z);
    const auto eye = origin + normal*10.0;
    camera->SetPosition(eye.x, eye.y, eye.z);
    camera->SetViewUp(up.x, up.y, up.z);
    camera->SetClippingRange(0.01, 100.0);
    requestRender();
#else
    Q_UNUSED(origin);
    Q_UNUSED(normal);
    Q_UNUSED(up);
    Q_UNUSED(scale);
#endif
}

void VTKView::showBodyCamera()
{
    sketchActive_ = false;
    sketchPanning_ = false;
#ifdef SONIC_GUI_WITH_VTK
    impl_->widget->setMouseTracking(false);
    impl_->widget->setAttribute(Qt::WA_Hover, false);
    drawSketchCursor({});
    if (impl_->geometryLineActor) {
        impl_->geometryLineActor->VisibilityOn();
        impl_->geometryLineActor->GetProperty()->SetOpacity(1.0);
    }
    drawSketchReferences({});
    if (impl_->geometryVertexActor) impl_->geometryVertexActor->VisibilityOn();
    if (impl_->geometryDefaultFaceActor) impl_->geometryDefaultFaceActor->VisibilityOn();
    auto* camera = impl_->renderer->GetActiveCamera();
    camera->SetParallelProjection(!perspectiveEnabled_);
    camera->SetPosition(3, -4, 3);
    camera->SetFocalPoint(0, 0, 0);
    camera->SetViewUp(0, 0, 1);
    impl_->renderer->ResetCamera();
    requestRender();
#endif
}

void VTKView::setSketchReferencesVisible(bool visible)
{
#ifdef SONIC_GUI_WITH_VTK
    if (impl_->geometryDataReady && impl_->geometryLineActor) {
        impl_->geometryLineActor->SetVisibility(visible);
        impl_->geometryLineActor->GetProperty()->SetOpacity(visible ? 0.27 : 1.0);
    }
    requestRender();
#else
    Q_UNUSED(visible);
#endif
}

void VTKView::drawSketchReferences(const std::vector<std::vector<Math::Vector3>>& paths)
{
#ifdef SONIC_GUI_WITH_VTK
    std::vector<Math::Vector3> points;
    std::vector<std::vector<Math::Vector3>> lines;
    for (const auto& path : paths) {
        if (path.size() == 1) points.push_back(path.front());
        else if (!path.empty()) lines.push_back(path);
    }
    impl_->drawSketchActor(impl_->sketchReferenceActor, points, lines, 0.52, 0.55, 0.57, 1.2);
    if (sketchActive_) {
        const auto* bounds = impl_->renderer->ComputeVisiblePropBounds();
        auto* camera = impl_->renderer->GetActiveCamera();
        const auto* focal = camera->GetFocalPoint();
        const auto* direction = camera->GetDirectionOfProjection();
        const Math::Vector3 origin{focal[0], focal[1], focal[2]};
        const Math::Vector3 normal{-direction[0], -direction[1], -direction[2]};
        double front = 0.0, back = 0.0;
        if (bounds[0] <= bounds[1]) {
            for (int x : {0, 1}) for (int y : {2, 3}) for (int z : {4, 5}) {
                const auto depth = dot(Math::Vector3{bounds[x], bounds[y], bounds[z]} - origin, normal);
                front = std::max(front, depth);
                back = std::min(back, depth);
            }
        }
        const double padding = std::max(1.0, 0.05*(front-back));
        const double distance = std::max(10.0, front + padding);
        const auto position = origin + normal*distance;
        camera->SetPosition(position.x, position.y, position.z);
        camera->SetClippingRange(0.5*padding, distance - back + padding);
    }
    requestRender();
#else
    Q_UNUSED(paths);
#endif
}

std::optional<Math::Vector3> VTKView::sketchWorldAt(QPointF pixel) const
{
#ifdef SONIC_GUI_WITH_VTK
    if (!sketchActive_ || !impl_->widget->width() || !impl_->widget->height()) return {};
    auto* renderer = impl_->renderer.GetPointer();
    const auto* dimensions = impl_->window->GetSize();
    const double x = pixel.x() * dimensions[0]/impl_->widget->width();
    const double y = (impl_->widget->height()-pixel.y()) * dimensions[1]/impl_->widget->height();
    const auto* focus = renderer->GetActiveCamera()->GetFocalPoint();
    renderer->SetWorldPoint(focus[0],focus[1],focus[2],1);
    renderer->WorldToDisplay();
    const double depth = renderer->GetDisplayPoint()[2];
    renderer->SetDisplayPoint(x,y,depth);
    renderer->DisplayToWorld();
    const auto* p = renderer->GetWorldPoint();
    if (p[3] != 0) return Math::Vector3{p[0]/p[3],p[1]/p[3],p[2]/p[3]};
#else
    Q_UNUSED(pixel);
#endif
    return {};
}

QPointF VTKView::sketchScreenAt(Math::Vector3 position) const
{
#ifdef SONIC_GUI_WITH_VTK
    auto* renderer = impl_->renderer.GetPointer();
    const auto* dimensions = impl_->window->GetSize();
    if (!dimensions[0] || !dimensions[1]) return {};
    renderer->SetWorldPoint(position.x,position.y,position.z,1);
    renderer->WorldToDisplay();
    const auto* p = renderer->GetDisplayPoint();
    return {p[0] * impl_->widget->width()/dimensions[0],
            impl_->widget->height() - p[1] * impl_->widget->height()/dimensions[1]};
#else
    Q_UNUSED(position);
    return {};
#endif
}

#ifdef SONIC_GUI_WITH_VTK
void VTKView::Impl::drawSketchActor(vtkSmartPointer<vtkActor>& actor,
                                   const std::vector<Math::Vector3>& vertices,
                                   const std::vector<std::vector<Math::Vector3>>& paths,
                                   double r, double g, double b, double width, bool fill)
{
    if (actor) renderer->RemoveActor(actor);
    actor = nullptr;
    if (vertices.empty() && paths.empty()) return;
    vtkNew<vtkPoints> positions;
    positions->SetDataTypeToDouble();
    vtkNew<vtkCellArray> markers;
    vtkNew<vtkCellArray> lines;
    for (auto p : vertices) {
        const auto id = positions->InsertNextPoint(p.x,p.y,p.z);
        markers->InsertNextCell(1, &id);
    }
    for (const auto& path : paths) {
        lines->InsertNextCell(static_cast<vtkIdType>(path.size()));
        for (auto p : path)
            lines->InsertCellPoint(positions->InsertNextPoint(p.x,p.y,p.z));
    }
    vtkNew<vtkPolyData> data;
    data->SetPoints(positions);
    data->SetVerts(markers);
    if (fill) data->SetPolys(lines);
    else data->SetLines(lines);
    vtkNew<vtkPolyDataMapper> mapper;
    mapper->SetInputData(data);
    actor = vtkSmartPointer<vtkActor>::New();
    actor->SetMapper(mapper);
    actor->GetProperty()->SetColor(r,g,b);
    actor->GetProperty()->SetLineWidth(width);
    actor->GetProperty()->SetPointSize(6);
    actor->GetProperty()->LightingOff();
    renderer->AddActor(actor);
}
#endif

void VTKView::drawSketchCursor(const std::vector<std::vector<Math::Vector3>>& paths)
{
#ifdef SONIC_GUI_WITH_VTK
    if (paths.empty()) {
        if (impl_->sketchCursorActor && impl_->sketchCursorActor->GetVisibility()) {
            impl_->sketchCursorActor->VisibilityOff();
            requestRender();
        }
        return;
    }

    if (!impl_->sketchCursorActor) {
        impl_->sketchCursorData = vtkSmartPointer<vtkPolyData>::New();
        vtkNew<vtkPolyDataMapper2D> mapper;
        vtkNew<vtkCoordinate> coordinate;
        coordinate->SetCoordinateSystemToWorld();
        mapper->SetTransformCoordinate(coordinate);
        mapper->TransformCoordinateUseDoubleOn();
        mapper->SetInputData(impl_->sketchCursorData);
        impl_->sketchCursorActor = vtkSmartPointer<vtkActor2D>::New();
        impl_->sketchCursorActor->SetMapper(mapper);
        auto* style = impl_->sketchCursorActor->GetProperty();
        style->SetColor(0.84, 0.34, 0.08);
        style->SetLineWidth(2.5);
        style->SetDisplayLocationToForeground();
        impl_->renderer->AddViewProp(impl_->sketchCursorActor);
    }

    vtkNew<vtkPoints> points;
    points->SetDataTypeToDouble();
    vtkNew<vtkCellArray> lines;
    for (const auto& path : paths) {
        lines->InsertNextCell(static_cast<vtkIdType>(path.size()));
        for (const auto& p : path)
            lines->InsertCellPoint(points->InsertNextPoint(p.x, p.y, p.z));
    }
    impl_->sketchCursorData->SetPoints(points);
    impl_->sketchCursorData->SetLines(lines);
    impl_->sketchCursorActor->VisibilityOn();
    requestRender();
#else
    Q_UNUSED(paths);
#endif
}

void VTKView::drawSketch(const std::vector<Math::Vector3>& points,
                         const std::vector<std::vector<Math::Vector3>>& edges,
                         const std::vector<std::vector<Math::Vector3>>& selection,
                         const std::vector<std::vector<Math::Vector3>>& filled)
{
#ifdef SONIC_GUI_WITH_VTK
    auto fillPaths = filled;
    auto* camera = impl_->renderer->GetActiveCamera();
    const auto* direction = camera->GetDirectionOfProjection();
    const double offset = 1e-4 * camera->GetParallelScale();
    // Place the fill just behind the authored lines to keep their depth ordering.
    for (auto& polygon : fillPaths)
        for (auto& point : polygon)
            point = point + Math::Vector3{direction[0], direction[1], direction[2]} * offset;
    impl_->drawSketchActor(impl_->sketchFillActor, {}, fillPaths, 0.78, 0.93, 0.79, 1.0, true);
    impl_->drawSketchActor(impl_->sketchActor,points,edges,0.08,0.25,0.49,1.8);
    impl_->drawSketchActor(impl_->sketchSelectionActor,{},selection,0.83,0.28,0.05,3.5);
    if (!sketchActive_) impl_->renderer->ResetCameraClippingRange();
    requestRender();
#else
    Q_UNUSED(points);
    Q_UNUSED(edges);
    Q_UNUSED(selection);
    Q_UNUSED(filled);
#endif
}

void VTKView::setGeometryPicking(bool enabled)
{
    geometryPicking_ = enabled;
#ifdef SONIC_GUI_WITH_VTK
    if (enabled) impl_->widget->setCursor(Qt::CrossCursor);
    else impl_->widget->unsetCursor();
#endif
}

std::optional<std::array<double, 3>> VTKView::projectGeometryPoint(Math::Vector3 position) const
{
#ifdef SONIC_GUI_WITH_VTK
    const auto* size = impl_->window->GetSize();
    if (!size[0] || !size[1]) return std::nullopt;
    auto* renderer = impl_->renderer.GetPointer();
    renderer->SetWorldPoint(position.x, position.y, position.z, 1);
    renderer->WorldToDisplay();
    const auto* p = renderer->GetDisplayPoint();
    if (p[2] >= 0.0 && p[2] <= 1.0)
        return std::array<double, 3>{p[0] * impl_->widget->width() / size[0],
            impl_->widget->height() - p[1] * impl_->widget->height() / size[1], p[2]};
#else
    Q_UNUSED(position);
#endif
    return std::nullopt;
}

void VTKView::fitGeometry()
{
#ifdef SONIC_GUI_WITH_VTK
    impl_->renderer->ResetCamera();
    requestRender();
#endif
}

bool VTKView::loadNativeGeometry(const QString& path, QString* error, bool seeds)
{
    try {
        MeshParameters parameters;
        MeshIO::readParameters(path.toStdString(), parameters, true);
        return showNativeGeometry(parameters, error, seeds);
    } catch (const std::exception& e) {
        if (error) *error = QString::fromUtf8(e.what());
        return false;
    }
}

bool VTKView::showNativeGeometry(const MeshParameters& parameters, QString* error, bool seeds)
{
#ifdef SONIC_GUI_WITH_VTK
    if (parameters.blocks.empty()) return true;
    const auto& vertices = parameters.vertices;
    const double scale = parameters.scale;
    auto points = vtkSmartPointer<vtkPoints>::New();
    points->SetDataTypeToDouble();
    for (const auto& point : vertices)
        points->InsertNextPoint(scale * point.x, scale * point.y, scale * point.z);
    auto lines = vtkSmartPointer<vtkCellArray>::New();
    auto faces = vtkSmartPointer<vtkCellArray>::New();
    auto blockFaces = vtkSmartPointer<vtkCellArray>::New();
    auto cellColors = vtkSmartPointer<vtkUnsignedCharArray>::New();
    cellColors->SetName("GeometryColor");
    cellColors->SetNumberOfComponents(3);
    const auto addLine = [&lines, &cellColors](vtkIdType first, vtkIdType second,
                                               unsigned char r, unsigned char g,
                                               unsigned char b) {
        vtkIdType ids[2] = {first, second};
        lines->InsertNextCell(2, ids);
        const unsigned char color[3] = {r, g, b};
        cellColors->InsertNextTypedTuple(color);
    };
    const auto valid = [&vertices](int index) {
        return index >= 0 && static_cast<std::size_t>(index) < vertices.size();
    };
    const auto faceOwners = MeshGen::blockFaceOwners(parameters.blocks);


    static const int hexEdges[12][2] = {
        {0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6},
        {6, 7}, {7, 4}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
    auto blockIdArray = vtkSmartPointer<vtkIntArray>::New();
    blockIdArray->SetName("blockID");
    auto blockFaceIdArray = vtkSmartPointer<vtkIntArray>::New();
    blockFaceIdArray->SetName("blockID");
    vtkNew<vtkIntArray> blockSideArray;
    blockSideArray->SetName("blockSide");
    QHash<QPair<int, int>, int> arcOwners;
    for (const auto& edge : parameters.edges)
        arcOwners.insert(qMakePair(std::min(edge.v0, edge.v1), std::max(edge.v0, edge.v1)), -1);
    int blockIdx = 0;
    for (const auto& block:parameters.blocks) {
        const QVector<int> blockVertices{block.verts[0],block.verts[1],block.verts[2],block.verts[3],block.verts[4],block.verts[5],block.verts[6],block.verts[7]};
        for (const auto& edge : hexEdges) {
            const int first = blockVertices[edge[0]], last = blockVertices[edge[1]];
            if (!valid(first) || !valid(last)) continue;
            const auto key = qMakePair(std::min(first, last), std::max(first, last));
            auto arc = arcOwners.find(key);
            if (arc != arcOwners.end()) {
                if (arc.value() < 0) arc.value() = blockIdx;
            } else {
                addLine(first, last, 83, 91, 97);
                blockIdArray->InsertNextValue(blockIdx);
            }
        }
        ++blockIdx;
    }

    constexpr int arcSegments = Impl::geometryArcSegments;
    struct SampledArc {
        ArcGeometry geometry;
        int start;
        std::array<vtkIdType, arcSegments + 1> ids;
    };
    std::map<std::pair<int, int>, SampledArc> curves;
    for (const auto& edge : parameters.edges) {
        const int first = edge.v0, last = edge.v1;
        const int owner = arcOwners.value(qMakePair(std::min(first,last), std::max(first,last)));
        ArcGeometry arc;
        try {
            arcGeometry(vertices[first], vertices[last], edge.arcP, arc.center, arc.radius,
                        arc.axis, arc.angle, arc.startDir, arc.bitangent);
        } catch (const std::exception& exception) {
            if (error) *error = QString::fromUtf8(exception.what());
            return false;
        }
        SampledArc sampled{arc, first, {}};
        sampled.ids.front() = first;
        for (int i = 1; i <= arcSegments; ++i) {
            const auto point = arcPoint(arc.center, arc.radius, arc.startDir, arc.bitangent,
                                        arc.angle * i / arcSegments);
            sampled.ids[i] = i == arcSegments ? vtkIdType(last)
                : points->InsertNextPoint(scale * point.x, scale * point.y, scale * point.z);
            addLine(sampled.ids[i-1], sampled.ids[i], 37, 99, 235);
            blockIdArray->InsertNextValue(owner);
        }
        curves.emplace(std::minmax(first, last), std::move(sampled));
    }

    vtkNew<vtkPoints> seedPoints;
    seedPoints->SetDataTypeToDouble();
    if (seeds) {
        constexpr std::uint64_t maxMarkers = 2000000;
        std::uint64_t markerCount = 0;
        for (const auto& block : parameters.blocks)
            for (int count : block.cells) {
                markerCount += 4 * static_cast<std::uint64_t>(count);
                if (markerCount > maxMarkers) {
                    if (error) *error = QStringLiteral("布种预览最多支持 2,000,000 个边标记。");
                    return false;
                }
            }
        seedPoints->Allocate(markerCount);

        for (const auto& block : parameters.blocks) {
            for (int axis = 0; axis < 3; ++axis) {
                const int count = block.cells[axis];
                std::vector<double> centers(count);
                for (int i = 0; i < count; ++i) {
                    const double lo = MeshGen::blockAxisCoordinate(i, count + 1, block.grade[axis]);
                    const double hi = MeshGen::blockAxisCoordinate(i + 1, count + 1, block.grade[axis]);
                    if (!std::isfinite(lo) || !std::isfinite(hi) || hi <= lo) {
                        if (error) *error = QStringLiteral("布种间距超出可表示范围，请调整 cells 或 grading。");
                        return false;
                    }
                    centers[i] = (lo + hi) * 0.5;
                }
                for (const auto& segment : MeshGen::blockAxisEdges[axis]) {
                    const int first = block.verts[segment[0]], last = block.verts[segment[1]];
                    const auto a = vertices[first], b = vertices[last];
                    const auto curve = curves.find(std::minmax(first, last));
                    if (curve == curves.end()) {
                        for (double t : centers) {
                            const auto p = scale * (a + (b - a)*t);
                            seedPoints->InsertNextPoint(p.x, p.y, p.z);
                        }
                    } else {
                        const auto& arc = curve->second.geometry;
                        const int arcStart = curve->second.start;
                        for (double t : centers) {
                            const double angle = (first == arcStart ? t : 1 - t) * arc.angle;
                            const auto p = scale * arcPoint(arc.center, arc.radius, arc.startDir,
                                                           arc.bitangent, angle);
                            seedPoints->InsertNextPoint(p.x, p.y, p.z);
                        }
                    }
                }
            }
        }
    }

    // A display mesh bounded by the same sampled arcs as the wireframe.
    // A Coons patch interpolates the four edges and subtracts their shared corner blend.
    const auto sampleFace = [&](const MeshGen::BlockFace& face, auto append) {
        const std::array<std::pair<int, int>, 4> boundary{{
            {face[0], face[1]}, {face[3], face[2]},
            {face[0], face[3]}, {face[1], face[2]}
        }};
        std::array<const SampledArc*, 4> edgeArcs{};
        bool curved = false;
        for (int e = 0; e < 4; ++e) {
            const auto [a, b] = boundary[e];
            const auto found = curves.find(std::minmax(a, b));
            if (found == curves.end()) continue;
            edgeArcs[e] = &found->second;
            curved = true;
        }
        if (!curved) {
            append(std::array<vtkIdType, 4>{face[0], face[1], face[2], face[3]});
            return;
        }
        const auto interpolate = [](Vector3 a, Vector3 b, double t) {
            return a*(1-t) + b*t;
        };
        const auto pointAt = [&](vtkIdType id) {
            double p[3];
            points->GetPoint(id, p);
            return Vector3{p[0], p[1], p[2]};
        };
        std::array<std::array<vtkIdType, arcSegments + 1>, 4> samples;
        for (int e = 0; e < 4; ++e) {
            const auto [a, b] = boundary[e];
            samples[e].front() = a;
            samples[e].back() = b;
            for (int i = 1; i < arcSegments; ++i) {
                const auto* arc = edgeArcs[e];
                if (arc) {
                    samples[e][i] = arc->ids[arc->start == a ? i : arcSegments - i];
                } else {
                    const auto p = interpolate(pointAt(a), pointAt(b), double(i) / arcSegments);
                    samples[e][i] = points->InsertNextPoint(p.x, p.y, p.z);
                }
            }
        }
        std::array<std::array<vtkIdType, arcSegments + 1>, arcSegments + 1> grid;
        grid.front() = samples[0];
        grid.back() = samples[1];
        for (int j = 1; j < arcSegments; ++j) {
            grid[j].front() = samples[2][j];
            grid[j].back() = samples[3][j];
            const double v = double(j) / arcSegments;
            for (int i = 1; i < arcSegments; ++i) {
                const double u = double(i) / arcSegments;
                const auto horiz = interpolate(pointAt(samples[0][i]), pointAt(samples[1][i]), v);
                const auto vert = interpolate(pointAt(samples[2][j]), pointAt(samples[3][j]), u);
                const auto bilinear = interpolate(interpolate(pointAt(face[0]), pointAt(face[1]), u),
                                                  interpolate(pointAt(face[3]), pointAt(face[2]), u), v);
                const auto p = horiz + vert - bilinear;
                grid[j][i] = points->InsertNextPoint(p.x, p.y, p.z);
            }
        }
        for (int j = 0; j < arcSegments; ++j)
            for (int i = 0; i < arcSegments; ++i)
                append(std::array<vtkIdType, 4>{grid[j][i], grid[j][i+1], grid[j+1][i+1], grid[j+1][i]});
    };

    vtkNew<vtkCellArray> defaultFaces;
    vtkNew<vtkIntArray> shellIds;
    shellIds->SetName("blockID");
    for (std::size_t block = 0; block < parameters.blocks.size(); ++block) {
        for (int side = 0; side < MeshGen::hexFaces.size(); ++side) {
            const auto face = MeshGen::blockFace(parameters.blocks[block], side);
            const bool exterior = faceOwners.at(MeshGen::faceKey(face)) == 1;
            sampleFace(face, [&](const auto& ids) {
                blockFaces->InsertNextCell(ids.size(), ids.data());
                blockFaceIdArray->InsertNextValue(block);
                blockSideArray->InsertNextValue(side);
                if (exterior) {
                    defaultFaces->InsertNextCell(ids.size(), ids.data());
                    shellIds->InsertNextValue(block);
                }
            });
        }
    }

    auto patchIdArray = vtkSmartPointer<vtkIntArray>::New();
    patchIdArray->SetName("patchID");
    auto faceIdArray = vtkSmartPointer<vtkIntArray>::New();
    faceIdArray->SetName("faceID");
    int patchIdx=0;
    for(const auto& patch:parameters.facePatches) {
        int faceIdx=0;
        for(const auto& face:patch.faces) {
            sampleFace(face, [&](const auto& ids) {
                faces->InsertNextCell(ids.size(), ids.data());
                patchIdArray->InsertNextValue(patchIdx);
                faceIdArray->InsertNextValue(faceIdx);
            });
            ++faceIdx;
        }
        ++patchIdx;
    }

    if (impl_->geometryVertexActor) impl_->renderer->RemoveActor(impl_->geometryVertexActor);
    vtkPoints* markerPoints = seeds ? seedPoints.GetPointer() : points.GetPointer();
    const auto markerCount = seeds ? markerPoints->GetNumberOfPoints()
                                  : static_cast<vtkIdType>(vertices.size());
    vtkNew<vtkCellArray> vertexCells;
    for (vtkIdType id = 0; id < markerCount; ++id) vertexCells->InsertNextCell(1, &id);
    vtkNew<vtkPolyData> vertexData;
    vertexData->SetPoints(markerPoints);
    vertexData->SetVerts(vertexCells);
    vtkNew<vtkPolyDataMapper> vertexMapper;
    vertexMapper->SetInputData(vertexData);
    impl_->geometryVertexActor = vtkSmartPointer<vtkActor>::New();
    impl_->geometryVertexActor->SetMapper(vertexMapper);
    auto* vertexStyle = impl_->geometryVertexActor->GetProperty();
    vertexStyle->SetPointSize(6.0);
    if (seeds) {
        vertexStyle->SetColor(0.06, 0.52, 0.24);
        vertexStyle->RenderPointsAsSpheresOn();
        vertexStyle->LightingOff();
    } else {
        vertexStyle->SetColor(0.15, 0.23, 0.33);
    }
    auto polyData=vtkSmartPointer<vtkPolyData>::New();
    polyData->SetPoints(points);
    polyData->SetLines(lines);
    polyData->GetCellData()->AddArray(blockIdArray);
    polyData->GetCellData()->SetScalars(cellColors);
    impl_->geometryLineData = polyData;
    impl_->seedBlockVertices.clear();
    impl_->seedArcPaths.clear();
    if (seeds) {
        impl_->seedBlockVertices.reserve(parameters.blocks.size());
        for (const auto& block : parameters.blocks) {
            std::array<int, 8> ids;
            std::copy_n(block.verts, ids.size(), ids.begin());
            impl_->seedBlockVertices.push_back(ids);
        }
        for (const auto& [key, curve] : curves)
            impl_->seedArcPaths.emplace(key, curve.ids);
    }
    auto blockData = vtkSmartPointer<vtkPolyData>::New();
    blockData->SetPoints(points);
    blockData->SetPolys(blockFaces);
    blockData->GetCellData()->AddArray(blockFaceIdArray);
    blockData->GetCellData()->AddArray(blockSideArray);
    impl_->geometryBlockData = blockData;
    auto patchData = vtkSmartPointer<vtkPolyData>::New();
    patchData->SetPoints(points);
    patchData->GetCellData()->AddArray(patchIdArray);
    patchData->GetCellData()->AddArray(faceIdArray);
    patchData->SetPolys(faces);
    impl_->geometryPatchData = patchData;
    auto defaultFaceData = vtkSmartPointer<vtkPolyData>::New();
    defaultFaceData->SetPoints(points);
    defaultFaceData->SetPolys(defaultFaces);
    defaultFaceData->GetCellData()->AddArray(shellIds);
    clearHighlight();
    impl_->geometryShell = defaultFaceData;
    impl_->geometryFaceColors = vtkSmartPointer<vtkUnsignedCharArray>::New();
    impl_->geometryFaceColors->SetName("BodyColor");
    impl_->geometryFaceColors->SetNumberOfComponents(3);
    impl_->geometryFaceColors->SetNumberOfTuples(shellIds->GetNumberOfValues());
    impl_->geometryShell->GetCellData()->SetScalars(impl_->geometryFaceColors);
    const bool firstGeometryLoad = !impl_->geometryDataReady;
    if (!impl_->geometryLineMapper) {
        impl_->geometryLineMapper = vtkSmartPointer<vtkPolyDataMapper>::New();
        impl_->geometryLineMapper->SetScalarModeToUseCellData();
        impl_->geometryLineMapper->ScalarVisibilityOff();
        impl_->geometryLineActor = vtkSmartPointer<vtkActor>::New();
        impl_->geometryLineActor->SetMapper(impl_->geometryLineMapper);
        impl_->geometryLineActor->GetProperty()->SetColor(0.05, 0.05, 0.05);
        impl_->geometryLineActor->GetProperty()->SetOpacity(1.0);
        impl_->geometryLineActor->GetProperty()->SetLineWidth(1.5);
    }
    if (!impl_->geometryPatchMapper) {
        impl_->geometryPatchMapper = vtkSmartPointer<vtkPolyDataMapper>::New();
        impl_->geometryPatchMapper->ScalarVisibilityOff();
        impl_->geometryPatchActor = vtkSmartPointer<vtkActor>::New();
        impl_->geometryPatchActor->SetMapper(impl_->geometryPatchMapper);
        impl_->geometryPatchActor->GetProperty()->SetOpacity(1.0);
        impl_->geometryPatchActor->GetProperty()->SetColor(1.0, 1.0, 1.0);
    }
    if (!impl_->geometryDefaultFaceMapper) {
        impl_->geometryDefaultFaceMapper = vtkSmartPointer<vtkPolyDataMapper>::New();
        impl_->geometryDefaultFaceMapper->SetScalarModeToUseCellData();
        impl_->geometryDefaultFaceMapper->SetColorModeToDirectScalars();
        impl_->geometryDefaultFaceActor = vtkSmartPointer<vtkActor>::New();
        impl_->geometryDefaultFaceActor->SetMapper(impl_->geometryDefaultFaceMapper);
        impl_->geometryDefaultFaceActor->GetProperty()->SetOpacity(1.0);
        impl_->geometryDefaultFaceActor->GetProperty()->SetColor(0.72, 0.86, 0.97);
    }
    impl_->geometryLineMapper->SetInputData(polyData);
    impl_->geometryPatchMapper->SetInputData(patchData);
    impl_->geometryDefaultFaceMapper->SetInputData(defaultFaceData);
    impl_->geometryDataReady = true;
    impl_->geometryPatchActor->GetProperty()->SetOpacity(1.0);
    // 几何预览的面不依赖光源方向，否则无显式法向的背面会被误绘成黑色。
    impl_->geometryPatchActor->GetProperty()->SetAmbient(1.0);
    impl_->geometryPatchActor->GetProperty()->SetDiffuse(0.0);
    auto backface = vtkSmartPointer<vtkProperty>::New();
    // 面朝镜头时为橙色；背对镜头时为紫色，便于确认 patch 的朝向。
    impl_->geometryPatchActor->GetProperty()->SetColor(1.0, 1.0, 1.0);
    backface->SetColor(1.0, 1.0, 1.0);
    backface->SetOpacity(1.0);
    backface->SetAmbient(1.0);
    backface->SetDiffuse(0.0);
    impl_->geometryPatchActor->SetBackfaceProperty(backface);
    impl_->geometryDefaultFaceActor->GetProperty()->SetColor(0.72, 0.86, 0.97);
    impl_->geometryDefaultFaceActor->GetProperty()->SetOpacity(1.0);
    impl_->geometryDefaultFaceActor->GetProperty()->SetAmbient(1.0);
    impl_->geometryDefaultFaceActor->GetProperty()->SetDiffuse(0.0);
    auto defaultBackface = vtkSmartPointer<vtkProperty>::New();
    defaultBackface->SetColor(0.98, 0.79, 0.86);
    defaultBackface->SetOpacity(1.0);
    defaultBackface->SetAmbient(1.0);
    defaultBackface->SetDiffuse(0.0);
    impl_->geometryDefaultFaceActor->SetBackfaceProperty(defaultBackface);
    sliceEnabled_ = false;
    if (impl_->geometrySceneVisible || !impl_->actor) {
        showGeometryScene();
        if (firstGeometryLoad) impl_->renderer->ResetCamera();
        impl_->renderer->ResetCameraClippingRange();
        requestRender();
    }
    emit statusMessage(seeds ? QStringLiteral("布种预览：%1 个边标记").arg(markerCount)
                             : QStringLiteral("Geometry：%1 顶点").arg(vertices.size()));
    return true;
#else
    Q_UNUSED(parameters);
    Q_UNUSED(seeds);
    if (error) *error = QStringLiteral("当前构建未启用 VTK，无法显示三维 Geometry 预览");
    return false;
#endif
}

bool VTKView::loadFile(const QString& path, QString* error)
{
    meshModel_ = false;
    // PVD 是时间序列索引文件，真正的数据文件在 DataSet::file 属性里。
    const QFileInfo requested(path);
    if (requested.suffix().compare(QStringLiteral("pvd"),
                                   Qt::CaseInsensitive) == 0) {
        preferredPvd_ = requested.absoluteFilePath();
        return loadPvd(preferredPvd_, error);
    }

    setPlaybackEnabled(false);
    timeFrames_.clear();
    currentFrameIndex_ = -1;
    loadedPvdPath_.clear();
    preferredPvd_.clear();
    updateTimeControls();
    const bool loaded =
        loadDataFile(requested.absoluteFilePath(), error, true, false);
    if (loaded && visualizationLoadedHandler_) {
        visualizationLoadedHandler_(requested.absoluteFilePath());
    }
    return loaded;
}

bool VTKView::loadMeshModel(const QStringList& paths, QString* error)
{
    if (paths.isEmpty()) return false;
    meshModel_ = true;
    setDisplayMode(ViewerDisplayMode::Mesh);
    const bool sfm = paths.size() > 1
        || QFileInfo(paths.front()).suffix().compare("sfm", Qt::CaseInsensitive) == 0;
    return loadDataFile(paths.front(), error, true, false, sfm ? &paths : nullptr);
}

bool VTKView::loadDataFile(const QString& path,
                           QString* error,
                           bool resetView,
                           bool fromTimeSeries,
                           const QStringList* meshFiles)
{
#ifdef SONIC_GUI_WITH_VTK
    // 时间序列换帧必须严格保留用户相机；不能依赖 mapper/actor 更换过程中
    // VTK 的隐式状态，因为它可能重新计算距离并表现成画面逐帧缩小。
    double savedPosition[3] = {0.0, 0.0, 1.0};
    double savedFocalPoint[3] = {0.0, 0.0, 0.0};
    double savedViewUp[3] = {0.0, 1.0, 0.0};
    double savedClippingRange[2] = {0.01, 1000.0};
    double savedParallelScale = 1.0;
    double savedViewAngle = 30.0;
    int savedParallelProjection = 0;
    vtkCamera* savedCamera = impl_->renderer->GetActiveCamera();
    if (!resetView && savedCamera) {
        savedCamera->GetPosition(savedPosition);
        savedCamera->GetFocalPoint(savedFocalPoint);
        savedCamera->GetViewUp(savedViewUp);
        savedCamera->GetClippingRange(savedClippingRange);
        savedParallelScale = savedCamera->GetParallelScale();
        savedViewAngle = savedCamera->GetViewAngle();
        savedParallelProjection = savedCamera->GetParallelProjection();
    }
    const QFileInfo info(path);
    if (!info.isFile()) {
        if (error) *error = QStringLiteral("结果文件不存在：%1").arg(path);
        return false;
    }

    const QString suffix = info.suffix().toLower();
    vtkSmartPointer<vtkDataSet> sourceData;
    vtkSmartPointer<vtkPolyData> surfaceData;
    QStringList sfmSetLabels;

    // 不同 VTK 文件格式读进来的数据类型不同，这里统一转换到：
    // sourceData = 可切片的原始数据；surfaceData = 当前完整外表面显示数据。
    if (meshFiles || suffix == QStringLiteral("sfm")) {
        const SfmPreview preview = readSfmPreview(
            meshFiles ? *meshFiles : QStringList{info.absoluteFilePath()}, !meshModel_, error);
        if (!preview.grid) return false;
        sourceData = preview.grid;
        surfaceData = surfaceFromDataSet(sourceData);
        if (!preview.setLabels.isEmpty()) {
            selectedScalar_ = QStringLiteral("SetID");
            sfmSetLabels = preview.setLabels;
        }
    } else if (suffix == QStringLiteral("vts")) {
        vtkNew<vtkXMLStructuredGridReader> reader;
        reader->SetFileName(info.absoluteFilePath().toUtf8().constData());
        reader->Update();
        sourceData = copyDataSet(reader->GetOutput());
        surfaceData = surfaceFromDataSet(sourceData);
    } else if (suffix == QStringLiteral("vtu")) {
        vtkNew<vtkXMLUnstructuredGridReader> reader;
        reader->SetFileName(info.absoluteFilePath().toUtf8().constData());
        reader->Update();
        sourceData = copyDataSet(reader->GetOutput());
        surfaceData = surfaceFromDataSet(sourceData);
    } else if (suffix == QStringLiteral("vtm")) {
        vtkNew<vtkXMLMultiBlockDataReader> reader;
        reader->SetFileName(info.absoluteFilePath().toUtf8().constData());
        reader->Update();
        surfaceData = surfaceFromAlgorithm(reader->GetOutputPort());
        sourceData = surfaceData;
    } else if (suffix == QStringLiteral("stl")) {
        vtkNew<vtkSTLReader> reader;
        reader->SetFileName(info.absoluteFilePath().toUtf8().constData());
        reader->Update();
        surfaceData = copyPolyData(reader->GetOutput());
        sourceData = surfaceData;
    } else {
        if (error) {
            *error = QStringLiteral(
                "仅支持 .sfm、.vts、.vtu、.vtm 和 .stl 文件");
        }
        return false;
    }

    if(impl_->geometrySceneVisible && (suffix=="vts" || suffix=="vtu" || suffix=="vtm"))
        selectedScalar_.clear(); // A geometry label is not a result-variable preference.

    const bool reuseStaticGeometry =
        fromTimeSeries
        && topologyPvdPath_ == loadedPvdPath_
        && impl_->actor && !impl_->geometrySceneVisible
        && sameGeometry(impl_->sourceData, sourceData)
        && sameGeometry(impl_->surfaceData, surfaceData);
    if (reuseStaticGeometry) {
        copyFrameArrays(impl_->sourceData, sourceData);
        copyFrameArrays(impl_->surfaceData, surfaceData);
        if (sliceEnabled_) updateSliceData();
        updateScalarChoices();
        updateVisualizationPipeline();
        loadedDataPath_ = info.absoluteFilePath();
        loadedDataModified_ = info.lastModified().toMSecsSinceEpoch();
        loadedDataSize_ = info.size();
        return true;
    }

    // Geometry 与 Mesh/Result 场景互斥。旧实现把几何面在每个时间步再次加入
    // renderer，与结果面共面叠加，旋转时会出现大面积 z-fighting 花屏。
    if (impl_->geometrySceneVisible) {
        if (impl_->highlightActor) impl_->renderer->RemoveActor(impl_->highlightActor);
        impl_->highlightActor = nullptr;
        impl_->highlightMapper = nullptr;
        if (impl_->geometryLineActor)
            impl_->renderer->RemoveActor(impl_->geometryLineActor);
        if (impl_->geometryPatchActor)
            impl_->renderer->RemoveActor(impl_->geometryPatchActor);
        if (impl_->geometryDefaultFaceActor)
            impl_->renderer->RemoveActor(impl_->geometryDefaultFaceActor);
        impl_->geometrySceneVisible = false;
        impl_->actor = nullptr;
        impl_->mapper = nullptr;
    }

    impl_->sourceData = sourceData;
    impl_->surfaceData = surfaceData;
    // 读取新数据后重置切片初值：原点取包围盒中心，法向取最长轴方向。
    impl_->sourceData->GetBounds(sliceBounds_);
    boundsCenter(sliceBounds_, sliceOrigin_);
    normalFromAxis(longestAxis(sliceBounds_), sliceNormal_);
    updateSliceData();
    // 先移除上一帧 actor，再替换智能指针。旧实现先覆盖指针，实际移除的是
    // 尚未加入 renderer 的新 actor，导致播放时 actor 持续累积。
    if (impl_->actor) impl_->renderer->RemoveActor(impl_->actor);
    impl_->mapper = vtkSmartPointer<vtkPolyDataMapper>::New();
    impl_->actor = vtkSmartPointer<vtkActor>::New();
    impl_->actor->SetMapper(impl_->mapper);
    impl_->actor->GetProperty()->SetEdgeColor(0.23, 0.29, 0.24);
    impl_->actor->GetProperty()->SetLineWidth(1.0);

    impl_->renderer->AddActor(impl_->actor);

    // 数据加载完成后同步工具栏状态，再重建显示管线和默认视角。
    updateScalarChoices();
    toolbar_->setSliceEnabled(sliceEnabled_);
    updateSlicePanelControls();
    toolbar_->setDisplayMode(displayMode_);
    toolbar_->setPerspectiveEnabled(perspectiveEnabled_);
    updateVisualizationPipeline();
    if (resetView) {
        resetCamera();
    } else {
        setPerspectiveEnabled(perspectiveEnabled_);
        vtkCamera* camera = impl_->renderer->GetActiveCamera();
        if (camera && savedCamera) {
            camera->SetPosition(savedPosition);
            camera->SetFocalPoint(savedFocalPoint);
            camera->SetViewUp(savedViewUp);
            camera->SetClippingRange(savedClippingRange);
            camera->SetParallelScale(savedParallelScale);
            camera->SetViewAngle(savedViewAngle);
            camera->SetParallelProjection(savedParallelProjection);
            camera->OrthogonalizeViewUp();
            requestRender();
        }
    }

    loadedDataPath_ = info.absoluteFilePath();
    loadedDataModified_ = info.lastModified().toMSecsSinceEpoch();
    loadedDataSize_ = info.size();
    topologyPvdPath_ = fromTimeSeries ? loadedPvdPath_ : QString();
    if (!fromTimeSeries) {
        QString message = QStringLiteral("已加载 %1").arg(info.fileName());
        if (!sfmSetLabels.isEmpty()) {
            message += QStringLiteral("；sets：%1")
                           .arg(sfmSetLabels.join(QStringLiteral(", ")));
        }
        emit statusMessage(message);
    }
    return true;
#else
    if (placeholder_) {
        placeholder_->setText(
            QStringLiteral("已选择\n%1\n\n当前构建未找到 VTK，无法渲染。")
                .arg(QFileInfo(path).fileName()));
    }
    if (error) *error = QStringLiteral("当前 sonicGui 构建未启用 VTK");
    Q_UNUSED(resetView)
    Q_UNUSED(fromTimeSeries)
    return false;
#endif
}

bool VTKView::loadPvd(const QString& path, QString* error)
{
    QFile file(path);
    if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
        if (error) *error = file.errorString();
        return false;
    }

    QXmlStreamReader xml(&file);
    QVector<TimeFrame> frames;
    while (!xml.atEnd()) {
        xml.readNext();
        if (!xml.isStartElement()
            || xml.name().compare(QStringLiteral("DataSet"),
                                  Qt::CaseInsensitive) != 0) {
            continue;
        }
        const auto attributes = xml.attributes();
        const QString candidate =
            attributes.value(QStringLiteral("file")).toString();
        if (candidate.isEmpty()) continue;
        const QString dataPath = QFileInfo(candidate).isAbsolute()
            ? candidate : QDir(QFileInfo(path).absolutePath()).filePath(candidate);
        frames.push_back({
            QFileInfo(dataPath).absoluteFilePath(),
            attributes.value(QStringLiteral("timestep")).toString()
        });
    }
    if (xml.hasError()) {
        if (error) {
            *error = QStringLiteral("PVD 解析失败：%1").arg(xml.errorString());
        }
        return false;
    }
    if (frames.isEmpty()) {
        if (error) *error = QStringLiteral("PVD 中没有可显示的时间步");
        return false;
    }

    const bool samePvd = loadedPvdPath_ == QFileInfo(path).absoluteFilePath();
    const int previousCount = timeFrames_.size();
    const QString previousFramePath =
        samePvd && currentFrameIndex_ >= 0 && currentFrameIndex_ < previousCount
            ? timeFrames_.at(currentFrameIndex_).filePath
            : QString();
    const bool wasAtLatest = !samePvd || currentFrameIndex_ < 0
        || currentFrameIndex_ >= previousCount - 1;

    loadedPvdPath_ = QFileInfo(path).absoluteFilePath();
    timeFrames_ = frames;

    int targetIndex = -1;
    if (!wasAtLatest && !previousFramePath.isEmpty()) {
        for (int i = 0; i < timeFrames_.size(); ++i) {
            if (timeFrames_.at(i).filePath == previousFramePath) {
                targetIndex = i;
                break;
            }
        }
    }
    if (targetIndex < 0) targetIndex = timeFrames_.size() - 1;

    const bool loaded =
        loadTimeFrame(targetIndex, error, !samePvd || loadedDataPath_.isEmpty());
    if (loaded && visualizationLoadedHandler_) {
        visualizationLoadedHandler_(loadedPvdPath_);
    }
    return loaded;
}

bool VTKView::loadTimeFrame(int frameIndex, QString* error, bool resetView)
{
    if (frameIndex < 0 || frameIndex >= timeFrames_.size()) {
        if (error) *error = QStringLiteral("时间步索引超出范围");
        return false;
    }

    const TimeFrame& frame = timeFrames_.at(frameIndex);
    const QFileInfo dataInfo(frame.filePath);
    if (!dataInfo.isFile()) {
        if (error) {
            *error = QStringLiteral("PVD 引用的结果尚未生成：%1")
                .arg(frame.filePath);
        }
        return false;
    }

    const bool unchanged = loadedDataPath_ == dataInfo.absoluteFilePath()
        && loadedDataModified_ == dataInfo.lastModified().toMSecsSinceEpoch()
        && loadedDataSize_ == dataInfo.size();
    const bool sameFrame = unchanged && currentFrameIndex_ == frameIndex;
    if (!unchanged) {
        if (!loadDataFile(dataInfo.absoluteFilePath(), error,
                          resetView, true)) {
            return false;
        }
    }

    currentFrameIndex_ = frameIndex;
    updateTimeControls();
    if (!sameFrame) {
        emit statusMessage(
            QStringLiteral("结果时间 %1 · %2")
                .arg(frame.physicalTime.isEmpty()
                         ? QStringLiteral("-") : frame.physicalTime,
                     dataInfo.fileName()));
    }
    return true;
}

void VTKView::watchResultDirectory(const QString& directory)
{
    if (directory.isEmpty()) resultReloadTimer_->stop();
    const QString absolute = directory.isEmpty()
        ? QString() : QFileInfo(directory).absoluteFilePath();
    if (absolute == resultDirectory_) {
        // 工作目录未变时仍安排一次刷新，用于手动切回网格页时拉取最新结果。
        scheduleResultRefresh();
        return;
    }

    // QFileSystemWatcher 不能自动替换路径，切换 case 时先解除旧监听。
    const QStringList watchedFiles = resultWatcher_->files();
    if (!watchedFiles.isEmpty()) resultWatcher_->removePaths(watchedFiles);
    const QStringList watchedDirectories = resultWatcher_->directories();
    if (!watchedDirectories.isEmpty()) {
        resultWatcher_->removePaths(watchedDirectories);
    }

    resultDirectory_ = absolute;
    preferredPvd_.clear();
    watchedPvd_.clear();
    loadedPvdPath_.clear();
    loadedDataPath_.clear();
    loadedDataModified_ = -1;
    loadedDataSize_ = -1;
    topologyPvdPath_.clear();
    timeFrames_.clear();
    currentFrameIndex_ = -1;
    setPlaybackEnabled(false);
    updateTimeControls();
    if (!resultDirectory_.isEmpty() && QDir(resultDirectory_).exists()) {
        resultWatcher_->addPath(resultDirectory_);
    }
    scheduleResultRefresh();
}

void VTKView::setVisualizationLoadedHandler(
    std::function<void(const QString&)> handler)
{
    visualizationLoadedHandler_ = std::move(handler);
}

void VTKView::refreshResult()
{
    if (resultDirectory_.isEmpty()) return;

    QDir directory(resultDirectory_);
    QFileInfo selected;
    const QFileInfo preferred(preferredPvd_);
    if (!preferredPvd_.isEmpty()) {
        if (!preferred.isFile() || preferred.absolutePath() != directory.absolutePath()) return;
        selected = preferred;
    } else {
        const QFileInfoList pvdFiles = directory.entryInfoList(
            {QStringLiteral("*.pvd"), QStringLiteral("*.PVD")},
            QDir::Files,
            QDir::Time);
        for (const QFileInfo& candidate : pvdFiles) {
            // macOS 资源叉文件不是求解结果，必须跳过。
            if (candidate.fileName().startsWith(QStringLiteral("._"))) continue;
            selected = candidate;
            break;
        }
    }
    if (!selected.isFile()) return;

    const QString pvdPath = selected.absoluteFilePath();
    if (watchedPvd_ != pvdPath
        || !resultWatcher_->files().contains(pvdPath)) {
        if (!watchedPvd_.isEmpty()
            && resultWatcher_->files().contains(watchedPvd_)) {
            resultWatcher_->removePath(watchedPvd_);
        }
        watchedPvd_ = pvdPath;
        if (QFileInfo::exists(watchedPvd_)) {
            resultWatcher_->addPath(watchedPvd_);
        }
    }

    QString error;
    if (!loadPvd(pvdPath, &error) && !error.isEmpty()) {
        emit statusMessage(error);
    }
}

void VTKView::activateMeshDefaults()
{
    setPerspectiveEnabled(true);
    if (toolbar_) toolbar_->setViewDirection(ViewerCameraDirection::PositiveZ);
    setCameraDirection(ViewerCameraDirection::PositiveZ);
}

void VTKView::showGeometryScene()
{
#ifdef SONIC_GUI_WITH_VTK
    if (!impl_ || !impl_->geometryDataReady) return;
    if (impl_->actor) impl_->renderer->RemoveActor(impl_->actor);
    if (impl_->renderer->HasViewProp(impl_->scalarBar.GetPointer())) {
        impl_->renderer->RemoveViewProp(impl_->scalarBar.GetPointer());
    }
    if (!impl_->renderer->HasViewProp(impl_->geometryLineActor))
        impl_->renderer->AddActor(impl_->geometryLineActor);
    if (impl_->geometryVertexActor)
        impl_->renderer->AddActor(impl_->geometryVertexActor);
    if (impl_->geometryVertexActor && impl_->geometryDefaultFaceActor) {
        impl_->geometryDefaultFaceActor->SetVisibility(!sketchActive_);
        impl_->renderer->AddActor(impl_->geometryDefaultFaceActor);
    }
    impl_->geometrySceneVisible = true;
    impl_->renderer->ResetCameraClippingRange();
    requestRender();
#endif
}

void VTKView::clearScene()
{
    setPlaybackEnabled(false);
    timeFrames_.clear();
    currentFrameIndex_ = -1;
    updateTimeControls();
    if (slicePanel_) slicePanel_->hide();
    sliceEnabled_ = false;
    selectedScalar_.clear();
    meshModel_ = false;
    displayMode_ = ViewerDisplayMode::PhysicalSurface;
    loadedPvdPath_.clear();
    loadedDataPath_.clear();
    topologyPvdPath_.clear();
    toolbar_->setDisplayMode(displayMode_);
    toolbar_->setScalarChoices({}, {});
    toolbar_->setSliceEnabled(false);
#ifdef SONIC_GUI_WITH_VTK
    impl_->renderer->RemoveAllViewProps();
    impl_->actor = nullptr;
    impl_->mapper = nullptr;
    impl_->sourceData = nullptr;
    impl_->surfaceData = nullptr;
    impl_->sliceData = nullptr;
    impl_->displayData = nullptr;
    impl_->highlightActor = nullptr;
    impl_->highlightMapper = nullptr;
    impl_->highlightActive = false;
    impl_->geometryVertexActor = nullptr;
    impl_->geometryShell = nullptr;
    impl_->geometryFaceColors = nullptr;
    impl_->geometryDataReady = false;
    impl_->geometrySceneVisible = false;
    impl_->seedBlockVertices.clear();
    impl_->seedArcPaths.clear();
    impl_->sketchActor = nullptr;
    impl_->sketchSelectionActor = nullptr;
    impl_->sketchReferenceActor = nullptr;
    impl_->sketchFillActor = nullptr;
    impl_->sketchCursorActor = nullptr;
    impl_->sketchCursorData = nullptr;
    requestRender();
#endif
}

void VTKView::scheduleResultRefresh()
{
    if (!resultDirectory_.isEmpty()) resultReloadTimer_->start();
}

void VTKView::resetCamera()
{
#ifdef SONIC_GUI_WITH_VTK
    setCameraDirection(ViewerCameraDirection::PositiveZ);
#endif
}

void VTKView::setSliceEnabled(bool enabled)
{
    if (enabled) {
        // 打开面板时先同步当前数据范围，避免用户输入超出 bounds。
        updateSlicePanelControls();
        if (slicePanel_) {
            slicePanel_->show();
            slicePanel_->raise();
        }
        return;
    }
    closeSlicePanel();
}

void VTKView::applySliceFromPanel()
{
#ifdef SONIC_GUI_WITH_VTK
    // 坐标框定义切片面经过的点。
    if (sliceXInput_) sliceOrigin_[0] = sliceXInput_->value();
    if (sliceYInput_) sliceOrigin_[1] = sliceYInput_->value();
    if (sliceZInput_) sliceOrigin_[2] = sliceZInput_->value();

    if (impl_ && impl_->renderer) {
        vtkCamera* camera = impl_->renderer->GetActiveCamera();
        if (camera) {
            // 切片法向取当前视线方向：相机焦点 - 相机位置。
            // 用户先切到某个方向再 Slice，就能得到类似 ParaView 的视角切片。
            double position[3];
            double focalPoint[3];
            camera->GetPosition(position);
            camera->GetFocalPoint(focalPoint);
            double normal[3] = {
                focalPoint[0] - position[0],
                focalPoint[1] - position[1],
                focalPoint[2] - position[2]
            };
            if (vtkMath::Normalize(normal) > 1.0e-12) {
                sliceNormal_[0] = normal[0];
                sliceNormal_[1] = normal[1];
                sliceNormal_[2] = normal[2];
            }
        }
    }
#endif
    sliceEnabled_ = true;
    if (slicePanel_) slicePanel_->hide();
    if (toolbar_) toolbar_->setSliceEnabled(true);
    updateSliceData();
    updateVisualizationPipeline();
}

void VTKView::closeSlicePanel()
{
    // 关闭 Slice 后不保留切片视图，直接恢复完整 surface 显示。
    sliceEnabled_ = false;
    if (slicePanel_) slicePanel_->hide();
    if (toolbar_) toolbar_->setSliceEnabled(false);
    updateVisualizationPipeline();
}

void VTKView::setScalarField(const QString& scalarName)
{
    // 只记录目标标量名；真正的 VTK mapper 配置在统一显示管线里完成。
    selectedScalar_ = scalarName;
    updateVisualizationPipeline();
}

void VTKView::setDisplayMode(ViewerDisplayMode mode)
{
    // PhysicalSurface 与 Mesh 共用同一个 surface 数据，
    // 区别只是 actor 是否打开 EdgeVisibility。
    displayMode_ = mode;
    if (toolbar_) toolbar_->setDisplayMode(mode);
    updateVisualizationPipeline();
}

void VTKView::setPerspectiveEnabled(bool enabled)
{
    perspectiveEnabled_ = enabled;
    if (toolbar_) toolbar_->setPerspectiveEnabled(enabled);
#ifdef SONIC_GUI_WITH_VTK
    if (!impl_->renderer) return;
    vtkCamera* camera = impl_->renderer->GetActiveCamera();
    if (!camera) return;
    camera->SetParallelProjection(!enabled);
    auto* actor = impl_->geometrySceneVisible ? impl_->geometryLineActor.GetPointer()
                                              : impl_->actor.GetPointer();
    if (!enabled && actor) {
        // 正交投影需要手动设置 ParallelScale，否则模型可能过大或过小。
        double center[3];
        double radius = 1.0;
        boundsCenterAndRadius(actor, center, &radius);
        camera->SetParallelScale(radius);
    }
    impl_->renderer->ResetCameraClippingRange();
    requestRender();
#endif
}

void VTKView::setCameraDirection(ViewerCameraDirection direction)
{
#ifdef SONIC_GUI_WITH_VTK
    vtkActor* actor = impl_->geometrySceneVisible ? impl_->geometryLineActor.GetPointer()
                                                 : impl_->actor.GetPointer();
    if (!actor) return;
    double center[3];
    double radius = 1.0;
    boundsCenterAndRadius(actor, center, &radius);

    // axis 是相机从模型中心看过去的方向；up 控制屏幕上方朝向。
    double axis[3] = {1.0, 0.0, 0.0};
    double up[3] = {0.0, 0.0, 1.0};
    switch (direction) {
        case ViewerCameraDirection::PositiveX:
            axis[0] = 1.0; axis[1] = 0.0; axis[2] = 0.0; break;
        case ViewerCameraDirection::NegativeX:
            axis[0] = -1.0; axis[1] = 0.0; axis[2] = 0.0; break;
        case ViewerCameraDirection::PositiveY:
            axis[0] = 0.0; axis[1] = 1.0; axis[2] = 0.0; break;
        case ViewerCameraDirection::NegativeY:
            axis[0] = 0.0; axis[1] = -1.0; axis[2] = 0.0; break;
        case ViewerCameraDirection::PositiveZ:
            axis[0] = 0.0; axis[1] = 0.0; axis[2] = 1.0;
            up[0] = 0.0; up[1] = 1.0; up[2] = 0.0;
            break;
        case ViewerCameraDirection::NegativeZ:
            axis[0] = 0.0; axis[1] = 0.0; axis[2] = -1.0;
            up[0] = 0.0; up[1] = 1.0; up[2] = 0.0;
            break;
    }

    vtkCamera* camera = impl_->renderer->GetActiveCamera();
    // 距离取包围球半径的三倍，配合裁剪范围重置可完整显示模型。
    const double distance = radius * 3.0;
    camera->SetFocalPoint(center);
    camera->SetPosition(center[0] + axis[0] * distance,
                        center[1] + axis[1] * distance,
                        center[2] + axis[2] * distance);
    camera->SetViewUp(up);
    camera->OrthogonalizeViewUp();
    camera->SetParallelProjection(!perspectiveEnabled_);
    if (!perspectiveEnabled_) camera->SetParallelScale(radius);
    impl_->renderer->ResetCameraClippingRange();
    requestRender();
#else
    Q_UNUSED(direction)
#endif
}

void VTKView::setPlaybackEnabled(bool enabled)
{
    if (enabled && timeFrames_.size() > 1) {
        playbackTimer_->start();
        if (toolbar_) toolbar_->setPlaybackEnabled(true);
        return;
    }
    playbackTimer_->stop();
    if (toolbar_) toolbar_->setPlaybackEnabled(false);
}

void VTKView::setPlaybackRate(int framesPerSecond)
{
    playbackRate_ = std::clamp(framesPerSecond, 1, 999);
    playbackTimer_->setInterval(
        std::max(1, qRound(1000.0 / static_cast<double>(playbackRate_))));
}

void VTKView::advancePlayback()
{
    if (timeFrames_.size() <= 1) {
        setPlaybackEnabled(false);
        return;
    }
    const int nextIndex = currentFrameIndex_ >= timeFrames_.size() - 1
        ? 0 : currentFrameIndex_ + 1;
    QString error;
    if (!loadTimeFrame(nextIndex, &error, false)) {
        setPlaybackEnabled(false);
        if (!error.isEmpty()) emit statusMessage(error);
    }
}

void VTKView::showPreviousTimeStep()
{
    if (timeFrames_.isEmpty()) return;
    const int index = currentFrameIndex_ <= 0
        ? 0 : currentFrameIndex_ - 1;
    QString error;
    if (!loadTimeFrame(index, &error, false) && !error.isEmpty()) {
        emit statusMessage(error);
    }
}

void VTKView::showNextTimeStep()
{
    if (timeFrames_.isEmpty()) return;
    const int index = currentFrameIndex_ >= timeFrames_.size() - 1
        ? timeFrames_.size() - 1 : currentFrameIndex_ + 1;
    QString error;
    if (!loadTimeFrame(index, &error, false) && !error.isEmpty()) {
        emit statusMessage(error);
    }
}

void VTKView::showFirstTimeStep()
{
    if (timeFrames_.isEmpty()) return;
    QString error;
    if (!loadTimeFrame(0, &error, false) && !error.isEmpty()) {
        emit statusMessage(error);
    }
}

void VTKView::showLastTimeStep()
{
    if (timeFrames_.isEmpty()) return;
    QString error;
    if (!loadTimeFrame(timeFrames_.size() - 1, &error, false)
        && !error.isEmpty()) {
        emit statusMessage(error);
    }
}

void VTKView::updateTimeControls()
{
    if (!toolbar_) return;
    const QString physicalTime =
        currentFrameIndex_ >= 0 && currentFrameIndex_ < timeFrames_.size()
            ? timeFrames_.at(currentFrameIndex_).physicalTime
            : QString();
    toolbar_->setTimeFrameState(currentFrameIndex_,
                                timeFrames_.size(),
                                physicalTime);
    if (timeFrames_.size() <= 1) setPlaybackEnabled(false);
}

void VTKView::updateVisualizationPipeline()
{
#ifdef SONIC_GUI_WITH_VTK
    if (!impl_->mapper || !impl_->actor || !impl_->surfaceData) return;
    // 显示数据在“完整 surface”和“当前切片”之间切换。
    vtkPolyData* data = sliceEnabled_ && impl_->sliceData
        ? impl_->sliceData.GetPointer()
        : impl_->surfaceData.GetPointer();
    impl_->displayData = data;
    impl_->mapper->SetInputData(data);

    vtkDataArray* scalar = meshModel_ ? nullptr : findScalarArray(data, selectedScalar_);
    if (!scalar) {
        // STL 或没有目标标量的数据只能用固定颜色显示。
        impl_->mapper->ScalarVisibilityOff();
        impl_->actor->GetProperty()->SetColor(0.42, 0.53, 0.44);
        if (impl_->renderer->HasViewProp(impl_->scalarBar.GetPointer())) {
            impl_->renderer->RemoveViewProp(impl_->scalarBar.GetPointer());
        }
    } else {
        // 标量着色使用点数据数组，范围随当前显示数据（整面或切片）更新。
        double range[2];
        scalar->GetRange(range);
        impl_->lookupTable->SetRange(range);
        impl_->lookupTable->Build();
        impl_->mapper->SetLookupTable(impl_->lookupTable);
        impl_->mapper->SetScalarModeToUsePointFieldData();
        impl_->mapper->SelectColorArray(scalar->GetName());
        impl_->mapper->SetScalarRange(range);
        impl_->mapper->ScalarVisibilityOn();
        impl_->scalarBar->SetTitle(scalar->GetName());
        impl_->scalarBar->SetLookupTable(impl_->lookupTable);
        if (!impl_->renderer->HasViewProp(impl_->scalarBar.GetPointer())) {
            impl_->renderer->AddViewProp(impl_->scalarBar.GetPointer());
        }
    }

    const bool meshMode = displayMode_ == ViewerDisplayMode::Mesh;
    impl_->actor->GetProperty()->SetRepresentationToSurface();
    if (meshMode) {
        // ParaView 的 Surface With Edges：仍然渲染物理面，只额外显示单元边。
        impl_->actor->GetProperty()->EdgeVisibilityOn();
        impl_->actor->GetProperty()->SetEdgeColor(0.07, 0.09, 0.08);
        impl_->actor->GetProperty()->SetLineWidth(0.8);
    } else {
        impl_->actor->GetProperty()->EdgeVisibilityOff();
        impl_->actor->GetProperty()->SetLineWidth(1.0);
    }
    requestRender();
#endif
}

void VTKView::updateScalarChoices()
{
#ifdef SONIC_GUI_WITH_VTK
    // 下拉框选项来自完整 surface。切片数据只是显示子集，不单独改变列表。
    const QStringList names = meshModel_ ? QStringList{} : scalarNames(impl_->surfaceData);
    selectedScalar_ = chooseScalar(names, selectedScalar_);
    toolbar_->setScalarChoices(names, selectedScalar_);
#endif
}

void VTKView::updateSlicePanelControls()
{
#ifdef SONIC_GUI_WITH_VTK
    // 更新输入框时屏蔽 valueChanged，避免刷新范围时误触发外部逻辑。
    auto syncInput = [](QDoubleSpinBox* input,
                        double minimum,
                        double maximum,
                        double value) {
        if (!input) return;
        const QSignalBlocker blocker(input);
        input->setRange(minimum, maximum);
        input->setSingleStep(spinStep(minimum, maximum));
        input->setValue(value);
    };
    syncInput(sliceXInput_, sliceBounds_[0], sliceBounds_[1], sliceOrigin_[0]);
    syncInput(sliceYInput_, sliceBounds_[2], sliceBounds_[3], sliceOrigin_[1]);
    syncInput(sliceZInput_, sliceBounds_[4], sliceBounds_[5], sliceOrigin_[2]);
#endif
}

void VTKView::updateSliceData()
{
#ifdef SONIC_GUI_WITH_VTK
    // 切片缓存独立保存；是否显示它由 updateVisualizationPipeline 决定。
    impl_->sliceData = sliceFromDataSet(
        impl_->sourceData, sliceOrigin_, sliceNormal_);
#endif
}


void VTKView::highlightBlock(int blockId, int count)
{
#ifdef SONIC_GUI_WITH_VTK
    if (!impl_->geometrySceneVisible || !impl_->geometryShell) return;
    impl_->geometryDefaultFaceMapper->SetScalarVisibility(count > 0);
    if (count <= 0) {
        requestRender();
        return;
    }
    auto* ids = vtkIntArray::SafeDownCast(impl_->geometryShell->GetCellData()->GetArray("blockID"));
    const unsigned char normal[] = {184, 219, 247};
    const unsigned char selected[] = {247, 123, 47};
    auto* colors = impl_->geometryFaceColors.GetPointer();
    for (vtkIdType i = 0; i < colors->GetNumberOfTuples(); ++i) {
        const int owner = ids->GetValue(i);
        colors->SetTypedTuple(i, owner >= blockId && owner - blockId < count ? selected : normal);
    }
    colors->Modified();
    requestRender();
#else
    Q_UNUSED(blockId);
    Q_UNUSED(count);
#endif
}

void VTKView::highlightPatch(int patchId)
{
#ifdef SONIC_GUI_WITH_VTK
    if (!impl_ || !impl_->geometryPatchData) return;
    clearHighlight();
    const auto extracted = cellsWithId(impl_->geometryPatchData, "patchID", patchId);
    if (extracted->GetNumberOfCells() == 0) return;
    impl_->highlightMapper = vtkSmartPointer<vtkPolyDataMapper>::New();
    impl_->highlightMapper->SetInputData(extracted);
    impl_->highlightMapper->ScalarVisibilityOff();
    impl_->highlightActor = vtkSmartPointer<vtkActor>::New();
    impl_->highlightActor->SetMapper(impl_->highlightMapper);
    impl_->highlightActor->GetProperty()->SetColor(0.0, 0.6, 0.0);       // 正面绿色
    impl_->highlightActor->GetProperty()->SetOpacity(0.9);
    impl_->highlightActor->GetProperty()->SetAmbient(1.0);
    impl_->highlightActor->GetProperty()->SetDiffuse(0.0);
    impl_->highlightActor->GetProperty()->SetEdgeVisibility(true);
    impl_->highlightActor->GetProperty()->SetEdgeColor(0.2, 0.2, 0.2);
    auto backface = vtkSmartPointer<vtkProperty>::New();
    backface->SetColor(0.0, 0.0, 0.8); // 反面蓝色
    backface->SetOpacity(0.9);
    backface->SetAmbient(1.0);
    backface->SetDiffuse(0.0);
    impl_->highlightActor->SetBackfaceProperty(backface);
    impl_->renderer->AddActor(impl_->highlightActor);
    if (impl_->geometryLineActor) { impl_->geometryLineActor->GetProperty()->SetColor(0.05,0.05,0.05); impl_->geometryLineActor->GetProperty()->SetOpacity(0.8); }
    if (impl_->geometryPatchActor) { impl_->geometryPatchActor->GetProperty()->SetColor(1.0,1.0,1.0); impl_->geometryPatchActor->GetProperty()->SetOpacity(0.8); }
    if (impl_->geometryDefaultFaceActor) { impl_->geometryDefaultFaceActor->GetProperty()->SetColor(0.72, 0.86, 0.97); impl_->geometryDefaultFaceActor->GetProperty()->SetOpacity(0.8); }
    impl_->highlightActive = true;
    requestRender();
#endif
}

void VTKView::highlightFace(int patchId, int faceId)
{
#ifdef SONIC_GUI_WITH_VTK
    if (!impl_ || !impl_->geometryPatchData) return;
    clearHighlight();
    const auto patchOnly = cellsWithId(impl_->geometryPatchData, "patchID", patchId);
    if (patchOnly->GetNumberOfCells() == 0) return;
    const auto extracted = cellsWithId(patchOnly, "faceID", faceId);
    if (extracted->GetNumberOfCells() == 0) return;
    impl_->highlightMapper = vtkSmartPointer<vtkPolyDataMapper>::New();
    impl_->highlightMapper->SetInputData(extracted);
    impl_->highlightMapper->ScalarVisibilityOff();
    impl_->highlightActor = vtkSmartPointer<vtkActor>::New();
    impl_->highlightActor->SetMapper(impl_->highlightMapper);
    impl_->highlightActor->GetProperty()->SetColor(0.6, 0.0, 0.8);       // 正面紫色
    impl_->highlightActor->GetProperty()->SetOpacity(0.95);
    impl_->highlightActor->GetProperty()->SetAmbient(1.0);
    impl_->highlightActor->GetProperty()->SetDiffuse(0.0);
    impl_->highlightActor->GetProperty()->SetEdgeVisibility(true);
    impl_->highlightActor->GetProperty()->SetEdgeColor(0.1, 0.1, 0.1);
    auto backface = vtkSmartPointer<vtkProperty>::New();
    backface->SetColor(0.6, 0.3, 0.0); // 反面棕色
    backface->SetOpacity(0.95);
    backface->SetAmbient(1.0);
    backface->SetDiffuse(0.0);
    impl_->highlightActor->SetBackfaceProperty(backface);
    impl_->renderer->AddActor(impl_->highlightActor);
    if (impl_->geometryLineActor) { impl_->geometryLineActor->GetProperty()->SetColor(0.05,0.05,0.05); impl_->geometryLineActor->GetProperty()->SetOpacity(0.8); }
    if (impl_->geometryPatchActor) { impl_->geometryPatchActor->GetProperty()->SetColor(1.0,1.0,1.0); impl_->geometryPatchActor->GetProperty()->SetOpacity(0.8); }
    if (impl_->geometryDefaultFaceActor) { impl_->geometryDefaultFaceActor->GetProperty()->SetColor(0.72, 0.86, 0.97); impl_->geometryDefaultFaceActor->GetProperty()->SetOpacity(0.8); }
    impl_->highlightActive = true;
    requestRender();
#endif
}

void VTKView::highlightSeedAxis(int block, int axis)
{
#ifdef SONIC_GUI_WITH_VTK
    clearHighlight();
    if (!impl_ || !impl_->geometrySceneVisible || !impl_->geometryLineData ||
        block < 0 || static_cast<std::size_t>(block) >= impl_->seedBlockVertices.size() ||
        axis < 0 || axis >= 3) return;

    vtkNew<vtkCellArray> lines;
    const auto& vertices = impl_->seedBlockVertices[block];
    for (const auto& pair : MeshGen::blockAxisEdges[axis]) {
        const int a = vertices[pair[0]], b = vertices[pair[1]];
        const auto arc = impl_->seedArcPaths.find(std::minmax(a, b));
        if (arc != impl_->seedArcPaths.end())
            lines->InsertNextCell(arc->second.size(), arc->second.data());
        else {
            const vtkIdType ids[] = {a, b};
            lines->InsertNextCell(2, ids);
        }
    }
    vtkNew<vtkPolyData> edges;
    edges->SetPoints(impl_->geometryLineData->GetPoints());
    edges->SetLines(lines);
    impl_->highlightMapper = vtkSmartPointer<vtkPolyDataMapper>::New();
    impl_->highlightMapper->SetInputData(edges);
    impl_->highlightMapper->ScalarVisibilityOff();
    impl_->highlightActor = vtkSmartPointer<vtkActor>::New();
    impl_->highlightActor->SetMapper(impl_->highlightMapper);
    auto* style = impl_->highlightActor->GetProperty();
    style->SetColor(0.09, 0.31, 0.78);
    style->SetLineWidth(4.0);
    style->LightingOff();
    impl_->highlightActor->PickableOff();
    // Let users locate the corresponding edges on the far side of the block.
    const auto& shell = impl_->geometryDefaultFaceActor;
    shell->GetProperty()->SetOpacity(0.45);
    if (auto* back = shell->GetBackfaceProperty()) back->SetOpacity(0.45);
    impl_->renderer->AddActor(impl_->highlightActor);
    requestRender();
#else
    Q_UNUSED(block);
    Q_UNUSED(axis);
#endif
}

bool VTKView::highlightExteriorFace(const QString& generation, int block, int side, QString* error)
{
#ifdef SONIC_GUI_WITH_VTK
    clearHighlight();
    if (!impl_->geometrySceneVisible && !impl_->actor) return false;
    try {
        MeshParameters parameters;
        MeshIO::readParameters(generation.toStdString(), parameters);
        const auto ids = MeshGen::blockFace(parameters.blocks.at(block), side);
        const auto owners = MeshGen::blockFaceOwners(parameters.blocks);
        if (owners.at(MeshGen::faceKey(ids)) != 1) return false;

        const auto vertex = [&](int id) { return parameters.scale * parameters.vertices[id]; };
        std::array<Vector3, 4> corners;
        for (int i = 0; i < 4; ++i) corners[i] = vertex(ids[i]);
        const auto normal = cross(corners[1] - corners[0], corners[2] - corners[0])
                          + cross(corners[2] - corners[0], corners[3] - corners[0]);
        const auto normalLength = norm(normal);
        // Lift the highlight a fraction of the face size to avoid fighting the base surface.
        const double span = std::max(norm(corners[2] - corners[0]), norm(corners[3] - corners[1]));
        const auto lift = normalLength > 0.0 ? normal * (span * 1e-5 / normalLength) : Vector3{};

        vtkNew<vtkPoints> points;
        points->SetDataTypeToDouble();
        vtkNew<vtkCellArray> faces;
        vtkNew<vtkCellArray> outline;
        if (impl_->geometrySceneVisible && impl_->geometryBlockData) {
            const auto blockSurface = cellsWithId(impl_->geometryBlockData, "blockID", block);
            const auto selected = cellsWithId(blockSurface, "blockSide", side);
            faces->DeepCopy(selected->GetPolys());
            for (vtkIdType id = 0; id < selected->GetNumberOfPoints(); ++id) {
                double p[3];
                selected->GetPoint(id, p);
                points->InsertNextPoint(p[0]+lift.x, p[1]+lift.y, p[2]+lift.z);
            }
        }
        vtkIdType cornerIds[4];
        for (int i = 0; i < 4; ++i) {
            const auto p = corners[i] + lift;
            cornerIds[i] = points->InsertNextPoint(p.x, p.y, p.z);
        }
        for (int i = 0; i < 4; ++i) {
            const int next = (i + 1) % 4;
            const auto key = std::minmax(ids[i], ids[next]);
            const auto arc = std::find_if(parameters.edges.begin(), parameters.edges.end(),
                [&](const MeshEdge& e) { return std::minmax(e.v0, e.v1) == key; });
            if (arc == parameters.edges.end()) {
                const vtkIdType line[] = {cornerIds[i], cornerIds[next]};
                outline->InsertNextCell(2, line);
                continue;
            }
            constexpr int segments = 32;
            ArcGeometry curve;
            arcGeometry(corners[i], corners[next], parameters.scale * arc->arcP,
                        curve.center, curve.radius, curve.axis, curve.angle, curve.startDir, curve.bitangent);
            outline->InsertNextCell(segments + 1);
            outline->InsertCellPoint(cornerIds[i]);
            for (int j = 1; j < segments; ++j) {
                const auto p = arcPoint(curve.center, curve.radius, curve.startDir, curve.bitangent,
                                        curve.angle * j / segments) + lift;
                outline->InsertCellPoint(points->InsertNextPoint(p.x, p.y, p.z));
            }
            outline->InsertCellPoint(cornerIds[next]);
        }

        vtkNew<vtkPolyData> face;
        face->SetPoints(points);
        face->SetPolys(faces);
        face->SetLines(outline);
        impl_->highlightMapper = vtkSmartPointer<vtkPolyDataMapper>::New();
        impl_->highlightMapper->SetInputData(face);
        impl_->highlightMapper->ScalarVisibilityOff();
        impl_->highlightActor = vtkSmartPointer<vtkActor>::New();
        impl_->highlightActor->SetMapper(impl_->highlightMapper);
        auto* style = impl_->highlightActor->GetProperty();
        style->SetColor(0.96, 0.37, 0.12);
        style->SetLineWidth(3.0);
        style->LightingOff();
        impl_->renderer->AddActor(impl_->highlightActor);
        requestRender();
        return true;
    } catch (const std::exception& e) {
        if (error) *error = QString::fromUtf8(e.what());
        return false;
    }
#else
    Q_UNUSED(generation);
    Q_UNUSED(block);
    Q_UNUSED(side);
    Q_UNUSED(error);
    return false;
#endif
}

void VTKView::clearHighlight()
{
#ifdef SONIC_GUI_WITH_VTK
    if (!impl_) return;
    if (impl_->highlightActor) {
        impl_->renderer->RemoveActor(impl_->highlightActor);
        impl_->highlightActor = nullptr;
    }
    impl_->highlightMapper = nullptr;
    if (impl_->geometryDefaultFaceMapper) impl_->geometryDefaultFaceMapper->ScalarVisibilityOff();
    if (impl_->geometryLineActor) { impl_->geometryLineActor->GetProperty()->SetColor(0.05,0.05,0.05); impl_->geometryLineActor->GetProperty()->SetOpacity(1.0); }
    if (impl_->geometryPatchActor) {
        impl_->geometryPatchActor->GetProperty()->SetColor(1.0,1.0,1.0);
        impl_->geometryPatchActor->GetProperty()->SetOpacity(1.0);
        auto* back = impl_->geometryPatchActor->GetBackfaceProperty();
        if (back) { back->SetColor(1.0,1.0,1.0); back->SetOpacity(1.0); }
    }
    if (impl_->geometryDefaultFaceActor) {
        impl_->geometryDefaultFaceActor->GetProperty()->SetColor(0.72, 0.86, 0.97);
        impl_->geometryDefaultFaceActor->GetProperty()->SetOpacity(1.0);
        auto* back = impl_->geometryDefaultFaceActor->GetBackfaceProperty();
        if (back) { back->SetColor(0.98, 0.79, 0.86); back->SetOpacity(1.0); }
    }
    impl_->highlightActive = false;
    requestRender();
#endif
}
}
