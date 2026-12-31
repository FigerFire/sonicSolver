/// @file
/// @brief 管理平面草图编辑及提交几何实体的交互。

#include "SF_sketchWorkspace.h"

#include "SF_blockMesh.h"
#include "SF_VTKView.h"
#include "infrastructure/io/mesh/SF_meshParameters.h"
#include "infrastructure/io/serialization/SF_serialization.h"
#include "infrastructure/mesh/createMesh/SF_blockFaces.h"
#include "infrastructure/mesh/createMesh/SF_edges.h"

#include <QActionGroup>
#include <QApplication>
#include <QColor>
#include <QCheckBox>
#include <QComboBox>
#include <QCryptographicHash>
#include <QDialogButtonBox>
#include <QDir>
#include <QFileDialog>
#include <QFile>
#include <QFileInfo>
#include <QFormLayout>
#include <QDoubleValidator>
#include <QLocale>
#include <QLabel>
#include <QHBoxLayout>
#include <QLineEdit>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QKeyEvent>
#include <QMessageBox>
#include <QPainter>
#include <QPainterPath>
#include <QPushButton>
#include <QPlainTextEdit>
#include <QRegularExpression>
#include <QSaveFile>
#include <QScrollArea>
#include <QSignalBlocker>
#include <QSplitter>
#include <QStackedWidget>
#include <QToolBar>
#include <QTreeWidget>
#include <QUuid>
#include <QSpinBox>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>

namespace SF::GUI {
class CoordinatesEdit final : public QWidget {
public:
    explicit CoordinatesEdit(Vector3 initial, QWidget* parent) : QWidget(parent)
    {
        auto* row = new QHBoxLayout(this);
        row->setContentsMargins(0, 0, 0, 0);
        row->setSpacing(4);
        const QString names = QStringLiteral("XYZ");
        for (int i = 0; i < 3; ++i) {
            const auto axis = names.mid(i, 1);
            auto* column = new QVBoxLayout;
            column->setSpacing(1);
            column->addWidget(new QLabel(axis, this));
            fields_[i] = new QLineEdit(this);
            fields_[i]->setMinimumWidth(48);
            fields_[i]->setAccessibleName(axis);
            auto* validator = new QDoubleValidator(fields_[i]);
            validator->setLocale(QLocale::c());
            validator->setNotation(QDoubleValidator::ScientificNotation);
            fields_[i]->setValidator(validator);
            column->addWidget(fields_[i]);
            row->addLayout(column, 1);
        }
        setFocusProxy(fields_.front());
        setPoint(initial);
    }

    Vector3 point() const
    {
        std::array<double, 3> values;
        for (int i = 0; i < 3; ++i) {
            bool valid = false;
            values[i] = fields_[i]->text().trimmed().toDouble(&valid);
            if (!valid || !std::isfinite(values[i]))
                throw std::runtime_error("X、Y、Z 均须填写有限数字。");
        }
        return {values[0], values[1], values[2]};
    }

    void setPoint(Vector3 point)
    {
        const double values[] = {point.x, point.y, point.z};
        for (int i = 0; i < 3; ++i) {
            const QSignalBlocker blocked(fields_[i]);
            fields_[i]->setText(QString::number(values[i], 'g', std::numeric_limits<double>::max_digits10));
        }
    }

    void onEdit(QObject* receiver, const std::function<void()>& action)
    {
        for (auto* field : fields_) connect(field, &QLineEdit::textChanged, receiver, action);
    }

private:
    std::array<QLineEdit*, 3> fields_{};
};

namespace {
constexpr int BodyIndexRole = Qt::UserRole;
constexpr int DraftIndexRole = Qt::UserRole + 1;
constexpr int SectionIdRole = Qt::UserRole + 2;
constexpr int FeatureIdRole = Qt::UserRole + 3;
constexpr int SourceSketchRole = Qt::UserRole + 4;

QString newId() { return QUuid::createUuid().toString(QUuid::WithoutBraces); }


QIcon icon(const char* name)
{
    return QIcon(QStringLiteral(":/sonic/icons/") + QString::fromLatin1(name) + QStringLiteral(".png"));
}

enum class ToolIcon { NewSketch, Plane, Delete, Undo, Clear, Loft, References };

QIcon toolIcon(ToolIcon kind)
{
    QPixmap pixmap(72, 72);
    pixmap.setDevicePixelRatio(3);
    pixmap.fill(Qt::transparent);
    QPainter painter(&pixmap);
    painter.setRenderHint(QPainter::Antialiasing);
    painter.setPen(QPen(QColor(QStringLiteral("#3e504a")), 1.6, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
    const auto stroke = [&](std::initializer_list<QPointF> points) {
        painter.drawPolyline(points.begin(), static_cast<int>(points.size()));
    };
    switch (kind) {
    case ToolIcon::NewSketch:
        stroke({{11, 20}, {4, 20}, {4, 4}, {15, 4}, {19, 8}, {19, 11}});
        stroke({{15, 4}, {15, 8}, {19, 8}});
        painter.drawLine(16, 17, 22, 17);
        painter.drawLine(19, 14, 19, 20);
        break;
    case ToolIcon::Plane:
        stroke({{3, 16}, {8, 10}, {21, 10}, {16, 16}, {3, 16}});
        stroke({{12, 13}, {12, 3}});
        stroke({{9, 6}, {12, 3}, {15, 6}});
        break;
    case ToolIcon::Delete:
        painter.drawLine(4, 7, 20, 7);
        stroke({{9, 7}, {9, 4}, {15, 4}, {15, 7}});
        stroke({{6, 7}, {7, 20}, {17, 20}, {18, 7}});
        painter.drawLine(10, 10, 10, 17);
        painter.drawLine(14, 10, 14, 17);
        break;
    case ToolIcon::Undo: {
        QPainterPath arrow(QPointF(4, 10));
        arrow.lineTo(14, 10);
        arrow.cubicTo(22, 10, 22, 20, 14, 20);
        painter.drawPath(arrow);
        stroke({{9, 5}, {4, 10}, {9, 15}});
        break;
    }
    case ToolIcon::Clear:
        stroke({{9, 19}, {3, 13}, {13, 3}, {20, 10}, {11, 19}, {9, 19}});
        painter.drawLine(7, 9, 14, 16);
        painter.drawLine(11, 19, 21, 19);
        break;
    case ToolIcon::Loft:
        stroke({{7, 4}, {17, 4}, {15, 8}, {9, 8}, {7, 4}});
        stroke({{3, 16}, {21, 16}, {18, 20}, {6, 20}, {3, 16}});
        painter.drawLine(7, 4, 3, 16);
        painter.drawLine(17, 4, 21, 16);
        painter.drawLine(9, 8, 6, 20);
        painter.drawLine(15, 8, 18, 20);
        break;
    case ToolIcon::References: {
        QPainterPath eye(QPointF(2, 12));
        eye.quadTo(12, 0, 22, 12);
        eye.quadTo(12, 24, 2, 12);
        painter.drawPath(eye);
        painter.drawEllipse(QPointF(12, 12), 3, 3);
        break;
    }
    }
    painter.end();
    return QIcon(pixmap);
}

double scalar(const QString& text)
{
    bool valid = false;
    const double value = text.trimmed().toDouble(&valid);
    if (!valid || !std::isfinite(value)) throw std::runtime_error("请输入有限数字。");
    return value;
}

QString xyz(Vector3 p)
{
    return QStringLiteral("%1, %2, %3").arg(p.x,0,'g',6).arg(p.y,0,'g',6).arg(p.z,0,'g',6);
}

QString pointCoordinates(Vector3 p)
{
    constexpr int digits = std::numeric_limits<double>::max_digits10;
    return QStringLiteral("%1, %2, %3").arg(p.x, 0, 'g', digits)
        .arg(p.y, 0, 'g', digits).arg(p.z, 0, 'g', digits);
}

double squared(QPointF delta) { return QPointF::dotProduct(delta,delta); }

using Parameters = Model::Parameters;

QString emptyGeneration(const MeshParameters& mesh)
{
    const Parameters geometry{{"scale", mesh.scale}, {"nGhost", mesh.nGhost},
        {"vertices", Parameters::array()}, {"blocks", Parameters::array()},
        {"edges", Parameters::array()}, {"patches", Parameters::array()}};
    return QString::fromStdString(geometry.dump());
}

Parameters coordinates(Vector3 value) { return Parameters::array({value.x, value.y, value.z}); }
Parameters coordinates(QPointF value) { return Parameters::array({value.x(), value.y()}); }

Vector3 vectorFrom(const Parameters& value)
{
    return {value.at(0).get<double>(), value.at(1).get<double>(), value.at(2).get<double>()};
}

QPointF pointFrom(const Parameters& value) { return {value.at(0).get<double>(), value.at(1).get<double>()}; }

QString blockSignature(const MeshParameters& geometry, int first, int count)
{
    if (first < 0 || count < 1 || first > static_cast<int>(geometry.blocks.size()) - count) return {};
    QCryptographicHash hash(QCryptographicHash::Sha256);
    const auto addPoint = [&](Vector3 point) {
        for (double value : {point.x, point.y, point.z}) {
            hash.addData(QByteArray::number(value == 0 ? 0 : value, 'g', 17));
            hash.addData(QByteArrayLiteral(";"));
        }
    };
    std::map<std::pair<int, int>, Vector3> arcs;
    for (const auto& arc : geometry.edges) arcs.emplace(std::minmax(arc.v0, arc.v1), arc.arcP);
    for (int i = first; i < first + count; ++i) {
        const auto& block = geometry.blocks[i];
        for (const int vertex : block.verts) addPoint(geometry.vertices[vertex] * geometry.scale);
        for (const auto& axis : MeshGen::blockAxisEdges) for (const auto& pair : axis) {
            const auto arc = arcs.find(std::minmax(block.verts[pair[0]], block.verts[pair[1]]));
            if (arc != arcs.end()) addPoint(arc->second * geometry.scale);
            hash.addData(QByteArrayLiteral("|"));
        }
    }
    return QString::fromLatin1(hash.result().toHex());
}

std::vector<QPointF> contourAnchors(const SketchModel& model, const SketchContour& contour)
{
    std::vector<QPointF> anchors;
    for (const auto& edge : contour) anchors.push_back(model.points[edge.start]);
    return anchors;
}

SketchContour linkedContour(const SketchModel& model, const std::vector<SketchContour>& contours,
                            const std::vector<QPointF>& anchors, bool soleContour)
{
    const SketchContour* match = nullptr;
    int best = 0;
    for (const auto& contour : contours) {
        int score = 0;
        for (const auto& edge : contour)
            if (std::find(anchors.begin(), anchors.end(), model.points[edge.start]) != anchors.end()) ++score;
        if (score > best) {
            best = score;
            match = &contour;
        } else if (score == best) match = nullptr;
    }
    if (!match && best == 0 && soleContour && contours.size() == 1) match = &contours.front();
    if (!match) throw std::runtime_error("原始轮廓未闭合或无法唯一定位。");

    // Keep local face ordering stable when the loop is reopened and drawn again.
    auto ordered = *match;
    int bestOrder = -1;
    for (bool reverse : {false, true}) {
        auto candidate = *match;
        if (reverse) {
            std::reverse(candidate.begin(), candidate.end());
            for (auto& edge : candidate) std::swap(edge.start, edge.end);
        }
        for (std::size_t i = 0; i < candidate.size(); ++i) {
            int score = 0;
            for (std::size_t j = 0; j < std::min(anchors.size(), candidate.size()); ++j)
                if (model.points[candidate[j].start] == anchors[j]) ++score;
            if (score > bestOrder) {
                bestOrder = score;
                ordered = candidate;
            }
            std::rotate(candidate.begin(), candidate.begin()+1, candidate.end());
        }
    }
    return ordered;
}

struct PickGeometry {
    std::vector<Vector3> vertices;
    std::vector<std::array<Vector3, 2>> edges;
};

PickGeometry pickGeometry(const MeshParameters& mesh, const SketchPlane* plane,
                          const SketchModel* sketch)
{
    PickGeometry result;
    for (const auto& point : mesh.vertices) result.vertices.push_back(point*mesh.scale);
    for (const auto& block : mesh.blocks) {
        for (const auto& axis : MeshGen::blockAxisEdges) {
            for (const auto& pair : axis) {
                const int a = block.verts[pair[0]], b = block.verts[pair[1]];
                const auto curved = std::any_of(mesh.edges.begin(), mesh.edges.end(), [=](const auto& edge) {
                    return std::minmax(edge.v0, edge.v1) == std::minmax(a, b);
                });
                if (!curved) result.edges.push_back({result.vertices[a], result.vertices[b]});
            }
        }
    }
    if (plane && sketch) {
        for (auto point : sketch->points) result.vertices.push_back(plane->world(point));
        for (const auto& e : sketch->edges)
            if (!e.through) result.edges.push_back({plane->world(sketch->points[e.start]),
                                                   plane->world(sketch->points[e.end])});
    }
    return result;
}

std::optional<Vector3> pickVertex(const VTKView& view, const PickGeometry& scene, QPointF mouse)
{
    std::optional<Vector3> choice;
    double nearest = 12*12, depth = 1.0;
    for (const auto& vertex : scene.vertices) {
        const auto p = view.projectGeometryPoint(vertex);
        if (!p) continue;
        const auto d = squared(mouse-QPointF((*p)[0], (*p)[1]));
        if (d < nearest || (d == nearest && (*p)[2] < depth)) {
            nearest = d;
            depth = (*p)[2];
            choice = vertex;
        }
    }
    return choice;
}

std::optional<std::array<Vector3, 2>> pickStraightEdge(
    const VTKView& view, const PickGeometry& scene, QPointF mouse)
{
    std::optional<std::array<Vector3, 2>> choice;
    double nearest = 10*10, depth = 1.0;
    for (const auto& edge : scene.edges) {
        const auto start = view.projectGeometryPoint(edge[0]);
        const auto end = view.projectGeometryPoint(edge[1]);
        if (!start || !end) continue;
        const QPointF a((*start)[0], (*start)[1]), b((*end)[0], (*end)[1]);
        const auto span = b-a;
        if (squared(span) <= 1.0) continue;
        const double t = std::clamp(QPointF::dotProduct(mouse-a, span)/squared(span), 0.0, 1.0);
        const double edgeDepth = (1-t)*(*start)[2] + t*(*end)[2];
        const double distance = squared(mouse-(a+span*t));
        if (distance < nearest || (distance == nearest && edgeDepth < depth)) {
            nearest = distance;
            depth = edgeDepth;
            choice = edge;
        }
    }
    return choice;
}

void previewSolid(VTKView& view, const QString& value, int firstBody,
                  const std::vector<int>& hidden = {})
{
    auto parameters = Serialization::parseDocument(value.toStdString(), "geometry preview").value;
    parameters.erase("SonicFile");
    for (auto i = hidden.rbegin(); i != hidden.rend(); ++i) removeBody(parameters, *i);
    firstBody -= static_cast<int>(hidden.size());
    MeshParameters geometry;
    MeshIO::decodeParameters(parameters, geometry);
    if (!view.vtkAvailable()) return;
    QString error;
    const QSignalBlocker quiet(view);
    if (!view.showNativeGeometry(geometry, &error))
        throw std::runtime_error(error.toStdString());
    view.highlightBlock(firstBody, static_cast<int>(geometry.blocks.size()) - firstBody);
    view.fitGeometry();
}

} // namespace

SketchWorkspace::SketchWorkspace(VTKView& viewer, QObject* parent)
    : QObject(parent), viewer_(viewer)
{
    connect(&viewer_, &VTKView::sketchPressed, this, &SketchWorkspace::click);
    connect(&viewer_, &VTKView::geometryPicked, this, [this](QPointF mouse) {
        if (!planePickField_) return;
        try {
            const auto geometry = visibleGeometry();
            const auto picked = pickVertex(viewer_, pickGeometry(geometry, &draft().plane, &draft().model), mouse);
            if (!picked) {
                setStatus(QStringLiteral("未拾取到顶点，请靠近可见顶点再单击。"));
                return;
            }
            planePickField_->setPoint(*picked);
            stopPlanePick();
            setStatus(QStringLiteral("已填入顶点坐标。设好全部点后点击「应用草图平面」。"));
        } catch (const std::exception& e) {
            stopPlanePick();
            setStatus(QString::fromUtf8(e.what()));
        }
    });
    connect(&viewer_, &VTKView::sketchMoved, this, &SketchWorkspace::hover);
    connect(&viewer_, &VTKView::sketchLeft, this, [this] { viewer_.drawSketchCursor({}); });
    qApp->installEventFilter(this);
}

QWidget* SketchWorkspace::createToolbar(QWidget* parent)
{
    auto* strip = new QWidget(parent);
    strip->setObjectName(QStringLiteral("geometryTools"));
    strip->setAttribute(Qt::WA_StyledBackground);
    auto* rows = new QVBoxLayout(strip);
    rows->setContentsMargins(4, 3, 4, 3);
    rows->setSpacing(2);
    const auto addRow = [&] {
        auto* row = new QToolBar(strip);
        row->setMovable(false);
        row->setIconSize({17, 17});
        row->setToolButtonStyle(Qt::ToolButtonIconOnly);
        rows->addWidget(row);
        return row;
    };
    auto* modelBar = addRow();
    auto* editBar = addRow();
    mode_ = modelBar->addAction(icon("geometry"), QStringLiteral("切换 Sketch / Body"));
    mode_->setCheckable(true);
    connect(mode_, &QAction::toggled, this, &SketchWorkspace::setSketchMode);
    modelBar->addSeparator();
    newSketch_ = modelBar->addAction(toolIcon(ToolIcon::NewSketch), QStringLiteral("新建草图"));
    definePlane_ = modelBar->addAction(toolIcon(ToolIcon::Plane), QStringLiteral("定义草图平面"));
    delete_ = modelBar->addAction(toolIcon(ToolIcon::Delete), QStringLiteral("删除模型树选中项（Delete）"));
    undo_ = modelBar->addAction(toolIcon(ToolIcon::Undo), QStringLiteral("撤回删除"));
    clearSketch_ = modelBar->addAction(toolIcon(ToolIcon::Clear), QStringLiteral("清空当前草图"));
    definePlane_->setCheckable(true);
    delete_->setEnabled(false);
    undo_->setEnabled(false);
    connect(newSketch_, &QAction::triggered, this, [this] {
        Draft next;
        next.id = newId();
        drafts_.push_back(std::move(next));
        selectDraft(drafts_.size() - 1);
        definePlane_->trigger();
        emit operationRecorded("newSketch", {draft().id});
        recordHistory();
    });
    connect(definePlane_, &QAction::triggered, this, [this] {
        if (!sketchMode_) mode_->setChecked(true);
        tool_ = Plane;
        pending_.clear();
        updateTools();
        draw();
        point1_->setFocus(Qt::ShortcutFocusReason);
    });
    connect(delete_, &QAction::triggered, this, [this] { deleteSelection(); });
    connect(undo_, &QAction::triggered, this, &SketchWorkspace::undoDeletion);
    connect(clearSketch_, &QAction::triggered, this, [this] {
        if (!sketchMode_ || drafts_.empty()) return;
        draft().model = {};
        emit operationRecorded("clearSketch", {draft().id});
        pending_.clear();
        sketchChanged();
        report(QStringLiteral("已清空草图。"));
    });

    auto* group = new QActionGroup(editBar);
    group->setExclusive(true);
    group->addAction(definePlane_);
    const std::array<const char*,4> icons{"vertex", "line", "arc", "trim"};
    const std::array<const char*,4> labels{"点（P）", "直线（L）", "弧线", "裁剪（X）"};
    for (std::size_t i=0; i<tools_.size(); ++i) {
        auto* action = editBar->addAction(icon(icons[i]), QString::fromUtf8(labels[i]));
        tools_[i] = action;
        action->setCheckable(true);
        group->addAction(action);
        connect(action, &QAction::triggered, this, [this,i] {
            stopPlanePick();
            tool_ = static_cast<Tool>(i);
            pending_.clear();
            updateTools();
            draw();
        });
    }
    tools_[Point]->setChecked(true);
    editBar->addSeparator();
    extrude_ = editBar->addAction(icon("extrude"), QStringLiteral("拉伸"));
    revolve_ = editBar->addAction(icon("revolve"), QStringLiteral("旋转"));
    connect(extrude_, &QAction::triggered, this, &SketchWorkspace::startExtrusion);
    connect(revolve_, &QAction::triggered, this, &SketchWorkspace::createRevolution);
    loft_ = editBar->addAction(toolIcon(ToolIcon::Loft), QStringLiteral("放样"));
    connect(loft_, &QAction::triggered, this, &SketchWorkspace::createLoft);
    modelBar->addSeparator();
    const std::array directions{ViewerCameraDirection::PositiveX,
        ViewerCameraDirection::PositiveY, ViewerCameraDirection::PositiveZ};
    const std::array<const char*,3> axisIcons{"pX", "pY", "pZ"};
    const QString axes = QStringLiteral("XYZ");
    for (std::size_t i = 0; i < directions.size(); ++i) {
        auto* action = modelBar->addAction(icon(axisIcons[i]), QStringLiteral("沿 +%1 轴正视").arg(axes[i]));
        cameraTools_[i] = action;
        connect(action, &QAction::triggered, this, [this, direction = directions[i]] {
            cameraTools_.back()->setChecked(false);
            viewer_.setCameraDirection(direction);
        });
    }
    auto* perspective = modelBar->addAction(icon("perspective-on"), QStringLiteral("切换透视 / 正交投影"));
    perspective->setCheckable(true);
    perspective->setChecked(true);
    cameraTools_.back() = perspective;
    connect(perspective, &QAction::toggled, &viewer_, &VTKView::setPerspectiveEnabled);
    connect(perspective, &QAction::toggled, perspective, [perspective](bool enabled) {
        perspective->setIcon(icon(enabled ? "perspective-on" : "perspective-off"));
    });
    references_ = modelBar->addAction(toolIcon(ToolIcon::References), QStringLiteral("参考几何"));
    references_->setToolTip(QStringLiteral("在草图视图显示已有 Body 和其他草图"));
    references_->setCheckable(true);
    connect(references_, &QAction::toggled, this, [this] {
        if (sketchMode_ && !planePickField_) {
            if (references_->isChecked() && draft().model.points.empty()) frameSketch();
            viewer_.setSketchReferencesVisible(references_->isChecked());
            draw();
        }
    });
    return strip;
}

QWidget* SketchWorkspace::createSidebar(QWidget* parent, QWidget* dictionary)
{
    auto* sidebar = new QWidget(parent);
    sidebar_ = sidebar;
    auto* layout = new QVBoxLayout(sidebar);
    layout->setContentsMargins(0,0,0,0);
    dictionary_ = dictionary;
    inputLayout_ = new QVBoxLayout;

    auto* panes = new QSplitter(Qt::Vertical, sidebar);
    panes->setChildrenCollapsible(false);
    sidebarUpper_ = new QStackedWidget(panes);
    panes->addWidget(sidebarUpper_);
    layout->addWidget(panes, 1);
    tree_ = new QTreeWidget(sidebarUpper_);
    tree_->setHeaderHidden(true);
    tree_->setUniformRowHeights(true);
    bodies_ = new QTreeWidgetItem(tree_, {QStringLiteral("Bodies")});
    sketchItems_ = new QTreeWidgetItem(tree_, {QStringLiteral("草图")});
    sidebarUpper_->addWidget(tree_);
    connect(tree_, &QTreeWidget::itemActivated, this, [this](QTreeWidgetItem* item) {
        const auto saved = item->data(0, SectionIdRole).toString();
        const auto index = item->data(0, DraftIndexRole);
        const auto source = item->data(0, SourceSketchRole);
        if (!saved.isEmpty()) openSection(saved);
        else if (index.isValid()) selectDraft(index.toInt());
        else if (source.isValid()) selectDraft(source.toInt());
    });
    connect(tree_, &QTreeWidget::currentItemChanged, this, [this] {
        updateDeleteAction();
        updateSelection();
        draw();
    });
    updateDraftTree();

    auto* planeScroll = new QScrollArea(sidebarUpper_);
    planeScroll->setWidgetResizable(true);
    planeScroll->setFrameShape(QFrame::NoFrame);
    planePage_ = planeScroll;
    sidebarUpper_->addWidget(planePage_);
    planePanel_ = new QWidget(planeScroll);
    planeScroll->setWidget(planePanel_);
    auto* planeLayout = new QFormLayout(planePanel_);
    planeLayout->setContentsMargins(4, 6, 4, 4);
    planeLayout->setRowWrapPolicy(QFormLayout::WrapLongRows);
    planeTitle_ = new QLabel(planePanel_);
    planeTitle_->setObjectName(QStringLiteral("sectionTitle"));
    planeLayout->addRow(planeTitle_);
    planeMethod_ = new QComboBox(planePanel_);
    planeMethod_->addItems({QStringLiteral("点+法向"), QStringLiteral("三点确定")});
    planeLayout->addRow(QStringLiteral("定面方式"), planeMethod_);
    const auto pointRow = [&](CoordinatesEdit*& field, Vector3 value) {
        auto* row = new QWidget(planePanel_);
        auto* line = new QHBoxLayout(row);
        line->setContentsMargins(0, 0, 0, 0);
        field = new CoordinatesEdit(value, row);
        line->addWidget(field);
        auto* pick = new QPushButton(QStringLiteral("拾取"), row);
        line->addWidget(pick);
        connect(pick, &QPushButton::clicked, this, [this, target = field] { pickPlanePoint(target); });
        return row;
    };
    planeLayout->addRow(QStringLiteral("P1"), pointRow(point1_, {0, 0, 0}));
    auto* point2Row = pointRow(point2_, {0, 0, 1});
    auto* point2Label = new QLabel(QStringLiteral("法向终点 P2"), planePanel_);
    planeLayout->addRow(point2Label, point2Row);
    point3Row_ = pointRow(point3_, {0, 1, 0});
    planeLayout->addRow(QStringLiteral("P3"), point3Row_);
    auto* point3Label = planeLayout->labelForField(point3Row_);
    point3Label->hide();
    point3Row_->hide();
    connect(planeMethod_, qOverload<int>(&QComboBox::currentIndexChanged), this, [this, point2Label, point3Label](int mode) {
        stopPlanePick();
        point2Label->setText(mode == 1 ? QStringLiteral("P2") : QStringLiteral("法向终点 P2"));
        point3Label->setVisible(mode == 1);
        point3Row_->setVisible(mode == 1);
        const auto p = drafts_.empty() ? SketchPlane{} : draft().plane;
        point2_->setPoint(p.origin + (mode == 1 ? p.u : p.normal));
        point3_->setPoint(p.origin + p.v);
    });
    applyPlaneButton_ = new QPushButton(QStringLiteral("应用草图平面"), planePanel_);
    planeLayout->addRow(applyPlaneButton_);
    connect(applyPlaneButton_, &QPushButton::clicked, this, &SketchWorkspace::applyPlane);
    formula_ = new QLabel(planePanel_);
    formula_->setWordWrap(true);
    planeLayout->addRow(formula_);
    auto* detailScroll = new QScrollArea(panes);
    detailScroll->setWidgetResizable(true);
    detailScroll->setFrameShape(QFrame::NoFrame);
    panes->addWidget(detailScroll);
    auto* detail = new QWidget(detailScroll);
    detailScroll->setWidget(detail);
    auto* detailLayout = new QVBoxLayout(detail);
    detailLayout->setContentsMargins(0,0,0,0);
    detailLayout->addLayout(inputLayout_);
    detailLayout->addStretch();
    panes->setStretchFactor(0, 3);
    panes->setStretchFactor(1, 2);

    sketchPointRow_ = new QWidget(detail);
    auto* entry = new QHBoxLayout(sketchPointRow_);
    entry->setContentsMargins(0, 0, 0, 0);
    for (int axis = 0; axis < 2; ++axis) {
        const auto name = axis == 0 ? QStringLiteral("X") : QStringLiteral("Y");
        auto* field = new QLineEdit(QStringLiteral("0"), sketchPointRow_);
        field->setAccessibleName(name);
        auto* validator = new QDoubleValidator(field);
        validator->setLocale(QLocale::c());
        field->setValidator(validator);
        entry->addWidget(new QLabel(name, sketchPointRow_));
        entry->addWidget(field, 1);
        sketchCoordinates_[axis] = field;
    }
    addPointButton_ = new QPushButton(QStringLiteral("添加点"), sketchPointRow_);
    entry->addWidget(addPointButton_);
    inputLayout_->addWidget(sketchPointRow_);
    connect(addPointButton_, &QPushButton::clicked, this, &SketchWorkspace::enterPoint);
    arcPanel_ = new QWidget(detail);
    auto* arcLayout = new QFormLayout(arcPanel_);
    arcLayout->setContentsMargins(0, 0, 0, 0);
    arcMethod_ = new QComboBox(arcPanel_);
    arcMethod_->addItems({QStringLiteral("圆心 + 半径"), QStringLiteral("三点确定")});
    arcLayout->addRow(QStringLiteral("圆弧方式"), arcMethod_);
    inputLayout_->addWidget(arcPanel_);
    connect(arcMethod_, qOverload<int>(&QComboBox::currentIndexChanged), this, [this] {
        pending_.clear();
        updateTools();
        draw();
    });
    bodyPanel_ = new QWidget(detail);
    auto* bodyLayout = new QFormLayout(bodyPanel_);
    profile_ = new QComboBox(bodyPanel_);
    bodyLayout->addRow(QStringLiteral("封闭轮廓"),profile_);
    connect(profile_, qOverload<int>(&QComboBox::currentIndexChanged),
            this, [this] { updateTools(); draw(); });
    inputLayout_->addWidget(bodyPanel_);
    status_ = new QLabel(detail);
    status_->setWordWrap(true);
    detailLayout->addWidget(status_);
    detailLayout->addWidget(dictionary_);

    updateTools();
    return sidebar;
}

bool SketchWorkspace::eventFilter(QObject* target, QEvent* event)
{
    if (!sidebar_ || !sidebar_->isVisible() || event->type() != QEvent::KeyPress)
        return false;
    auto* widget = qobject_cast<QWidget*>(target);
    auto* page = qobject_cast<QWidget*>(parent());
    if (!widget || widget->window() != sidebar_->window() ||
        (!sidebar_->isAncestorOf(widget) && (!page || !page->isAncestorOf(widget))))
        return false;
    auto* key = static_cast<QKeyEvent*>(event);
    if (key->modifiers() & (Qt::ControlModifier | Qt::AltModifier | Qt::MetaModifier)) return false;
    if (key->key() == Qt::Key_Escape && sketchMode_ && !pending_.empty()) {
        pending_.clear();
        updateTools();
        draw();
        return true;
    }
    if (key->key() == Qt::Key_Return || key->key() == Qt::Key_Enter) {
        const bool editingPlane = sketchMode_ && planePanel_->isAncestorOf(widget);
        auto* confirm = bodyOperation_ ? applyBodyButton_ : sketchMode_
            ? (editingPlane || tool_ == Plane ? applyPlaneButton_ : tool_ == Point ? addPointButton_ : nullptr) : nullptr;
        if (confirm && confirm->isVisible() && confirm->isEnabled()) {
            if (!key->isAutoRepeat()) confirm->click();
            return true;
        }
    }
    if (qobject_cast<QLineEdit*>(widget) || qobject_cast<QPlainTextEdit*>(widget)) return false;
    const int code = key->key();
    if (code == Qt::Key_Delete || code == Qt::Key_Backspace) {
        if (delete_->isEnabled() && !key->isAutoRepeat()) deleteSelection(false);
        return true;
    }
    if (sketchMode_ && (code == Qt::Key_P || code == Qt::Key_L || code == Qt::Key_X)) {
        const auto tool = code == Qt::Key_P ? Point : code == Qt::Key_L ? Line : Trim;
        tools_[tool]->trigger();
        return true;
    }
    return false;
}

void SketchWorkspace::setDocuments(const QVector<ConfigDocument>& documents)
{
    cancelBodyOperation(false);
    const auto previousPath = generationPath_;
    document_ = -1;
    generationText_.clear();
    generationPath_.clear();
    for (int i=0;i<documents.size();++i) {
        const auto& doc = documents[i];
        const auto& entry = doc.entries().front();
        if (entry.section != "mesh" || entry.sectionLabel != "generation") continue;
        document_ = i;
        generationText_ = entry.value;
        generationPath_ = doc.path();
        break;
    }
    sections_ = Model::Parameters::array();
    if (!generationPath_.isEmpty()) {
        try {
            const auto document = Serialization::readSonicFile(generationPath_.toStdString());
            sections_ = document.body.value("sketches", Parameters::array());
            if (previousPath != generationPath_) loadHistory();
        } catch (const std::exception& error) {
            report(QString::fromUtf8(error.what()), true);
        }
    }
    rebuildBodies();
    updateContours();
    updateUndo();
}

void SketchWorkspace::resetCase()
{
    cancelBodyOperation(false);
    stopPlanePick();
    currentDraft_ = 0;
    lastDeletion_.reset();
    updateUndo();
    drafts_.clear();
    features_.clear();
    visibleBlockIds_.clear();
    sections_ = Model::Parameters::array();
    pending_.clear();
    document_ = -1;
    generationPath_.clear();
    generationText_.clear();
    rebuildBodies();
    updateDraftTree();
    point1_->setPoint({0, 0, 0});
    planeMethod_->setCurrentIndex(0);
    point2_->setPoint({0, 0, 1});
    point3_->setPoint({0, 1, 0});
    updateContours();
    mode_->setChecked(false);
    draw();
}

void SketchWorkspace::recordHistory()
{
    if (generationPath_.isEmpty()) return;
    auto sketches = Parameters::array(), features = Parameters::array();
    for (const auto& sketch : drafts_) {
        const auto& plane = sketch.plane;
        auto points = Parameters::array(), edges = Parameters::array();
        for (auto point : sketch.model.points) points.push_back(coordinates(point));
        for (const auto& edge : sketch.model.edges)
            edges.push_back(Parameters::array({edge.start, edge.end,
                edge.through ? coordinates(*edge.through) : Parameters()}));
        sketches.push_back({{"id", sketch.id.toStdString()}, {"section", sketch.retainedId.toStdString()},
            {"plane", Parameters::array({coordinates(plane.origin), coordinates(plane.normal),
                coordinates(plane.u), coordinates(plane.v)})},
            {"points", std::move(points)}, {"edges", std::move(edges)}});
    }
    const auto writeProfile = [](const ProfileBinding& profile) {
        auto anchors = Parameters::array();
        for (auto point : profile.anchors) anchors.push_back(coordinates(point));
        return Parameters{{"sketch", profile.sketchId.toStdString()}, {"anchors", std::move(anchors)},
                          {"soleContour", profile.soleContour}};
    };
    for (const auto& feature : features_) {
        auto saved = Parameters{{"id", feature.id.toStdString()}, {"source", writeProfile(feature.source)},
            {"first", feature.first}, {"count", feature.count}, {"signature", feature.signature.toStdString()},
            {"amount", feature.amount},
            {"displacement", feature.displacement ? coordinates(*feature.displacement) : Parameters()},
            {"error", feature.error.toStdString()}};
        if (feature.axis) saved["axis"] = Parameters::array({coordinates((*feature.axis)[0]), coordinates((*feature.axis)[1])});
        if (feature.loftEnd) {
            saved["end"] = writeProfile(*feature.loftEnd);
            saved["offset"] = feature.loftOffset;
            saved["reverse"] = feature.reverseLoft;
        }
        features.push_back(std::move(saved));
    }
    const Parameters state{{"version", 1}, {"legacyReplayed", true},
                           {"sketches", sketches}, {"features", features}};
    emit operationRecorded("geometryState", {QString::fromStdString(state.dump())});
}

void SketchWorkspace::loadHistory()
{
    const QDir meshDirectory(QFileInfo(generationPath_).absolutePath());
    QFile file(meshDirectory.filePath(QStringLiteral("../log")));
    if (QFileInfo(file).isSymLink() || !file.open(QIODevice::ReadOnly)) return;
    QString snapshot;
    std::vector<std::pair<QString, QStringList>> legacyCommands;
    while (!file.atEnd()) {
        const auto entry = QJsonDocument::fromJson(file.readLine()).object();
        const auto command = entry.value("command").toString();
        const auto args = entry.value("args").toArray();
        if (command == QStringLiteral("geometryState")) {
            if (!args.isEmpty() && args.first().isString()) snapshot = args.first().toString();
        } else if (snapshot.isEmpty() && !command.isEmpty()) {
            QStringList arguments;
            for (const auto arg : args) arguments.push_back(arg.toString());
            legacyCommands.emplace_back(command, arguments);
        }
    }
    const auto state = snapshot.isEmpty()
        ? Parameters{{"version", 1}, {"sketches", Parameters::array()}, {"features", Parameters::array()}}
        : Parameters::parse(snapshot.toStdString());
    if (state.at("version") != 1) throw std::runtime_error("不支持此 Geometry 日志版本。");

    std::vector<Draft> sketches;
    for (const auto& saved : state.at("sketches")) {
        Draft sketch;
        sketch.id = QString::fromStdString(saved.at("id").get<std::string>());
        sketch.retainedId = QString::fromStdString(saved.at("section").get<std::string>());
        const auto& plane = saved.at("plane");
        sketch.plane = {vectorFrom(plane.at(0)), vectorFrom(plane.at(1)),
                        vectorFrom(plane.at(2)), vectorFrom(plane.at(3))};
        for (const auto& point : saved.at("points")) sketch.model.addPoint(pointFrom(point));
        for (const auto& edge : saved.at("edges")) {
            const auto& through = edge.at(2);
            sketch.model.addEdge(sketch.model.points.at(edge.at(0).get<std::size_t>()),
                                 sketch.model.points.at(edge.at(1).get<std::size_t>()),
                                 through.is_null() ? std::nullopt : std::optional(pointFrom(through)));
        }
        sketches.push_back(std::move(sketch));
    }
    MeshParameters geometry;
    MeshIO::readParameters(generationPath_.toStdString(), geometry, true);
    std::vector<BodyFeature> features;
    const auto readProfile = [](const Parameters& saved) {
        ProfileBinding binding;
        binding.sketchId = QString::fromStdString(saved.at("sketch").get<std::string>());
        binding.soleContour = saved.at("soleContour").get<bool>();
        for (const auto& point : saved.at("anchors")) binding.anchors.push_back(pointFrom(point));
        return binding;
    };
    const auto hasSketch = [&](const QString& id) {
        return std::any_of(sketches.begin(), sketches.end(), [&](const auto& sketch) { return sketch.id == id; });
    };
    // The first snapshot writer called the same records "extrusions" and used flat profile fields.
    const auto records = state.value("features", state.value("extrusions", Parameters::array()));
    for (const auto& saved : records) {
        BodyFeature feature;
        feature.id = QString::fromStdString(saved.at("id").get<std::string>());
        feature.source = readProfile(saved.contains("source") ? saved.at("source") : saved);
        feature.first = saved.at("first").get<int>();
        feature.count = saved.at("count").get<int>();
        feature.signature = QString::fromStdString(saved.at("signature").get<std::string>());
        feature.amount = saved.contains("amount") ? saved.at("amount").get<double>() : saved.at("length").get<double>();
        feature.error = QString::fromStdString(saved.at("error").get<std::string>());
        if (const auto& displacement = saved.at("displacement"); !displacement.is_null())
            feature.displacement = vectorFrom(displacement);
        if (saved.contains("axis"))
            feature.axis = std::array{vectorFrom(saved.at("axis").at(0)), vectorFrom(saved.at("axis").at(1))};
        if (saved.contains("end")) {
            feature.loftEnd = readProfile(saved.at("end"));
            feature.loftOffset = saved.at("offset").get<int>();
            feature.reverseLoft = saved.at("reverse").get<bool>();
        }
        if (feature.first < 0 || feature.count < 1 || feature.signature.isEmpty()
            || blockSignature(geometry, feature.first, feature.count) != feature.signature) {
            report(QStringLiteral("日志中的一项 Body 与当前网格拓扑不匹配，已按导入实体显示。"), true);
            continue;
        }
        if (!hasSketch(feature.source.sketchId) || (feature.loftEnd && !hasSketch(feature.loftEnd->sketchId)))
            feature.error = QStringLiteral("原始草图已删除。");
        features.push_back(std::move(feature));
    }
    drafts_ = std::move(sketches);
    features_ = std::move(features);
    if (!state.value("legacyReplayed", false)) replayLegacyHistory(legacyCommands, geometry);
    if (!drafts_.empty()) {
        const auto& plane = draft().plane;
        point1_->setPoint(plane.origin);
        point2_->setPoint(plane.origin + (planeMethod_->currentIndex() == 1 ? plane.u : plane.normal));
        point3_->setPoint(plane.origin + plane.v);
    }
}

void SketchWorkspace::replayLegacyHistory(const std::vector<std::pair<QString, QStringList>>& commands,
                                          const MeshParameters& geometry)
{
    struct LoggedBody {
        BodyFeature feature;
        MeshParameters shape;
        int deletedBlock = -1;
        bool replace = false;
    };
    const auto index = [](const QString& value) {
        bool ok = false;
        const int parsed = value.toInt(&ok);
        return ok && parsed > 0 ? parsed - 1 : -1;
    };
    const auto worldPoint = [](const QString& value) {
        const auto c = value.split(',');
        if (c.size() != 3) throw std::runtime_error("旧日志需要三个坐标分量。");
        return Vector3{scalar(c[0]), scalar(c[1]), scalar(c[2])};
    };
    // Point-click logs used six significant digits, while deletion logged full precision.
    const auto samePoint = [](Vector3 a, Vector3 b) {
        const auto close = [](double x, double y) {
            return std::abs(x-y) <= 1e-10 + 5e-6*std::max(std::abs(x), std::abs(y));
        };
        return close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z);
    };
    const auto closeShape = [&](const MeshParameters& shape, int first) {
        if (first < 0 || first + shape.blocks.size() > geometry.blocks.size()) return false;
        const auto arcAt = [](const MeshParameters& mesh, int a, int b) -> const MeshEdge* {
            for (const auto& arc : mesh.edges)
                if (std::minmax(arc.v0, arc.v1) == std::minmax(a, b)) return &arc;
            return nullptr;
        };
        for (std::size_t i = 0; i < shape.blocks.size(); ++i) {
            const auto& a = shape.blocks[i].verts;
            const auto& b = geometry.blocks[first+i].verts;
            for (int j = 0; j < 8; ++j)
                if (!samePoint(shape.vertices[a[j]]*shape.scale, geometry.vertices[b[j]]*geometry.scale)) return false;
            for (const auto& axis : MeshGen::blockAxisEdges) for (const auto& pair : axis) {
                const auto* p = arcAt(shape, a[pair[0]], a[pair[1]]);
                const auto* q = arcAt(geometry, b[pair[0]], b[pair[1]]);
                if (bool(p) != bool(q) || (p && !samePoint(p->arcP*shape.scale, q->arcP*geometry.scale))) return false;
            }
        }
        return true;
    };

    std::vector<Draft> restored;
    std::vector<std::size_t> session;
    std::vector<LoggedBody> bodies;
    std::set<std::size_t> deletedSketches;
    std::optional<std::pair<int, std::size_t>> lastSketchDeletion;
    std::optional<std::size_t> lastBodyDeletion;
    int active = 0, sessionLine = 0, skipped = 0;
    QString firstIssue;
    const auto getSketch = [&](int ordinal) -> Draft& {
        if (ordinal < 0 || ordinal > static_cast<int>(commands.size()))
            throw std::runtime_error("旧日志使用了不存在的草图编号。");
        while (ordinal >= static_cast<int>(session.size())) {
            session.push_back(restored.size());
            Draft sketch;
            sketch.id = QStringLiteral("legacy-sketch-%1-%2").arg(sessionLine).arg(restored.size()+1);
            restored.push_back(std::move(sketch));
        }
        return restored.at(session.at(ordinal));
    };
    const auto input = emptyGeneration(geometry);
    const QRegularExpression loftLabel(QStringLiteral("^草图 (\\d+) / 轮廓 (\\d+)$"));
    const QRegularExpression sketchLabel(QStringLiteral("^草图 (\\d+) ·"));

    for (std::size_t line = 0; line < commands.size(); ++line) {
        const auto& command = commands[line].first;
        const auto& args = commands[line].second;
        const int ordinal = index(args.value(0));
        try {
            if (command == "openCase") {
                session.clear();
                sessionLine = static_cast<int>(line + 1);
                active = 0;
                lastSketchDeletion.reset();
                lastBodyDeletion.reset();
            } else if (command == "newSketch" && ordinal >= 0) {
                active = ordinal;
                getSketch(active);
            } else if (command == "setSketchPlane" && (args.size() == 2 || args.size() == 3) && args[0].contains(',')) {
                const auto a = worldPoint(args[0]), b = worldPoint(args[1]);
                getSketch(active).plane = args.size() == 2 ? SketchPlane::through(a, b)
                    : SketchPlane::through(a, b, worldPoint(args[2]));
            } else if (ordinal >= 0 && (command == "addPoint" || command == "addLine" || command == "addArc"
                                      || command == "deleteVertex" || command == "clearSketch")) {
                active = ordinal;
                auto& sketch = getSketch(active);
                const auto point = [&](int i) { return sketch.plane.local(worldPoint(args.value(i))); };
                if (command == "addPoint") sketch.model.addPoint(point(1));
                else if (command == "addLine" || command == "addArc")
                    sketch.model.addEdge(point(1), point(2), command == "addArc" ? std::optional(point(3)) : std::nullopt);
                else if (command == "clearSketch") sketch.model = {};
                else {
                    const auto target = worldPoint(args.value(1));
                    const auto& points = sketch.model.points;
                    auto match = std::find(points.begin(), points.end(), sketch.plane.local(target));
                    if (match == points.end()) {
                        for (auto p = points.begin(); p != points.end(); ++p) {
                            if (!samePoint(sketch.plane.world(*p), target)) continue;
                            if (match != points.end()) throw std::runtime_error("旧日志中的顶点匹配不唯一。");
                            match = p;
                        }
                    }
                    if (match == sketch.model.points.end()) throw std::runtime_error("旧日志中的顶点不存在。");
                    sketch.model.removePoint(match - sketch.model.points.begin());
                }
            } else if (command == "trimEdge" && args.size() == 2 && ordinal >= 0) {
                getSketch(active).model.trim(ordinal, scalar(args[1]));
            } else if (command == "deleteSketch") {
                const auto match = sketchLabel.match(args.value(0));
                const int removed = index(match.captured(1));
                if (removed >= 0 && removed < static_cast<int>(session.size())) {
                    const auto sketch = session[removed];
                    deletedSketches.insert(sketch);
                    lastSketchDeletion = std::make_pair(removed, sketch);
                    lastBodyDeletion.reset();
                    session.erase(session.begin() + removed);
                    active = std::clamp(active - (active > removed), 0, std::max(0, int(session.size())-1));
                }
            } else if (command == "deleteBody" && args.size() == 1 && ordinal >= 0) {
                LoggedBody deleted;
                deleted.deletedBlock = ordinal;
                lastBodyDeletion = bodies.size();
                lastSketchDeletion.reset();
                bodies.push_back(std::move(deleted));
            } else if (command == "undoDelete") {
                if (lastBodyDeletion && args.value(0).startsWith("Body ")) {
                    bodies.erase(bodies.begin() + *lastBodyDeletion);
                    lastBodyDeletion.reset();
                } else if (lastSketchDeletion && sketchLabel.match(args.value(0)).hasMatch()) {
                    const auto [ordinal, sketch] = *lastSketchDeletion;
                    deletedSketches.erase(sketch);
                    session.insert(session.begin() + std::min(ordinal, static_cast<int>(session.size())), sketch);
                    active = ordinal;
                    lastSketchDeletion.reset();
                }
            } else if ((command == "extrude" || command == "revolve") && ordinal >= 0) {
                const auto& sketch = getSketch(active);
                const auto loops = sketch.model.legacyContours();
                const auto& contour = loops.at(ordinal);
                LoggedBody body;
                auto& feature = body.feature;
                feature.id = QStringLiteral("legacy-body-%1").arg(line+1);
                feature.source = bindProfile(sketch.id, sketch.model, contour, loops.size() == 1);
                QString candidate;
                if (command == "extrude") {
                    body.replace = args.value(1) == "replace";
                    if (args.value(2) == "vector") {
                        feature.displacement = worldPoint(args.value(4)) - worldPoint(args.value(3));
                        feature.amount = norm(*feature.displacement);
                    } else feature.amount = scalar(args.value(3));
                    candidate = extrudeSketch(sketch.model, contour, sketch.plane, feature.amount,
                                              input, true, feature.displacement);
                } else {
                    body.replace = args.value(2) == "replace";
                    feature.amount = scalar(args.value(1));
                    feature.axis = std::array{worldPoint(args.value(3)), worldPoint(args.value(4))};
                    candidate = revolveSketch(sketch.model, contour, sketch.plane, (*feature.axis)[0],
                                              (*feature.axis)[1], feature.amount, input, true);
                }
                auto parameters = Serialization::parseDocument(candidate.toStdString(), "legacy body").value;
                MeshIO::decodeParameters(parameters, body.shape);
                bodies.push_back(std::move(body));
            } else if (command == "loft") {
                const auto start = loftLabel.match(args.value(0)), end = loftLabel.match(args.value(1));
                const int startIndex = index(start.captured(1)), endIndex = index(end.captured(1));
                if (startIndex < 0 || endIndex < 0 || startIndex >= static_cast<int>(session.size())
                    || endIndex >= static_cast<int>(session.size())) continue;
                const auto& a = getSketch(startIndex);
                const auto& b = getSketch(endIndex);
                const auto aLoops = a.model.legacyContours(), bLoops = b.model.legacyContours();
                const auto& ac = aLoops.at(index(start.captured(2)));
                const auto& bc = bLoops.at(index(end.captured(2)));
                LoggedBody body;
                body.feature.id = QStringLiteral("legacy-body-%1").arg(line+1);
                body.feature.source = bindProfile(a.id, a.model, ac, aLoops.size() == 1);
                body.feature.loftEnd = bindProfile(b.id, b.model, bc, bLoops.size() == 1);
                body.feature.loftOffset = args.value(2).toInt();
                body.feature.reverseLoft = args.value(3) == "reverse";
                const auto candidate = loftSketch(loftSection(a.model, ac, a.plane), loftSection(b.model, bc, b.plane),
                    body.feature.loftOffset, body.feature.reverseLoft, input, false);
                const auto parameters = Serialization::parseDocument(candidate.toStdString(), "legacy loft").value;
                MeshIO::decodeParameters(parameters, body.shape);
                bodies.push_back(std::move(body));
            }
        } catch (const std::exception& error) {
            if (firstIssue.isEmpty())
                firstIssue = QStringLiteral("%1（%2）").arg(command, QString::fromUtf8(error.what()));
            ++skipped;
        }
    }

    std::vector<bool> claimed(geometry.blocks.size());
    int unclaimed = static_cast<int>(geometry.blocks.size());
    for (const auto& feature : features_) {
        for (int i = feature.first; i < feature.first+feature.count; ++i) {
            if (!claimed[i]) --unclaimed;
            claimed[i] = true;
        }
    }
    std::size_t firstEvent = 0;
    int initialBlocks = unclaimed;
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        const auto& body = bodies[i];
        if (body.replace) firstEvent = i;
        initialBlocks += body.deletedBlock >= 0 ? 1 : -static_cast<int>(body.shape.blocks.size());
    }
    // Reconstruct legacy positions so a deleted feature cannot be linked to a later lookalike.
    const bool replaced = firstEvent > 0 || (!bodies.empty() && bodies.front().replace);
    std::vector<int> positions(replaced ? 0 : std::max(initialBlocks, 0), -1);
    for (std::size_t i = firstEvent; i < bodies.size(); ++i) {
        const auto& body = bodies[i];
        if (body.deletedBlock >= 0) {
            if (body.deletedBlock < static_cast<int>(positions.size())) positions.erase(positions.begin() + body.deletedBlock);
            else ++skipped;
        } else positions.insert(positions.end(), body.shape.blocks.size(), static_cast<int>(i));
    }
    int linked = 0;
    for (std::size_t at = 0; at < positions.size();) {
        const auto event = positions[at];
        const auto start = at++;
        if (event < 0) continue;
        while (at < positions.size() && positions[at] == event) ++at;
        auto& body = bodies[event];
        auto& feature = body.feature;
        const int count = static_cast<int>(body.shape.blocks.size());
        if (at-start != body.shape.blocks.size()) { ++skipped; continue; }
        const auto valid = [&](int first) {
            return closeShape(body.shape, first) &&
                std::none_of(claimed.begin()+first, claimed.begin()+first+count, [](bool used) { return used; });
        };
        int first = static_cast<int>(start);
        if (!valid(first)) {
            first = -1;
            for (int j = 0; j+count <= static_cast<int>(geometry.blocks.size()); ++j) {
                if (!valid(j)) continue;
                if (first >= 0) { first = -1; break; }
                first = j;
            }
        }
        if (first < 0) { ++skipped; continue; }
        feature.first = first;
        feature.count = count;
        feature.signature = blockSignature(geometry, first, count);
        std::fill(claimed.begin()+first, claimed.begin()+first+count, true);
        features_.push_back(std::move(feature));
        ++linked;
    }
    for (auto i = deletedSketches.rbegin(); i != deletedSketches.rend(); ++i)
        restored.erase(restored.begin()+*i);
    const auto sketchCount = restored.size();
    if (sketchCount || linked) {
        drafts_.insert(drafts_.begin(), std::make_move_iterator(restored.begin()), std::make_move_iterator(restored.end()));
        report(QStringLiteral("旧日志已恢复 %1 份草图、%2 个 Body 关联。").arg(sketchCount).arg(linked));
    }
    if (skipped) {
        auto warning = QStringLiteral("旧日志中有 %1 条操作或 Body 无法核对。").arg(skipped);
        if (!firstIssue.isEmpty()) warning += QStringLiteral("首项：%1").arg(firstIssue);
        report(warning, true);
    }
}

SketchWorkspace::ProfileBinding SketchWorkspace::bindProfile(
    const QString& sketchId, const SketchModel& graph, const SketchContour& contour, bool soleContour) const
{
    return {sketchId, contourAnchors(graph, contour), soleContour};
}

void SketchWorkspace::captureFeatureBlocks(BodyFeature& feature, const QString& candidate) const
{
    auto parameters = Serialization::parseDocument(candidate.toStdString(), "geometry feature").value;
    parameters.erase("SonicFile");
    MeshParameters geometry;
    MeshIO::decodeParameters(parameters, geometry);
    feature.count = static_cast<int>(geometry.blocks.size()) - feature.first;
    feature.signature = blockSignature(geometry, feature.first, feature.count);
    if (feature.signature.isEmpty()) throw std::runtime_error("新建 Body 没有有效分块。");
}

void SketchWorkspace::rememberFeature(BodyFeature feature, bool replace)
{
    if (replace) features_.clear();
    features_.push_back(std::move(feature));
    recordHistory();
    rebuildBodies();
    updateDraftTree();
    refreshScene();
}

void SketchWorkspace::sketchChanged()
{
    updateContours();
    auto linked = features_;
    bool changedGeometry = false, changedVisibility = false;
    const auto id = draft().id;
    if (std::any_of(linked.begin(), linked.end(), [&](const auto& feature) { return feature.uses(id); })) {
        auto geometry = Serialization::readSonicFile(generationPath_.toStdString()).body;
        const auto getSketch = [&](const ProfileBinding& binding) -> const Draft& {
            const auto sketch = std::find_if(drafts_.begin(), drafts_.end(), [&](const auto& candidate) {
                return binding.sketchId == candidate.id;
            });
            if (sketch == drafts_.end()) throw std::runtime_error("原始草图已删除。");
            return *sketch;
        };
        const auto getContour = [](const ProfileBinding& binding, const SketchTopology& topology) {
            return linkedContour(topology.graph, topology.faces, binding.anchors, binding.soleContour);
        };
        for (auto& feature : linked) {
            if (!feature.uses(id)) continue;
            const auto previousError = feature.error;
            try {
                MeshParameters existing;
                MeshIO::decodeParameters(geometry, existing, true);
                if (blockSignature(existing, feature.first, feature.count) != feature.signature)
                    throw std::runtime_error("关联的分块已在外部修改，无法安全更新。");
                const auto& source = getSketch(feature.source);
                const auto otherSourceTopology = source.id == id ? SketchTopology{} : source.model.topology();
                const auto& sourceTopology = source.id == id ? topology_ : otherSourceTopology;
                const auto& sourceGraph = sourceTopology.graph;
                const auto contour = getContour(feature.source, sourceTopology);
                const auto input = emptyGeneration(existing);
                auto endAnchors = std::vector<QPointF>{};
                QString value;
                if (feature.loftEnd) {
                    const auto& end = getSketch(*feature.loftEnd);
                    const auto otherEndTopology = end.id == id ? SketchTopology{} : end.model.topology();
                    const auto& endTopology = end.id == id ? topology_ : otherEndTopology;
                    const auto endContour = getContour(*feature.loftEnd, endTopology);
                    value = loftSketch(loftSection(sourceGraph, contour, source.plane),
                        loftSection(endTopology.graph, endContour, end.plane), feature.loftOffset,
                        feature.reverseLoft, input, false);
                    endAnchors = contourAnchors(endTopology.graph, endContour);
                } else if (feature.axis) {
                    value = revolveSketch(sourceGraph, contour, source.plane, (*feature.axis)[0],
                                          (*feature.axis)[1], feature.amount, input, true);
                } else {
                    value = extrudeSketch(sourceGraph, contour, source.plane, feature.amount,
                                          input, true, feature.displacement);
                }
                auto replacement = Serialization::parseDocument(value.toStdString(), "linked body").value;
                replacement.erase("SonicFile");
                MeshParameters parameters;
                MeshIO::decodeParameters(replacement, parameters);
                const int count = static_cast<int>(parameters.blocks.size());
                const auto signature = blockSignature(parameters, 0, count);
                if (signature != feature.signature) {
                    replaceFeatureBlocks(geometry, feature.first, feature.count, replacement);
                    for (auto& later : linked)
                        if (later.first > feature.first) later.first += count - feature.count;
                    feature.count = count;
                    feature.signature = signature;
                    changedGeometry = true;
                }
                feature.source.anchors = contourAnchors(sourceGraph, contour);
                if (feature.loftEnd) feature.loftEnd->anchors = std::move(endAnchors);
                if (!previousError.isEmpty()) report(QStringLiteral("关联 Body 已恢复。"));
                feature.error.clear();
            } catch (const std::exception& error) {
                feature.error = QString::fromUtf8(error.what());
                if (feature.error != previousError)
                    report(QStringLiteral("关联 Body 已隐藏：%1").arg(feature.error), true);
            }
            changedVisibility |= feature.error.isEmpty() != previousError.isEmpty();
        }
        if (!changedGeometry || saveGeneration(std::move(geometry))) {
            features_ = std::move(linked);
        } else {
            for (auto& feature : features_)
                if (feature.uses(id)) feature.error = QStringLiteral("更新后的拓扑未能写入 generation。");
            changedVisibility = true;
        }
        rebuildBodies();
    }
    recordHistory();
    if (changedGeometry || changedVisibility) refreshScene();
    else draw();
}

void SketchWorkspace::rebuildBodies()
{
    const QSignalBlocker quiet(tree_);
    const auto* selected = tree_->currentItem();
    const auto selectedFeature = selected ? selected->data(0, FeatureIdRole) : QVariant();
    const auto selectedBlock = selected ? selected->data(0, BodyIndexRole) : QVariant();
    qDeleteAll(bodies_->takeChildren());
    if (generationPath_.isEmpty()) return;
    try {
        MeshParameters parameters;
        MeshIO::readParameters(generationPath_.toStdString(), parameters, true);
        const auto owners = MeshGen::blockFaceOwners(parameters.blocks);
        for (std::size_t i = 0; i < parameters.blocks.size(); ++i) {
            const auto linked = std::find_if(features_.begin(), features_.end(), [&](const auto& feature) {
                return feature.first == static_cast<int>(i) &&
                    feature.signature == blockSignature(parameters, feature.first, feature.count);
            });
            if (linked != features_.end()) {
                const auto type = linked->loftEnd ? QStringLiteral("放样")
                    : linked->axis ? QStringLiteral("旋转") : QStringLiteral("拉伸");
                auto* item = new QTreeWidgetItem(bodies_, {QStringLiteral("Body %1 · %2 · %3 块")
                    .arg(i + 1).arg(type).arg(linked->count)});
                item->setData(0, FeatureIdRole, linked->id);
                if (selectedFeature.toString() == linked->id) tree_->setCurrentItem(item);
                const auto addSource = [&](const ProfileBinding& binding) {
                    auto* sourceItem = new QTreeWidgetItem(item, {QStringLiteral("原始草图已删除")});
                    const auto source = std::find_if(drafts_.begin(), drafts_.end(), [&](const auto& sketch) {
                        return sketch.id == binding.sketchId;
                    });
                    if (source == drafts_.end()) return;
                    sourceItem->setText(0, source->retainedId.isEmpty()
                        ? QStringLiteral("草图 %1").arg(source - drafts_.begin() + 1)
                        : QStringLiteral("保留截面"));
                    sourceItem->setData(0, SourceSketchRole, static_cast<int>(source - drafts_.begin()));
                    sourceItem->setToolTip(0, QStringLiteral("双击编辑关联草图"));
                };
                addSource(linked->source);
                if (linked->loftEnd) addSource(*linked->loftEnd);
                item->setExpanded(true);
                if (!linked->error.isEmpty()) {
                    item->setForeground(0, QColor(QStringLiteral("#b42318")));
                    item->setToolTip(0, linked->error);
                    item->setText(0, item->text(0) + QStringLiteral(" · 待修复"));
                }
                i += linked->count - 1;
                continue;
            }
            const auto& block = parameters.blocks[i];
            auto* body = new QTreeWidgetItem(bodies_, {QStringLiteral("Body %1 · 8 顶点").arg(i + 1)});
            body->setData(0, BodyIndexRole, static_cast<int>(i));
            if (selectedBlock.isValid() && selectedBlock.toInt() == static_cast<int>(i)) tree_->setCurrentItem(body);
            QStringList pairs;
            for (int layer = 0; layer < 2; ++layer) {
                QStringList ids;
                for (int j = 0; j < 4; ++j) ids << QString::number(block.verts[4*layer+j]);
                const bool shared = owners.at(MeshGen::faceKey(MeshGen::blockFace(block, layer))) > 1;
                auto label = QStringLiteral("截面 %1［%2］").arg(layer + 1).arg(ids.join(", "));
                if (shared) label += QStringLiteral(" · 共用");
                auto* section = new QTreeWidgetItem(body, {label});
                for (int j = 0; j < 4; ++j) {
                    const int vertex = block.verts[4*layer+j];
                    const auto position = parameters.vertices[vertex] * parameters.scale;
                    new QTreeWidgetItem(section, {QStringLiteral("V%1 · (%2)").arg(vertex).arg(xyz(position))});
                }
            }
            for (int j = 0; j < 4; ++j)
                pairs << QStringLiteral("%1 → %2").arg(block.verts[j]).arg(block.verts[j+4]);
            auto* feature = new QTreeWidgetItem(body, {QStringLiteral("双截面连接")});
            for (const auto& pair : pairs) new QTreeWidgetItem(feature, {pair});
            feature->setToolTip(0, QStringLiteral("由已保存的 hex 顶点顺序推导。"));
            body->setExpanded(parameters.blocks.size() == 1);
        }
        bodies_->setExpanded(true);
    } catch (const std::exception& error) {
        new QTreeWidgetItem(bodies_, {QString::fromUtf8(error.what())});
        bodies_->setExpanded(true);
    }
}

void SketchWorkspace::updateDraftTree()
{
    const QSignalBlocker block(tree_);
    const auto* current = tree_->currentItem();
    const auto selectedIndex = current ? current->data(0, DraftIndexRole) : QVariant();
    const auto selectedId = current ? current->data(0, SectionIdRole) : QVariant();
    qDeleteAll(sketchItems_->takeChildren());
    for (std::size_t i = 0; i < drafts_.size(); ++i) {
        if (!drafts_[i].retainedId.isEmpty()) continue;
        auto* item = new QTreeWidgetItem(sketchItems_, {QStringLiteral("草图 %1 · %2 点，%3 边")
            .arg(i + 1).arg(drafts_[i].model.points.size()).arg(drafts_[i].model.edges.size())});
        item->setData(0, DraftIndexRole, static_cast<int>(i));
        if (selectedIndex.isValid() && selectedIndex.toInt() == static_cast<int>(i)) tree_->setCurrentItem(item);
        item->setToolTip(0, QStringLiteral("双击进入绘制。草图保存在算例日志中。"));
        auto font = item->font(0);
        font.setBold(i == currentDraft_);
        item->setFont(0, font);
    }
    int index = 0;
    for (const auto& section : sections_) {
        if (!section.is_object() || !section.contains("id") || !section["id"].is_string()) continue;
        const auto id = QString::fromStdString(section["id"].get<std::string>());
        auto* item = new QTreeWidgetItem(sketchItems_,
            {QStringLiteral("保留截面 %1 · 4 边").arg(++index)});
        item->setData(0, SectionIdRole, id);
        if (selectedId.toString() == id) tree_->setCurrentItem(item);
        item->setToolTip(0, QStringLiteral("已保存在 generation.yaml。双击打开可编辑的平面截面。"));
        auto font = item->font(0);
        font.setBold(!drafts_.empty() && draft().retainedId == id);
        item->setFont(0, font);
    }
    updateDeleteAction();
    sketchItems_->setExpanded(true);
}

void SketchWorkspace::updateDeleteAction()
{
    const auto* item = tree_->currentItem();
    delete_->setEnabled(!sketchMode_ && !bodyOperation_ && item &&
        (item->data(0, BodyIndexRole).isValid() || item->data(0, FeatureIdRole).isValid() ||
         item->data(0, DraftIndexRole).isValid() || item->data(0, SectionIdRole).isValid()));
}

void SketchWorkspace::openSection(const QString& id)
{
    for (std::size_t i = 0; i < drafts_.size(); ++i) {
        if (drafts_[i].retainedId == id) {
            selectDraft(i);
            return;
        }
    }
    try {
        for (const auto& section : sections_) {
            if (section.value("id", std::string{}) != id.toStdString()) continue;
            auto [plane, model] = recoverSection(section);
            drafts_.push_back({plane, std::move(model), id, newId()});
            selectDraft(drafts_.size() - 1);
            return;
        }
    } catch (const std::exception& error) {
        QMessageBox::warning(tree_, QStringLiteral("打开保留截面"), QString::fromUtf8(error.what()));
    }
}

bool SketchWorkspace::saveGeneration(Model::Parameters body)
{
    const auto doc = Serialization::readSonicFile(generationPath_.toStdString());
    body["SonicFile"] = {{"object", "mesh"}, {"type", "generation"}};
    QString value;
    for (const auto& comment : doc.comments) value += QString::fromStdString(comment) + '\n';
    value += QString::fromStdString(body.dump(2)) + '\n';
    emit documentEdited(document_, 0, value);
    return generationText_ == value;
}

void SketchWorkspace::deleteSelection(bool confirm)
{
    if (sketchMode_ || bodyOperation_) return;
    const auto* item = tree_->currentItem();
    if (!item) return;
    const auto body = item->data(0, BodyIndexRole);
    const auto featureId = item->data(0, FeatureIdRole).toString();
    const auto draftIndex = item->data(0, DraftIndexRole);
    const auto sectionId = item->data(0, SectionIdRole).toString();
    if (!body.isValid() && featureId.isEmpty() && !draftIndex.isValid() && sectionId.isEmpty()) return;
    const auto label = item->text(0);
    const auto initialGeneration = generationText_;
    const auto initialPath = generationPath_;
    if (confirm) {
        const auto prompt = body.isValid()
            ? QStringLiteral("删除 %1？两端截面会保存到草图列表。").arg(label)
            : QStringLiteral("删除 %1？").arg(label);
        if (QMessageBox::question(tree_, QStringLiteral("删除"), prompt) != QMessageBox::Yes) return;
    }
    if (generationPath_ != initialPath || generationText_ != initialGeneration) return;

    try {
        if (body.isValid() || !featureId.isEmpty()) {
            auto geometry = Serialization::readSonicFile(generationPath_.toStdString()).body;
            int first = body.toInt(), count = 1;
            if (!featureId.isEmpty()) {
                const auto linked = std::find_if(features_.begin(), features_.end(), [&](const auto& feature) {
                    return feature.id == featureId;
                });
                if (linked == features_.end()) return;
                first = linked->first;
                count = linked->count;
                for (int i = first + count; i > first; --i) removeBody(geometry, i - 1);
            } else {
                const std::array ids{newId().toStdString(), newId().toStdString()};
                removeBody(geometry, first, ids);
            }
            if (saveGeneration(std::move(geometry))) {
                lastDeletion_ = Deletion{label, initialGeneration, generationText_, {}, 0, features_};
                features_.erase(std::remove_if(features_.begin(), features_.end(),
                    [&](const auto& feature) { return feature.id == featureId; }), features_.end());
                for (auto& feature : features_)
                    if (feature.first > first) feature.first -= count;
                updateUndo();
                emit operationRecorded("deleteBody", {QString::number(first + 1), featureId});
                recordHistory();
                rebuildBodies();
                updateDraftTree();
                mode_->setChecked(false);
                refreshScene();
                report(featureId.isEmpty() ? QStringLiteral("已删除实体，两端截面已保存。")
                    : QStringLiteral("已删除实体，关联草图已保留。"));
            }
            return;
        }

        Deletion deleted;
        deleted.label = label;
        deleted.features = features_;
        auto existingDraft = draftIndex.isValid() ? std::optional<int>(draftIndex.toInt()) : std::nullopt;
        if (!sectionId.isEmpty()) {
            auto geometry = Serialization::readSonicFile(generationPath_.toStdString()).body;
            auto& sections = geometry.at("sketches");
            const auto id = sectionId.toStdString();
            const auto pos = std::find_if(sections.begin(), sections.end(), [&](const auto& section) {
                return section.value("id", std::string{}) == id;
            });
            if (pos == sections.end()) return;
            sections.erase(pos);
            if (!saveGeneration(std::move(geometry))) return;
            deleted.before = initialGeneration;
            deleted.after = generationText_;
            for (std::size_t i = 0; i < drafts_.size(); ++i)
                if (drafts_[i].retainedId == sectionId) existingDraft = static_cast<int>(i);
        }
        if (existingDraft) {
            const auto index = static_cast<std::size_t>(*existingDraft);
            deleted.index = index;
            deleted.draft = std::move(drafts_.at(index));
            for (auto& feature : features_)
                if (feature.uses(deleted.draft->id)) feature.error = QStringLiteral("原始草图已删除。");
            drafts_.erase(drafts_.begin() + index);
            pending_.clear();
            if (currentDraft_ > index) --currentDraft_;
            if (drafts_.empty()) {
                currentDraft_ = 0;
                mode_->setChecked(false);
            } else {
                currentDraft_ = std::min(currentDraft_, drafts_.size() - 1);
                if (sketchMode_) selectDraft(currentDraft_);
            }
        }
        lastDeletion_ = std::move(deleted);
        updateUndo();
        updateContours();
        rebuildBodies();
        refreshScene();
        emit operationRecorded("deleteSketch", {sectionId.isEmpty() ? label : sectionId});
        recordHistory();
        report(QStringLiteral("已删除草图。"));
    } catch (const std::exception& error) {
        QMessageBox::warning(tree_, QStringLiteral("删除失败"), QString::fromUtf8(error.what()));
    }
}

void SketchWorkspace::updateUndo()
{
    if (lastDeletion_ && !lastDeletion_->after.isEmpty()
        && generationText_ != lastDeletion_->after)
        lastDeletion_.reset();
    undo_->setEnabled(lastDeletion_.has_value());
    undo_->setToolTip(lastDeletion_ ? QStringLiteral("恢复 %1").arg(lastDeletion_->label)
                                   : QStringLiteral("只能撤回最近一次删除。"));
}

void SketchWorkspace::undoDeletion()
{
    if (!lastDeletion_) return;
    const auto deleted = *lastDeletion_;
    if (!deleted.after.isEmpty()) {
        if (generationText_ != deleted.after || document_ < 0) return;
        emit documentEdited(document_, 0, deleted.before);
        if (generationText_ != deleted.before) return;

        // Opening a retained section creates a session draft. Drop drafts whose
        // saved section was removed by restoring the earlier geometry document.
        for (std::size_t i = drafts_.size(); i > 0; --i) {
            const auto& id = drafts_[i-1].retainedId;
            if (id.isEmpty()) continue;
            const auto found = std::any_of(sections_.begin(), sections_.end(), [&](const auto& section) {
                return section.is_object() && section.value("id", std::string{}) == id.toStdString();
            });
            if (found) continue;
            drafts_.erase(drafts_.begin() + (i-1));
            if (currentDraft_ >= i) --currentDraft_;
        }
    }
    if (deleted.draft) {
        const auto position = std::min(deleted.index, drafts_.size());
        drafts_.insert(drafts_.begin() + position, *deleted.draft);
        currentDraft_ = position;
    } else {
        currentDraft_ = drafts_.empty() ? 0 : std::min(currentDraft_, drafts_.size() - 1);
    }
    if (deleted.draft) {
        for (auto& feature : features_) {
            if (!feature.uses(deleted.draft->id)) continue;
            const auto original = std::find_if(deleted.features.begin(), deleted.features.end(),
                [&](const auto& saved) { return saved.id == feature.id; });
            if (original != deleted.features.end()) feature.error = original->error;
        }
    } else {
        features_ = deleted.features;
    }
    pending_.clear();
    if (drafts_.empty()) mode_->setChecked(false);
    else if (sketchMode_) selectDraft(currentDraft_);
    lastDeletion_.reset();
    updateUndo();
    emit operationRecorded("undoDelete", {deleted.label});
    if (deleted.draft) {
        sketchChanged();
        refreshScene();
    } else {
        updateContours();
        rebuildBodies();
        refreshScene();
        recordHistory();
    }
    report(QStringLiteral("已恢复 %1。").arg(deleted.label));
}

void SketchWorkspace::selectDraft(std::size_t index)
{
    if (index >= drafts_.size()) return;
    currentDraft_ = index;
    const auto& plane = draft().plane;
    point1_->setPoint(plane.origin);
    point2_->setPoint(plane.origin + (planeMethod_->currentIndex() == 1 ? plane.u : plane.normal));
    point3_->setPoint(plane.origin + plane.v);
    if (sketchMode_) setSketchMode(true);
    else mode_->setChecked(true);
    for (int i = 0; i < sketchItems_->childCount(); ++i) {
        auto* item = sketchItems_->child(i);
        const auto draftIndex = item->data(0, DraftIndexRole);
        if ((draftIndex.isValid() && draftIndex.toInt() == static_cast<int>(index)) ||
            (!draft().retainedId.isEmpty() && item->data(0, SectionIdRole).toString() == draft().retainedId)) {
            tree_->setCurrentItem(item);
            break;
        }
    }
}

void SketchWorkspace::setSketchMode(bool sketch)
{
    stopPlanePick();
    cancelBodyOperation();
    sketchMode_ = sketch;
    if (sketch && drafts_.empty()) {
        Draft first;
        first.id = newId();
        drafts_.push_back(std::move(first));
        point1_->setPoint({0, 0, 0});
        point2_->setPoint(planeMethod_->currentIndex() == 1 ? Vector3{1, 0, 0} : Vector3{0, 0, 1});
        point3_->setPoint({0, 1, 0});
    }
    pending_.clear();
    updateContours();
    refreshScene();
    updateTools();
    emit modeChanged();
    updateSelection();
    draw();
}

void SketchWorkspace::applyPlane()
{
    try {
        stopPlanePick();
        const auto first = point1_->point(), second = point2_->point();
        QStringList arguments{draft().id, pointCoordinates(first), pointCoordinates(second)};
        if (planeMethod_->currentIndex() == 1) {
            draft().plane = SketchPlane::through(first, second, point3_->point());
            arguments << pointCoordinates(point3_->point());
        } else {
            draft().plane = SketchPlane::through(first, second);
        }
        emit operationRecorded("setSketchPlane", arguments);
        pending_.clear();
        sketchChanged();
        frameSketch();
        if (tool_ == Plane) tools_[Point]->trigger();
        report(QStringLiteral("已设置草图平面。"));
    } catch (const std::exception& exception) {
        report(QString::fromUtf8(exception.what()), true);
    }
}

void SketchWorkspace::pickPlanePoint(CoordinatesEdit* field)
{
    if (planePickField_ == field) {
        stopPlanePick();
        return;
    }
    if (!sketchMode_) return;
    if (!planePickField_) {
        viewer_.showBodyCamera();
        try {
            QString error;
            if (!viewer_.showNativeGeometry(visibleGeometry(), &error)) {
                throw std::runtime_error(error.toStdString());
            }
        } catch (const std::exception& error) {
            frameSketch();
            report(QString::fromUtf8(error.what()), true);
            return;
        }
        viewer_.setGeometryPicking(true);
    }
    planePickField_ = field;
    setStatus(QStringLiteral("在 3D 视图中单击顶点。再次点击同一个「拾取」按钮可取消。"));
}

void SketchWorkspace::stopPlanePick()
{
    if (!planePickField_) return;
    planePickField_.clear();
    viewer_.setGeometryPicking(false);
    if (sketchMode_ && !drafts_.empty()) {
        frameSketch();
        draw();
    }
}

void SketchWorkspace::updateSelection()
{
    if (bodyOperation_) return;
    const auto* item = tree_->currentItem();
    const auto body = item ? item->data(0, BodyIndexRole) : QVariant();
    const auto id = item ? item->data(0, FeatureIdRole).toString() : QString();
    const auto extrusion = std::find_if(features_.begin(), features_.end(), [&](const auto& feature) {
        return feature.id == id;
    });
    int count = 0, first = 0;
    if (!sketchMode_ && (body.isValid() || (extrusion != features_.end() && extrusion->error.isEmpty()))) {
        const auto original = body.isValid() ? body.toInt() : extrusion->first;
        const auto it = std::find(visibleBlockIds_.begin(), visibleBlockIds_.end(), original);
        if (it != visibleBlockIds_.end()) {
            first = static_cast<int>(it - visibleBlockIds_.begin());
            count = body.isValid() ? 1 : extrusion->count;
        }
    }
    viewer_.highlightBlock(first, count);
}

void SketchWorkspace::frameSketch()
{
    const auto& plane = draft().plane;
    std::optional<QPointF> min, max;
    const auto include = [&](QPointF p) {
        if (!min) {
            min = max = p;
            return;
        }
        min->setX(std::min(min->x(),p.x()));
        min->setY(std::min(min->y(),p.y()));
        max->setX(std::max(max->x(),p.x()));
        max->setY(std::max(max->y(),p.y()));
    };
    for (auto p : draft().model.points) include(p);
    for (const auto& edge : draft().model.edges) for (auto p : draft().model.sample(edge)) include(p);
    if (!min && references_->isChecked()) {
        try {
            const auto mesh = visibleGeometry();
            for (auto point : mesh.vertices) include(plane.local(point * mesh.scale));
            for (const auto& sketch : drafts_)
                for (auto point : sketch.model.points) include(plane.local(sketch.plane.world(point)));
            for (const auto& section : sections_)
                for (const auto& point : section.at("points")) include(plane.local(vectorFrom(point)));
        } catch (const std::exception& error) {
            report(QString::fromUtf8(error.what()), true);
        }
    }
    const double span = min ? std::max(max->x()-min->x(),max->y()-min->y()) : 0.0;
    viewer_.lookAtSketch(min ? plane.world((*min+*max)/2) : plane.origin, plane.normal, plane.v,
                         span > 0 ? 0.65*span : 1.0);
    viewer_.setSketchReferencesVisible(references_->isChecked());
}

void SketchWorkspace::enterPoint()
{
    if (!sketchMode_ || tool_ != Point) return;
    try {
        addSketchPoint({scalar(sketchCoordinates_[0]->text()), scalar(sketchCoordinates_[1]->text())});
        frameSketch();
        draw();
    } catch (const std::exception& exception) {
        report(QString::fromUtf8(exception.what()), true);
    }
}

void SketchWorkspace::addSketchPoint(QPointF point)
{
    const auto size = draft().model.points.size();
    draft().model.addPoint(point);
    if (draft().model.points.size() == size) {
        report(QStringLiteral("重复点：草图中已存在 (%1, %2)。").arg(point.x()).arg(point.y()), true);
        return;
    }
    emit operationRecorded("addPoint", {draft().id, pointCoordinates(draft().plane.world(point))});
    sketchChanged();
    report(QStringLiteral("已添加点 (%1, %2)。").arg(point.x()).arg(point.y()));
}

std::optional<SketchWorkspace::SnapPoint> SketchWorkspace::snap(QPointF pixel) const
{
    const auto world = viewer_.sketchWorldAt(pixel);
    if (!world) return std::nullopt;
    auto point = draft().plane.local(*world);
    double best = 10*10;
    std::optional<QPointF> snapped;
    const bool fixedRadius = tool_ == Arc && centerArcMode() && pending_.size() == 2;
    const auto length = [](QPointF p) { return std::hypot(p.x(), p.y()); };
    const double radius = fixedRadius ? length(pending_[1]-pending_[0]) : 0.0;
    for (const auto existing : draft().model.points) {
        if (fixedRadius && std::abs(length(existing-pending_[0])-radius) > 1e-10*radius)
            continue;
        const auto distance = squared(viewer_.sketchScreenAt(draft().plane.world(existing))-pixel);
        if (distance < best) {
            best = distance;
            snapped = existing;
        }
    }
    if (snapped) return SnapPoint{*snapped, true};

    if (tool_ == Line) {
        std::optional<QPointF> onEdge;
        best = 8*8;
        for (const auto& edge : draft().model.edges) {
            const auto candidate = draft().model.closestPoint(edge, point);
            const auto gap = squared(viewer_.sketchScreenAt(draft().plane.world(candidate))-pixel);
            if ((!pending_.empty() && candidate == pending_.front()) || gap >= best) continue;
            best = gap;
            onEdge = candidate;
        }
        if (onEdge) return SnapPoint{*onEdge};
    }

    if (tool_ == Line && pending_.size() == 1) {
        const auto start = pending_.front();
        const auto d = point - start;
        const double dx = std::abs(d.x()), dy = std::abs(d.y());
        static const double slope = std::tan(5.0 * std::acos(-1.0) / 180.0);
        if (dy < dx * slope) point.setY(start.y());
        else if (dx < dy * slope) point.setX(start.x());
    }
    return SnapPoint{point};
}

bool SketchWorkspace::centerArcMode() const { return arcMethod_->currentIndex() == 0; }

SketchWorkspace::ArcInput SketchWorkspace::arcInput(const SnapPoint& cursor)
{
    if (!centerArcMode()) return {pending_[0], cursor.point, pending_[1]};

    const auto center = pending_[0], start = pending_[1];
    const auto radial = start-center, direction = cursor.point-center;
    const auto radius = std::hypot(radial.x(), radial.y());
    const auto length = std::hypot(direction.x(), direction.y());
    if (!(length > 1e-12*radius))
        throw std::runtime_error("圆弧终点方向不能落在圆心上。");
    const auto u = radial/radius, v = direction/length;
    const double turn = 2*std::acos(-1.0);
    const double angle = std::atan2(u.x()*v.y() - u.y()*v.x(), QPointF::dotProduct(u, v));
    arcSweep_ = angle + turn*std::round((arcSweep_-angle)/turn);
    if (std::abs(arcSweep_) <= 1e-8 || std::abs(arcSweep_) >= turn-1e-8)
        throw std::runtime_error("圆弧扫角须大于零且小于一整圈。");

    const double half = arcSweep_/2;
    const auto through = center + QPointF(u.x()*std::cos(half) - u.y()*std::sin(half),
                                          u.x()*std::sin(half) + u.y()*std::cos(half))*radius;
    const auto end = cursor.existing ? cursor.point : center + v*radius;
    return {start, end, through};
}

void SketchWorkspace::hover(QPointF pixel)
{
    std::vector<std::vector<Vector3>> paths;
    const auto point = sketchMode_ && tool_ != Trim && tool_ != Plane ? snap(pixel) : std::nullopt;
    if (point) {
        const auto& plane = draft().plane;
        const auto position = plane.world(point->point);
        if ((tool_ == Line || tool_ == Arc) && pending_.size() == 1)
            paths.push_back({plane.world(pending_.front()), position});
        if (tool_ == Arc && pending_.size() == 2) {
            try {
                const auto arc = arcInput(*point);
                const auto samples = sampleSketchArc(arc.start, arc.end, arc.through);
                auto& path = paths.emplace_back();
                for (auto p : samples) path.push_back(plane.world(p));
                if (!centerArcMode()) paths.push_back({plane.world(arc.through), position});
            } catch (const std::runtime_error&) {
                // Collinear control points are common while positioning a three-point arc.
                if (!centerArcMode())
                    paths.push_back({plane.world(pending_[0]), plane.world(pending_[1]), position});
            }
        }
        if (point->existing) {
            const auto center = viewer_.sketchScreenAt(position);
            std::vector<Vector3> ring;
            constexpr int sides = 24;
            const auto right = viewer_.sketchWorldAt(center + QPointF(7, 0));
            const auto down = viewer_.sketchWorldAt(center + QPointF(0, 7));
            if (right && down) {
                const auto dx = *right - position;
                const auto dy = *down - position;
                for (int i = 0; i <= sides; ++i) {
                    const double angle = 2 * std::acos(-1.0) * i / sides;
                    ring.push_back(position + dx*std::cos(angle) + dy*std::sin(angle));
                }
                paths.push_back(std::move(ring));
            }
        }
    }
    viewer_.drawSketchCursor(paths);
}

void SketchWorkspace::click(QPointF pixel)
{
    if (!sketchMode_ || tool_ == Plane) return;
    try {
        if (tool_ == Trim) {
            const auto message = trim(pixel);
            if (!message.isEmpty()) {
                sketchChanged();
                report(message);
            }
        } else {
            const auto point = snap(pixel);
            if (!point) return;
            if (tool_ == Point) {
                addSketchPoint(point->point);
            } else if (pending_.empty() || (tool_ == Arc && pending_.size() == 1)) {
                if (!pending_.empty() && point->point == pending_.front())
                    throw std::runtime_error("圆弧的前两个定义点必须不同。");
                pending_.push_back(point->point);
                arcSweep_ = 0.0;
            } else {
                auto start = pending_.front(), end = point->point;
                std::optional<QPointF> through;
                if (tool_ == Arc) {
                    const auto arc = arcInput(*point);
                    start = arc.start;
                    end = arc.end;
                    through = arc.through;
                }
                draft().model.addEdge(start, end, through);
                pending_.clear();
                const auto world = [&](QPointF p) { return pointCoordinates(draft().plane.world(p)); };
                QStringList endpoints{draft().id, world(start), world(end)};
                if (through) endpoints << world(*through);
                emit operationRecorded(through ? "addArc" : "addLine", endpoints);
                sketchChanged();
                report(through ? QStringLiteral("已添加圆弧。") : QStringLiteral("已添加直线。"));
            }
        }
        updateTools();
        draw();
        hover(pixel);
    } catch (const std::exception& exception) {
        if (tool_ != Arc) pending_.clear();
        report(QString::fromUtf8(exception.what()), true);
        draw();
        hover(pixel);
    }
}

QString SketchWorkspace::trim(QPointF pixel)
{
    const auto& points = draft().model.points;
    std::optional<std::size_t> vertex;
    double nearest = 9*9;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const auto distance = squared(viewer_.sketchScreenAt(draft().plane.world(points[i])) - pixel);
        if (distance >= nearest) continue;
        nearest = distance;
        vertex = i;
    }
    if (vertex) {
        const auto position = pointCoordinates(draft().plane.world(points[*vertex]));
        draft().model.removePoint(*vertex);
        emit operationRecorded("deleteVertex", {draft().id, position});
        return QStringLiteral("已删除顶点及相连的边。");
    }
    double best = 12*12;
    std::optional<std::size_t> selected;
    double along = 0;
    for (std::size_t i=0;i<draft().model.edges.size();++i) {
        const auto path = draft().model.sample(draft().model.edges[i]);
        auto a = viewer_.sketchScreenAt(draft().plane.world(path.front()));
        for (std::size_t j=1;j<path.size();++j) {
            const auto b = viewer_.sketchScreenAt(draft().plane.world(path[j]));
            const auto direction = b-a;
            if (squared(direction) > 0) {
                const double t = std::clamp(QPointF::dotProduct(pixel-a,direction)/squared(direction),0.,1.);
                const auto distance = squared(pixel-(a+direction*t));
                if (distance < best) {
                    best = distance;
                    selected = i;
                    along = (j-1+t)/(path.size()-1);
                }
            }
            a = b;
        }
    }
    if (selected) {
        draft().model.trim(*selected,along);
        emit operationRecorded("trimEdge", {draft().id, QString::number(*selected + 1), QString::number(along)});
        return QStringLiteral("已裁剪线段。");
    }
    return {};
}

void SketchWorkspace::updateContours()
{
    topology_ = {};
    topologyError_.clear();
    if (!drafts_.empty()) {
        try {
            topology_ = draft().model.topology();
        } catch (const std::exception& error) {
            topologyError_ = QString::fromUtf8(error.what());
        }
    }
    updateDraftTree();
    const int previous = profile_->currentIndex();
    const QSignalBlocker blocker(profile_);
    profile_->clear();
    for (std::size_t i = 0; i < topology_.faces.size(); ++i)
        profile_->addItem(QStringLiteral("封闭面 %1 · %2 条边").arg(i+1).arg(topology_.faces[i].size()));
    if (!topology_.faces.empty()) profile_->setCurrentIndex(std::clamp(previous,0,profile_->count()-1));
    updateTools();
}

void SketchWorkspace::updateTools()
{
    mode_->setToolTip(sketchMode_ ? QStringLiteral("Sketch · 切换到 Body")
                                 : QStringLiteral("Body · 切换到 Sketch"));
    const bool extruding = bodyOperation_ != nullptr;
    mode_->setEnabled(viewer_.vtkAvailable() && !extruding);
    newSketch_->setEnabled(viewer_.vtkAvailable() && !extruding);
    definePlane_->setEnabled(viewer_.vtkAvailable() && !extruding);
    definePlane_->setChecked(sketchMode_ && tool_ == Plane);
    clearSketch_->setEnabled(sketchMode_ && !drafts_.empty() && !draft().model.points.empty());
    updateDeleteAction();
    references_->setEnabled(sketchMode_ && viewer_.vtkAvailable());
    for (auto* tool : tools_) tool->setEnabled(sketchMode_);
    for (auto* tool : cameraTools_) tool->setEnabled(!sketchMode_ && viewer_.vtkAvailable());
    const bool bodyReady = !sketchMode_ && document_ >= 0 && profile_->currentIndex() >= 0;
    extrude_->setEnabled(bodyReady);
    revolve_->setEnabled(bodyReady);
    loft_->setEnabled(!sketchMode_ && document_ >= 0 && drafts_.size() >= 2);
    sidebarUpper_->setCurrentWidget(sketchMode_ ? planePage_ : tree_);
    if (sketchMode_ && !drafts_.empty()) {
        planeTitle_->setText(draft().retainedId.isEmpty()
            ? QStringLiteral("草图 %1 · 平面").arg(currentDraft_ + 1)
            : QStringLiteral("保留截面 · 草图平面"));
    }
    bodyPanel_->setVisible(!sketchMode_ && !extruding);
    dictionary_->setVisible(!sketchMode_ && !extruding);
    sketchPointRow_->setVisible(sketchMode_ && tool_ == Point);
    arcPanel_->setVisible(sketchMode_ && tool_ == Arc);
    status_->setVisible(!sketchMode_ || (tool_ != Plane && tool_ != Point));
    formula_->setText(QStringLiteral("平面 n·(x − Point 1) = 0\n法向 n = (%1)").arg(xyz(drafts_.empty() ? SketchPlane{}.normal : draft().plane.normal)));
    if (!sketchMode_) {
        if (document_ < 0) setStatus(QStringLiteral("请打开带已注册 generation 的算例。"));
        else if (!topologyError_.isEmpty()) setStatus(QStringLiteral("草图拓扑：%1").arg(topologyError_));
        else if (topology_.hasHoles) setStatus(QStringLiteral("可单独选择简单封闭面。带孔的面暂不支持扫掠。"));
        else setStatus(QStringLiteral("Body · 选择一个封闭面后拉伸或旋转。"));
    } else if (tool_ == Point) {
        setStatus(QStringLiteral("Sketch · 单击放点，也可输入坐标。中键平移，滚轮缩放。"));
    } else if (tool_ == Trim) {
        setStatus(QStringLiteral("Sketch · 单击顶点删除它及相连线段。单击线段可裁剪。"));
    } else if (tool_ == Plane) {
        setStatus(QStringLiteral("设置当前草图的平面。"));
    } else if (tool_ == Arc) {
        const auto stage = pending_.size();
        if (centerArcMode()) {
            setStatus(stage == 0 ? QStringLiteral("单击圆心。")
                : stage == 1 ? QStringLiteral("单击起点，同时确定半径。")
                : QStringLiteral("沿圆周移动鼠标确定扫角，再单击终点。"));
        } else {
            setStatus(stage == 0 ? QStringLiteral("单击弧线起点。")
                : stage == 1 ? QStringLiteral("单击弧线经过的中间点。")
                : QStringLiteral("移动鼠标预览经过中间点的弧线，再单击终点。"));
        }
    } else if (pending_.empty()) {
        setStatus(QStringLiteral("Sketch · 选择起点，靠近已有点会自动吸附。"));
    } else {
        setStatus(QStringLiteral("Sketch · 选择终点。"));
    }
}

void SketchWorkspace::draw()
{
    if (bodyOperation_) return;
    viewer_.drawSketchCursor({});
    const bool references = sketchMode_ && references_->isChecked() && !planePickField_;
    std::vector<std::vector<Vector3>> referencePaths;
    const auto addReference = [&](const SketchPlane& plane, const SketchModel& model) {
        for (auto point : model.points) referencePaths.push_back({plane.world(point)});
        for (const auto& edge : model.edges) {
            auto& path = referencePaths.emplace_back();
            for (auto point : model.sample(edge)) path.push_back(plane.world(point));
        }
    };
    if (references) {
        for (std::size_t i = 0; i < drafts_.size(); ++i)
            if (i != currentDraft_) addReference(drafts_[i].plane, drafts_[i].model);
        for (const auto& section : sections_) {
            const auto id = section.value("id", std::string{});
            if (std::any_of(drafts_.begin(), drafts_.end(), [&](const auto& sketch) {
                    return sketch.retainedId.toStdString() == id;
                })) continue;
            const auto pointAt = [&](int i) { return vectorFrom(section.at("points").at(i)); };
            for (int edge = 0; edge < 4; ++edge) {
                const auto a = pointAt(edge), b = pointAt((edge+1)%4);
                const auto& middle = section.at("arcs").at(edge);
                if (middle.is_null()) {
                    referencePaths.push_back({a, b});
                } else {
                    const ArcEdge arc(a, b, vectorFrom(middle));
                    auto& path = referencePaths.emplace_back();
                    for (int i = 0; i <= 32; ++i) path.push_back(arc.evaluate(i/32.0));
                }
            }
        }
    }
    std::vector<Vector3> points;
    std::vector<std::vector<Vector3>> lines, selected, filled, selection;
    if (!drafts_.empty()) {
        for (auto p : draft().model.points) points.push_back(draft().plane.world(p));
        for (auto p : pending_) points.push_back(draft().plane.world(p));
        const auto edgePath = [&](const SketchModel& model, const SketchEdge& edge) {
            std::vector<Vector3> result;
            for (auto p : model.sample(edge)) result.push_back(draft().plane.world(p));
            return result;
        };
        for (const auto& edge : draft().model.edges) lines.push_back(edgePath(draft().model, edge));
        if (!sketchMode_ && profile_->currentIndex() >= 0) {
            for (const auto& edge : topology_.faces.at(profile_->currentIndex()))
                selected.push_back(edgePath(topology_.graph, edge));
        }
        if (sketchMode_) {
            for (const auto& contour : topology_.faces) {
                const auto dividers = hexSectionDividers(topology_.graph, contour);
                if (!dividers) continue;
                auto& polygon = filled.emplace_back();
                for (const auto& edge : contour) {
                    const auto path = edgePath(topology_.graph, edge);
                    polygon.insert(polygon.end(), path.begin(), path.end() - 1);
                }
                for (const auto& divider : *dividers)
                    lines.push_back({draft().plane.world(divider[0]), draft().plane.world(divider[1])});
            }
        }
    }
    const auto mark = [&](const SketchPlane& plane, const SketchModel& model) {
        for (const auto& edge : model.edges) {
            auto& path = selection.emplace_back();
            for (auto p : model.sample(edge)) path.push_back(plane.world(p));
        }
    };
    if (const auto* item = tree_->currentItem(); item && (!sketchMode_ || references)) {
        const auto index = item->data(0, DraftIndexRole);
        const auto sectionId = item->data(0, SectionIdRole).toString();
        if (index.isValid() && static_cast<std::size_t>(index.toInt()) < drafts_.size()) {
            const auto& chosen = drafts_[index.toInt()];
            mark(chosen.plane, chosen.model);
        } else if (!sectionId.isEmpty()) {
            const auto active = std::find_if(drafts_.cbegin(), drafts_.cend(), [&](const auto& sketch) {
                return sketch.retainedId == sectionId;
            });
            if (active != drafts_.cend()) {
                mark(active->plane, active->model);
            } else {
                try {
                    const auto point = [](const Model::Parameters& node) {
                        return Vector3{node.at(0).get<double>(), node.at(1).get<double>(), node.at(2).get<double>()};
                    };
                    for (const auto& section : sections_) {
                        if (section.value("id", std::string{}) != sectionId.toStdString()) continue;
                        for (int edge = 0; edge < 4; ++edge) {
                            const auto a = point(section.at("points").at(edge));
                            const auto b = point(section.at("points").at((edge + 1) % 4));
                            const auto& arc = section.at("arcs").at(edge);
                            if (arc.is_null()) selection.push_back({a, b});
                            else {
                                ArcEdge curve(a, b, point(arc));
                                auto& path = selection.emplace_back();
                                for (int i = 0; i <= 32; ++i) path.push_back(curve.evaluate(i/32.0));
                            }
                        }
                        break;
                    }
                } catch (const std::exception& e) {
                    selection.clear();
                    setStatus(QString::fromUtf8(e.what()));
                }
            }
        }
    }
    if (sketchMode_ && !planePickField_)
        selected.insert(selected.end(), selection.begin(), selection.end());
    else if (!selection.empty())
        viewer_.drawSketchCursor(selection);
    viewer_.drawSketch(points, lines, selected, filled);
    viewer_.drawSketchReferences(referencePaths);
}

void SketchWorkspace::createLoft()
{
    if (sketchMode_ || document_ < 0 || !viewer_.vtkAvailable()) return;
    struct Candidate {
        std::size_t draft;
        LoftSection section;
        ProfileBinding binding;
    };
    std::vector<Candidate> candidates;
    QStringList labels;
    for (std::size_t i = 0; i < drafts_.size(); ++i) {
        const auto& sketch = drafts_[i];
        SketchTopology topology;
        try {
            topology = sketch.model.topology();
        } catch (const std::exception& error) {
            report(QStringLiteral("草图 %1：%2").arg(i+1).arg(QString::fromUtf8(error.what())), true);
            continue;
        }
        for (std::size_t j = 0; j < topology.faces.size(); ++j) {
            try {
                const auto& face = topology.faces[j];
                auto section = loftSection(topology.graph, face, sketch.plane);
                candidates.push_back({i, section, bindProfile(sketch.id, topology.graph, face, topology.faces.size() == 1)});
                labels << QStringLiteral("草图 %1 / 封闭面 %2").arg(i + 1).arg(j + 1);
            } catch (const std::runtime_error&) {
                // Only profiles supported by the loft operation appear as inputs.
            }
        }
    }
    if (candidates.empty() || candidates.front().draft == candidates.back().draft) {
        report(QStringLiteral("放样需要两份草图，各有一个可用的四边闭合轮廓。"), true);
        return;
    }

    const auto original = generationText_;
    const auto source = generationPath_;
    MeshParameters reference;
    try {
        MeshIO::readParameters(source.toStdString(), reference, true);
    } catch (const std::exception& e) {
        report(QString::fromUtf8(e.what()), true);
        return;
    }
    const int firstBody = static_cast<int>(reference.blocks.size());
    const auto hidden = hiddenBlocks(reference);
    cancelBodyOperation();
    auto* layout = beginBodyOperation(QStringLiteral("双草图放样"));
    auto* panel = bodyOperation_;
    auto* first = new QComboBox(panel);
    auto* second = new QComboBox(panel);
    first->addItems(labels);
    second->addItems(labels);
    second->setCurrentIndex(labels.size() - 1);
    layout->addRow(QStringLiteral("起始截面"), first);
    layout->addRow(QStringLiteral("终止截面"), second);
    auto* offset = new QSpinBox(panel);
    offset->setRange(0, 3);
    layout->addRow(QStringLiteral("终止截面起点偏移"), offset);
    auto* reverse = new QCheckBox(QStringLiteral("反转终止截面绕序"), panel);
    layout->addRow(reverse);
    auto* reuse = new QCheckBox(QStringLiteral("复用完全重合的已有顶点"), panel);
    reuse->setToolTip(QStringLiteral("共用面需在 Mesh 中取消 patch 分配，两侧布种需匹配。"));
    layout->addRow(reuse);
    auto* message = new QLabel(panel);
    message->setWordWrap(true);
    layout->addRow(message);
    auto* buttons = addBodyButtons(layout);

    const auto candidate = std::make_shared<QString>();
    const auto sections = std::make_shared<const std::vector<Candidate>>(std::move(candidates));
    const auto refresh = [=] {
        if (bodyOperation_ != panel) return;
        candidate->clear();
        try {
            const auto& a = sections->at(first->currentIndex());
            const auto& b = sections->at(second->currentIndex());
            if (a.draft == b.draft)
                throw std::runtime_error("请选择不同草图中的截面。");
            const auto value = loftSketch(a.section, b.section, offset->value(),
                                         reverse->isChecked(), original, reuse->isChecked());
            viewer_.drawSketch({}, {}, {}, {});
            previewSolid(viewer_, value, firstBody, hidden);
            *candidate = value;
            message->setText(QStringLiteral("橙色为将生成的放样实体。"));
        } catch (const std::exception& error) {
            restoreBodyScene();
            message->setText(QString::fromUtf8(error.what()));
        }
        buttons->button(QDialogButtonBox::Ok)->setEnabled(!candidate->isEmpty());
    };
    connect(first, qOverload<int>(&QComboBox::currentIndexChanged), panel, refresh);
    connect(second, qOverload<int>(&QComboBox::currentIndexChanged), panel, refresh);
    connect(offset, qOverload<int>(&QSpinBox::valueChanged), panel, refresh);
    connect(reverse, &QCheckBox::toggled, panel, refresh);
    connect(reuse, &QCheckBox::toggled, panel, refresh);
    connect(buttons, &QDialogButtonBox::accepted, panel, [=] {
        if (bodyOperation_ != panel || candidate->isEmpty()) return;
        if (generationText_ != original || generationPath_ != source) {
            cancelBodyOperation();
            report(QStringLiteral("几何已改变，请重新放样。"), true);
            return;
        }
        const auto result = *candidate;
        BodyFeature feature;
        feature.id = newId();
        feature.first = firstBody;
        feature.source = sections->at(first->currentIndex()).binding;
        feature.loftEnd = sections->at(second->currentIndex()).binding;
        feature.loftOffset = offset->value();
        feature.reverseLoft = reverse->isChecked();
        try {
            captureFeatureBlocks(feature, result);
        } catch (const std::exception& error) {
            report(QString::fromUtf8(error.what()), true);
            return;
        }
        const QStringList args{feature.id, feature.source.sketchId, feature.loftEnd->sketchId,
            first->currentText(), second->currentText(), QString::number(offset->value()),
            reverse->isChecked() ? "reverse" : "forward", reuse->isChecked() ? "reuseVertices" : "newVertices"};
        cancelBodyOperation(false);
        emit documentEdited(document_, 0, result);
        if (generationText_ != result) {
            restoreBodyScene();
            return;
        }
        emit operationRecorded("loft", args);
        rememberFeature(std::move(feature), false);
        report(QStringLiteral("已保存放样 Body 并关联两份草图。"));
    });
    updateTools();
    refresh();
}

std::vector<int> SketchWorkspace::hiddenBlocks(const MeshParameters& mesh) const
{
    std::set<int> hidden;
    for (const auto& feature : features_) {
        if (feature.error.isEmpty() || blockSignature(mesh, feature.first, feature.count) != feature.signature)
            continue;
        for (int i = feature.first; i < feature.first + feature.count; ++i) hidden.insert(i);
    }
    return {hidden.begin(), hidden.end()};
}

MeshParameters SketchWorkspace::visibleGeometry()
{
    visibleBlockIds_.clear();
    MeshParameters mesh;
    if (generationPath_.isEmpty()) return mesh;
    auto geometry = Serialization::readSonicFile(generationPath_.toStdString()).body;
    MeshIO::decodeParameters(geometry, mesh, true);
    const auto hidden = hiddenBlocks(mesh);
    for (int i = 0; i < static_cast<int>(mesh.blocks.size()); ++i)
        if (!std::binary_search(hidden.begin(), hidden.end(), i)) visibleBlockIds_.push_back(i);
    if (hidden.empty()) return mesh;
    for (auto i = hidden.rbegin(); i != hidden.rend(); ++i) removeBody(geometry, *i);
    MeshParameters visible;
    MeshIO::decodeParameters(geometry, visible, true);
    return visible;
}

void SketchWorkspace::refreshScene()
{
    viewer_.clearScene();
    try {
        QString error;
        {
            const QSignalBlocker quiet(&viewer_);
            viewer_.showNativeGeometry(visibleGeometry(), &error);
        }
        if (!error.isEmpty() && viewer_.vtkAvailable()) report(error, true);
    } catch (const std::exception& error) {
        report(QString::fromUtf8(error.what()), true);
    }
    if (sketchMode_ && !drafts_.empty()) frameSketch();
    else viewer_.showBodyCamera();
    updateSelection();
    draw();
}

void SketchWorkspace::restoreBodyScene() { refreshScene(); }

QFormLayout* SketchWorkspace::beginBodyOperation(const QString& title)
{
    bodyOperation_ = new QWidget(bodyPanel_->parentWidget());
    inputLayout_->addWidget(bodyOperation_);
    auto* form = new QFormLayout(bodyOperation_);
    form->setContentsMargins(0, 0, 0, 0);
    form->addRow(new QLabel(title, bodyOperation_));
    return form;
}

QDialogButtonBox* SketchWorkspace::addBodyButtons(QFormLayout* form)
{
    auto* buttons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, bodyOperation_);
    form->addRow(buttons);
    applyBodyButton_ = buttons->button(QDialogButtonBox::Ok);
    connect(buttons, &QDialogButtonBox::rejected, bodyOperation_, [this] { cancelBodyOperation(); });
    return buttons;
}

void SketchWorkspace::showPickScene(const SketchPlane& plane, const SketchModel& sketch)
{
    restoreBodyScene();
    std::vector<Vector3> points;
    std::vector<std::vector<Vector3>> edges;
    for (auto point : sketch.points) points.push_back(plane.world(point));
    for (const auto& edge : sketch.edges) {
        auto& path = edges.emplace_back();
        for (auto point : sketch.sample(edge)) path.push_back(plane.world(point));
    }
    viewer_.drawSketch(points, edges, {}, {});
    viewer_.fitGeometry();
}

void SketchWorkspace::cancelBodyOperation(bool restore)
{
    if (!bodyOperation_) return;
    viewer_.setGeometryPicking(false);
    auto* panel = bodyOperation_;
    bodyOperation_ = nullptr;
    applyBodyButton_ = nullptr;
    panel->hide();
    panel->deleteLater();
    updateTools();
    if (restore) restoreBodyScene();
}

void SketchWorkspace::startExtrusion()
{
    const int selected = profile_->currentIndex();
    if (sketchMode_ || document_ < 0 || selected < 0 || !viewer_.vtkAvailable()) return;
    const auto original = generationText_;
    const auto source = generationPath_;
    const auto profile = std::make_shared<const SketchContour>(topology_.faces.at(selected));
    const bool soleContour = topology_.faces.size() == 1;
    const auto& authored = draft();
    const auto sketch = std::make_shared<const Draft>(Draft{authored.plane, topology_.graph, authored.retainedId, authored.id});
    MeshParameters reference;
    PickGeometry targets;
    try {
        MeshIO::readParameters(source.toStdString(), reference, true);
        targets = pickGeometry(visibleGeometry(), &sketch->plane, &sketch->model);
    } catch (const std::exception& e) {
        setStatus(QString::fromUtf8(e.what()));
        return;
    }
    const auto hidden = hiddenBlocks(reference);
    const int firstBody = static_cast<int>(reference.blocks.size());

    cancelBodyOperation();
    auto* form = beginBodyOperation(QStringLiteral("拉伸"));
    auto* panel = bodyOperation_;
    auto* method = new QComboBox(panel);
    method->addItems({QStringLiteral("法向长度"), QStringLiteral("两点向量")});
    form->addRow(QStringLiteral("方式"), method);

    auto* lengthPanel = new QWidget(panel);
    auto* lengths = new QFormLayout(lengthPanel);
    lengths->setContentsMargins(0, 0, 0, 0);
    auto* length = new QLineEdit(QStringLiteral("1"), lengthPanel);
    auto* validator = new QDoubleValidator(length);
    validator->setLocale(QLocale::c());
    length->setValidator(validator);
    lengths->addRow(QStringLiteral("长度（有符号）"), length);
    form->addRow(lengthPanel);
    auto* vectorPanel = new QWidget(panel);
    auto* vectors = new QFormLayout(vectorPanel);
    vectors->setContentsMargins(0, 0, 0, 0);
    auto* start = new CoordinatesEdit(sketch->plane.origin, vectorPanel);
    auto* end = new CoordinatesEdit(sketch->plane.origin + sketch->plane.normal, vectorPanel);
    vectors->addRow(QStringLiteral("起点 P1"), start);
    vectors->addRow(QStringLiteral("终点 P2"), end);
    auto* pickTwo = new QPushButton(QStringLiteral("在主视窗拾取两点"), vectorPanel);
    vectors->addRow(pickTwo);
    form->addRow(vectorPanel);
    vectorPanel->hide();

    auto* action = new QComboBox(panel);
    action->addItems({QStringLiteral("追加实体"), QStringLiteral("替换全部拓扑与几何 patch")});
    form->addRow(QStringLiteral("写入方式"), action);
    auto* exportDict = new QCheckBox(QStringLiteral("同时导出 blockMeshDict"), panel);
    form->addRow(exportDict);
    auto* message = new QLabel(panel);
    message->setWordWrap(true);
    form->addRow(message);
    auto* buttons = addBodyButtons(form);

    struct PreviewState {
        bool picking = false;
        std::optional<Vector3> first;
        QString candidate;
    };
    const auto state = std::make_shared<PreviewState>();
    const auto refresh = [=] {
        if (bodyOperation_ != panel || state->picking) return;
        state->candidate.clear();
        try {
            const bool vectorMode = method->currentIndex() == 1;
            const auto displacement = vectorMode
                ? std::optional(end->point() - start->point()) : std::nullopt;
            const double distance = displacement ? norm(*displacement) : scalar(length->text());
            const bool replace = action->currentIndex() == 1;
            const auto candidate = extrudeSketch(sketch->model, *profile, sketch->plane,
                                                 distance, original, replace, displacement);
            viewer_.drawSketch({}, {}, {}, {});
            previewSolid(viewer_, candidate, replace ? 0 : firstBody, replace ? std::vector<int>{} : hidden);
            state->candidate = candidate;
            message->setText(QStringLiteral("橙色为待生成的实体。"));
        } catch (const std::exception& e) {
            restoreBodyScene();
            message->setText(QString::fromUtf8(e.what()));
        }
        buttons->button(QDialogButtonBox::Ok)->setEnabled(!state->candidate.isEmpty());
    };

    connect(method, qOverload<int>(&QComboBox::currentIndexChanged), panel, [=](int index) {
        lengthPanel->setVisible(index == 0);
        vectorPanel->setVisible(index == 1);
        state->picking = false;
        state->first.reset();
        viewer_.setGeometryPicking(false);
        refresh();
    });
    connect(length, &QLineEdit::textChanged, panel, refresh);
    connect(action, qOverload<int>(&QComboBox::currentIndexChanged), panel, refresh);
    start->onEdit(panel, refresh);
    end->onEdit(panel, refresh);
    connect(pickTwo, &QPushButton::clicked, panel, [=] {
        state->picking = !state->picking;
        state->first.reset();
        viewer_.setGeometryPicking(state->picking);
        if (!state->picking) {
            refresh();
            return;
        }
        showPickScene(sketch->plane, sketch->model);
        buttons->button(QDialogButtonBox::Ok)->setEnabled(false);
        message->setText(QStringLiteral("单击主视窗的起点 P1，再单击终点 P2。"));
    });
    connect(&viewer_, &VTKView::geometryPicked, panel, [=](QPointF mouse) {
        if (bodyOperation_ != panel || !state->picking) return;
        const auto vertex = pickVertex(viewer_, targets, mouse);
        if (!vertex) return;
        if (!state->first) {
            state->first = vertex;
            start->setPoint(*vertex);
            message->setText(QStringLiteral("起点已选定，请单击终点 P2。"));
            return;
        }
        end->setPoint(*vertex);
        state->picking = false;
        viewer_.setGeometryPicking(false);
        refresh();
    });
    connect(buttons, &QDialogButtonBox::accepted, panel, [=] {
        if (bodyOperation_ != panel || state->picking || state->candidate.isEmpty()) return;
        if (generationText_ != original || generationPath_ != source) {
            cancelBodyOperation();
            setStatus(QStringLiteral("几何已改变，请重新拉伸。"));
            return;
        }
        const auto candidate = state->candidate;
        const bool exportRequested = exportDict->isChecked();
        const bool replace = action->currentIndex() == 1;
        BodyFeature feature;
        try {
            feature.id = newId();
            feature.source = bindProfile(sketch->id, sketch->model, *profile, soleContour);
            feature.first = replace ? 0 : firstBody;
            if (method->currentIndex() == 1) {
                feature.displacement = end->point() - start->point();
                feature.amount = norm(*feature.displacement);
            } else {
                feature.amount = scalar(length->text());
            }
            captureFeatureBlocks(feature, candidate);
        } catch (const std::exception& error) {
            report(QString::fromUtf8(error.what()), true);
            return;
        }
        QStringList args{feature.id, feature.source.sketchId, QString::number(selected + 1),
            replace ? QStringLiteral("replace") : QStringLiteral("append"),
            feature.displacement ? QStringLiteral("vector") : QStringLiteral("normal"),
            feature.displacement ? pointCoordinates(*feature.displacement) : length->text()};
        cancelBodyOperation(false);
        emit documentEdited(document_, 0, candidate);
        if (generationText_ != candidate) {
            restoreBodyScene();
            return;
        }
        emit operationRecorded("extrude", args);
        rememberFeature(std::move(feature), replace);
        report(QStringLiteral("已保存拉伸实体并关联原始草图。"));
        if (exportRequested) {
            try { exportBodyDictionary(candidate); }
            catch (const std::exception& e) { setStatus(QString::fromUtf8(e.what())); }
        }
    });
    updateTools();
    refresh();
}

void SketchWorkspace::createRevolution()
{
    const int selected = profile_->currentIndex();
    if (sketchMode_ || document_ < 0 || selected < 0 || !viewer_.vtkAvailable()) return;
    const auto original = generationText_;
    const auto source = generationPath_;
    const auto profile = topology_.faces.at(selected);
    const bool soleContour = topology_.faces.size() == 1;
    const auto& authored = draft();
    const Draft sketch{authored.plane, topology_.graph, authored.retainedId, authored.id};
    MeshParameters reference;
    std::shared_ptr<const PickGeometry> targets;
    try {
        MeshIO::readParameters(source.toStdString(), reference, true);
        targets = std::make_shared<const PickGeometry>(pickGeometry(visibleGeometry(), &sketch.plane, &sketch.model));
    } catch (const std::exception& e) {
        report(QString::fromUtf8(e.what()), true);
        return;
    }
    const auto hidden = hiddenBlocks(reference);
    const int firstBody = static_cast<int>(reference.blocks.size());
    cancelBodyOperation();
    auto* layout = beginBodyOperation(QStringLiteral("旋转"));
    auto* panel = bodyOperation_;
    auto* value = new QLineEdit(QStringLiteral("90"), panel);
    layout->addRow(QStringLiteral("角度 (°，右手法则)"), value);
    auto* axisStart = new CoordinatesEdit({0, 0, 0}, panel);
    auto* axisEnd = new CoordinatesEdit({0, 1, 0}, panel);
    layout->addRow(QStringLiteral("轴起点 P1"), axisStart);
    layout->addRow(QStringLiteral("轴终点 P2"), axisEnd);
    auto* pickTwo = new QPushButton(QStringLiteral("在主视窗拾取两点"), panel);
    layout->addRow(pickTwo);
    auto* pickEdge = new QPushButton(QStringLiteral("在主视窗拾取直边"), panel);
    layout->addRow(pickEdge);
    auto* action = new QComboBox(panel);
    action->addItems({QStringLiteral("追加实体"),QStringLiteral("替换全部拓扑与几何 patch")});
    layout->addRow(QStringLiteral("写入方式"),action);
    auto* exportDict = new QCheckBox(QStringLiteral("同时导出 blockMeshDict"), panel);
    layout->addRow(exportDict);
    auto* message = new QLabel(panel);
    message->setWordWrap(true);
    layout->addRow(message);
    auto* buttons = addBodyButtons(layout);

    enum class Pick { None, First, Second, Edge };
    struct Preview {
        Pick pick = Pick::None;
        Vector3 start{};
        QString result;
    };
    const auto state = std::make_shared<Preview>();
    const auto section = std::make_shared<const Draft>(std::move(sketch));
    const auto contour = std::make_shared<const SketchContour>(std::move(profile));
    const auto refresh = [=] {
        if (bodyOperation_ != panel || state->pick != Pick::None) return;
        state->result.clear();
        try {
            const double amount = scalar(value->text());
            const bool replace = action->currentIndex() == 1;
            const auto candidate = revolveSketch(section->model, *contour, section->plane,
                axisStart->point(), axisEnd->point(), amount, original, replace);
            viewer_.drawSketch({}, {}, {}, {});
            previewSolid(viewer_, candidate, replace ? 0 : firstBody, replace ? std::vector<int>{} : hidden);
            state->result = candidate;
            message->setText(QStringLiteral("橙色为将生成的实体。"));
        } catch (const std::exception& e) {
            showPickScene(section->plane, section->model);
            message->setText(QString::fromUtf8(e.what()));
        }
        buttons->button(QDialogButtonBox::Ok)->setEnabled(!state->result.isEmpty());
    };
    const auto beginPick = [=](Pick requested) {
        if (state->pick != Pick::None) {
            state->pick = Pick::None;
            viewer_.setGeometryPicking(false);
            refresh();
            return;
        }
        if ((requested == Pick::Edge && targets->edges.empty())
            || (requested != Pick::Edge && targets->vertices.size() < 2)) {
            message->setText(QStringLiteral("当前几何没有足够的可拾取顶点或直边。"));
            return;
        }
        state->pick = requested;
        viewer_.setGeometryPicking(true);
        buttons->button(QDialogButtonBox::Ok)->setEnabled(false);
        showPickScene(section->plane, section->model);
        message->setText(requested == Pick::Edge
            ? QStringLiteral("单击一条直边。再次点击拾取按钮可取消。")
            : QStringLiteral("单击起点 P1。再次点击拾取按钮可取消。"));
    };
    connect(pickTwo, &QPushButton::clicked, panel, [=] { beginPick(Pick::First); });
    connect(pickEdge, &QPushButton::clicked, panel, [=] { beginPick(Pick::Edge); });
    connect(&viewer_, &VTKView::geometryPicked, panel, [=](QPointF mouse) {
        if (bodyOperation_ != panel || state->pick == Pick::None) return;
        std::array<Vector3, 2> axis;
        if (state->pick == Pick::Edge) {
            const auto chosen = pickStraightEdge(viewer_, *targets, mouse);
            if (!chosen) return;
            axis = *chosen;
        } else {
            const auto chosen = pickVertex(viewer_, *targets, mouse);
            if (!chosen) return;
            if (state->pick == Pick::First) {
                state->start = *chosen;
                state->pick = Pick::Second;
                axisStart->setPoint(*chosen);
                message->setText(QStringLiteral("起点已选定，请单击终点 P2。"));
                return;
            }
            axis = {state->start, *chosen};
        }
        axisStart->setPoint(axis[0]);
        axisEnd->setPoint(axis[1]);
        viewer_.setGeometryPicking(false);
        state->pick = Pick::None;
        refresh();
    });

    connect(value, &QLineEdit::textChanged, panel, refresh);
    axisStart->onEdit(panel, refresh);
    axisEnd->onEdit(panel, refresh);
    connect(action, qOverload<int>(&QComboBox::currentIndexChanged), panel, refresh);
    connect(buttons, &QDialogButtonBox::accepted, panel, [=] {
        if (bodyOperation_ != panel || state->pick != Pick::None || state->result.isEmpty()) return;
        if (generationText_ != original || generationPath_ != source) {
            cancelBodyOperation();
            report(QStringLiteral("几何已改变，请重新旋转。"), true);
            return;
        }
        const auto result = state->result;
        const bool replace = action->currentIndex() == 1;
        const bool exportRequested = exportDict->isChecked();
        BodyFeature feature;
        try {
            feature.id = newId();
            feature.first = replace ? 0 : firstBody;
            feature.source = bindProfile(section->id, section->model, *contour, soleContour);
            feature.amount = scalar(value->text());
            feature.axis = std::array{axisStart->point(), axisEnd->point()};
            captureFeatureBlocks(feature, result);
        } catch (const std::exception& error) {
            report(QString::fromUtf8(error.what()), true);
            return;
        }
        QStringList args{feature.id, feature.source.sketchId,
            QString::number(selected + 1), value->text(), replace ? "replace" : "append"};
        args << pointCoordinates((*feature.axis)[0]) << pointCoordinates((*feature.axis)[1]);
        cancelBodyOperation(false);
        emit documentEdited(document_, 0, result);
        if (generationText_ != result) {
            restoreBodyScene();
            return;
        }
        emit operationRecorded("revolve", args);
        rememberFeature(std::move(feature), replace);
        report(QStringLiteral("已保存旋转实体并关联原始草图。"));
        if (exportRequested) {
            try { exportBodyDictionary(result); }
            catch (const std::exception& error) { report(QString::fromUtf8(error.what()), true); }
        }
    });
    updateTools();
    refresh();
}

void SketchWorkspace::exportBodyDictionary(const QString& generation)
{
    const auto path = QFileDialog::getSaveFileName(bodyPanel_, QStringLiteral("导出 blockMeshDict"),
        QFileInfo(generationPath_).dir().filePath(QStringLiteral("blockMeshDict")));
    if (path.isEmpty()) return;
    if (QFileInfo(path).absoluteFilePath() == QFileInfo(generationPath_).absoluteFilePath())
        throw std::runtime_error("blockMeshDict 不能覆盖已注册的 generation 文件。");
    QSaveFile file(path);
    const auto bytes = exportBlockMesh(generation).toUtf8();
    if (!file.open(QIODevice::WriteOnly) || file.write(bytes) != bytes.size() || !file.commit())
        throw std::runtime_error(file.errorString().toStdString());
    setStatus(QStringLiteral("已导出 %1").arg(path));
}

void SketchWorkspace::setStatus(const QString& text) { status_->setText(text); }

void SketchWorkspace::report(const QString& text, bool error)
{
    setStatus(text);
    emit outputMessage(text, error);
}

} // namespace SF::GUI
