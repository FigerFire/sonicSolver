/// @file
/// @brief 管理平面草图编辑及提交几何实体的交互。
///
/// @par 接口约定
/// 编辑页面读取当前项目文档和选择。对几何定义的修改需经项目编辑入口提交；视口选择和高亮本身不改变求解网格。

#pragma once

#include "SF_project.h"
#include "SF_sketchModel.h"

#include <QObject>
#include <QPointer>

class QAction;
class QComboBox;
class QDialogButtonBox;
class QFormLayout;
class QLabel;
class QPushButton;
class QStackedWidget;
class QTreeWidget;
class QTreeWidgetItem;
class QWidget;
class QVBoxLayout;
class QLineEdit;

namespace SF { struct MeshParameters; }

namespace SF::GUI {

class VTKView;
class CoordinatesEdit;

/// @brief Geometry-only tools. The draft lives in local plane coordinates until Body commits it.
class SketchWorkspace final : public QObject {
    Q_OBJECT
public:
    SketchWorkspace(VTKView& viewer, QObject* parent);
    QWidget* createToolbar(QWidget* parent);
    QWidget* createSidebar(QWidget* parent, QWidget* dictionary);
    void setDocuments(const QVector<ConfigDocument>& documents);
    void resetCase();
    bool sketchMode() const { return sketchMode_; }
    void draw();
    void refreshScene();
    void cancelBodyOperation(bool restore = true);

signals:
    void operationRecorded(const QString& command, const QStringList& arguments);
    void documentEdited(int document, int entry, const QString& value);
    void modeChanged();
    void outputMessage(const QString& message, bool error);

private:
    bool eventFilter(QObject* target, QEvent* event) override;
    enum Tool { Point, Line, Arc, Trim, Plane };
    void setSketchMode(bool sketch);
    void applyPlane();
    void pickPlanePoint(CoordinatesEdit* field);
    void stopPlanePick();
    void updateSelection();
    void frameSketch();
    void enterPoint();
    void click(QPointF pixel);
    struct SnapPoint {
        QPointF point;
        bool existing = false;
    };
    struct ArcInput {
        QPointF start, end, through;
    };
    std::optional<SnapPoint> snap(QPointF pixel) const;
    bool centerArcMode() const;
    ArcInput arcInput(const SnapPoint& cursor);
    void hover(QPointF pixel);
    QString trim(QPointF pixel);
    void updateContours();
    void rebuildBodies();
    void updateDraftTree();
    void selectDraft(std::size_t index);
    void openSection(const QString& id);
    void deleteSelection(bool confirm = true);
    void updateDeleteAction();
    void undoDeletion();
    void updateUndo();
    bool saveGeneration(Model::Parameters body);
    void createLoft();
    void updateTools();
    void createRevolution();
    void startExtrusion();
    QFormLayout* beginBodyOperation(const QString& title);
    QDialogButtonBox* addBodyButtons(QFormLayout* form);
    void showPickScene(const SketchPlane& plane, const SketchModel& sketch);
    std::vector<int> hiddenBlocks(const MeshParameters& mesh) const;
    void exportBodyDictionary(const QString& generation);
    void restoreBodyScene();
    void setStatus(const QString& text);
    void report(const QString& text, bool error = false);
    void addSketchPoint(QPointF point);
    void sketchChanged();
    void loadHistory();
    void recordHistory();
    MeshParameters visibleGeometry();

    VTKView& viewer_;
    QPointer<QWidget> sidebar_;
    struct Draft {
        SketchPlane plane;
        SketchModel model;
        QString retainedId;
        QString id;
    };
    struct ProfileBinding {
        QString sketchId;
        std::vector<QPointF> anchors;
        bool soleContour = false;
    };
    struct BodyFeature {
        QString id;
        ProfileBinding source;
        std::optional<ProfileBinding> loftEnd;
        int first = 0, count = 0;
        QString signature;
        double amount = 0;
        std::optional<Vector3> displacement;
        std::optional<std::array<Vector3, 2>> axis;
        int loftOffset = 0;
        bool reverseLoft = false;
        QString error;

        bool uses(const QString& id) const {
            return source.sketchId == id || (loftEnd && loftEnd->sketchId == id);
        }
    };
    ProfileBinding bindProfile(const QString& sketchId, const SketchModel& graph,
                               const SketchContour& contour, bool soleContour) const;
    void captureFeatureBlocks(BodyFeature& feature, const QString& candidate) const;
    void rememberFeature(BodyFeature feature, bool replace);
    void replayLegacyHistory(const std::vector<std::pair<QString, QStringList>>& commands,
                             const MeshParameters& geometry);
    struct Deletion {
        QString label;
        QString before, after;
        std::optional<Draft> draft;
        std::size_t index = 0;
        std::vector<BodyFeature> features;
    };
    std::optional<Deletion> lastDeletion_;
    std::vector<Draft> drafts_;
    std::vector<BodyFeature> features_;
    std::vector<int> visibleBlockIds_;
    Model::Parameters sections_ = Model::Parameters::array();
    std::size_t currentDraft_ = 0;
    Draft& draft() { return drafts_.at(currentDraft_); }
    const Draft& draft() const { return drafts_.at(currentDraft_); }
    std::vector<QPointF> pending_;
    double arcSweep_ = 0.0;
    SketchTopology topology_;
    QString topologyError_;
    Tool tool_ = Point;
    bool sketchMode_ = false;
    int document_ = -1;
    QString generationPath_, generationText_;

    std::array<QAction*, 4> cameraTools_{};
    QAction* mode_ = nullptr;
    std::array<QAction*, 4> tools_{};
    QAction* newSketch_ = nullptr;
    QAction* definePlane_ = nullptr;
    QAction* clearSketch_ = nullptr;
    QAction* references_ = nullptr;
    QAction* extrude_ = nullptr;
    QAction* revolve_ = nullptr;
    QAction* loft_ = nullptr;
    QTreeWidget* tree_ = nullptr;
    QTreeWidgetItem* bodies_ = nullptr;
    QTreeWidgetItem* sketchItems_ = nullptr;
    QStackedWidget* sidebarUpper_ = nullptr;
    QWidget* planePage_ = nullptr;
    QWidget* planePanel_ = nullptr;
    QWidget* bodyPanel_ = nullptr;
    QWidget* dictionary_ = nullptr;
    CoordinatesEdit* point1_ = nullptr;
    CoordinatesEdit* point2_ = nullptr;
    CoordinatesEdit* point3_ = nullptr;
    QWidget* point3Row_ = nullptr;
    QComboBox* planeMethod_ = nullptr;
    QPointer<CoordinatesEdit> planePickField_;
    std::array<QLineEdit*, 2> sketchCoordinates_{};
    QWidget* sketchPointRow_ = nullptr;
    QWidget* arcPanel_ = nullptr;
    QComboBox* arcMethod_ = nullptr;
    QVBoxLayout* inputLayout_ = nullptr;
    QWidget* bodyOperation_ = nullptr;
    QLabel* formula_ = nullptr;
    QLabel* planeTitle_ = nullptr;
    QLabel* status_ = nullptr;
    QPushButton* applyPlaneButton_ = nullptr;
    QPushButton* addPointButton_ = nullptr;
    QPushButton* applyBodyButton_ = nullptr;
    QAction* delete_ = nullptr;
    QAction* undo_ = nullptr;
    QComboBox* profile_ = nullptr;
};

} // namespace SF::GUI
