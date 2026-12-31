/// @file
/// @brief 将局部平面草图和截面转换为拉伸、旋转或放样的块几何。
///
/// @par 接口约定
/// 局部平面坐标用于草图操作；生成三维截面前通过平面基变换到世界坐标。提交实体时使用生成的块与拓扑。

#pragma once

#include "methods/math/frame/SF_vector.h"
#include "core/model/SF_model.h"

#include <QPointF>
#include <QString>
#include <array>
#include <optional>
#include <vector>

namespace SF::GUI {

using Math::Vector3;

/// @brief Orthonormal XY coordinates in the authored physical plane.
struct SketchPlane {
    Vector3 origin{}, normal{0, 0, 1}, u{1, 0, 0}, v{0, 1, 0};
    static SketchPlane through(Vector3 point1, Vector3 point2);
    static SketchPlane through(Vector3 point1, Vector3 point2, Vector3 point3);
    Vector3 world(QPointF local) const;
    QPointF local(Vector3 world) const;
};

/// @brief Ordered endpoints and optional three-point arc through-point.
struct SketchEdge {
    std::size_t start, end;
    std::optional<QPointF> through;
};

/// @brief A selectable closed profile. Edges are ordered and oriented around it.
using SketchContour = std::vector<SketchEdge>;

struct SketchTopology;

class SketchModel {
public:
    std::vector<QPointF> points;
    std::vector<SketchEdge> edges;

    std::size_t addPoint(QPointF point);
    void addEdge(QPointF start, QPointF end, std::optional<QPointF> through);
    void trim(std::size_t edge, double parameter);
    void removePoint(std::size_t vertex);
    std::vector<QPointF> sample(const SketchEdge& edge) const;
    QPointF closestPoint(const SketchEdge& edge, QPointF point) const;
    SketchTopology topology() const;
    /// @brief Reproduce contour indices and ordering from old operation logs.
    std::vector<SketchContour> legacyContours() const;
};

/// @brief Derived planar graph and bounded faces. Intersections do not edit the authored sketch.
struct SketchTopology {
    SketchModel graph;
    std::vector<SketchContour> faces;
    bool hasHoles = false;
};

/// @brief Sample the same three-point arc used by the sketch and mesh export.
std::vector<QPointF> sampleSketchArc(QPointF start, QPointF end, QPointF through);

/// @brief Return the internal quad edges of a sweepable contour, or no value for an invalid section.
std::optional<std::vector<std::array<QPointF, 2>>> hexSectionDividers(
    const SketchModel& sketch, const SketchContour& contour);

/// @brief 有序的四角放样截面及每条边可选的圆弧中点。
struct LoftSection {
    std::array<Vector3, 4> vertices;
    std::array<std::optional<Vector3>, 4> arcPoints;
};

LoftSection loftSection(const SketchModel& sketch, const SketchContour& contour,
                        const SketchPlane& plane);
QString loftSketch(const LoftSection& start, const LoftSection& end, int offset,
                   bool reverse, const QString& generation, bool reuseVertices);

/// @brief 删除一个 hex。仅导入的拓扑需要保留两道世界坐标截面。
void removeBody(Model::Parameters& generation, std::size_t block,
                const std::optional<std::array<std::string, 2>>& sectionIds = std::nullopt);
/// @brief 从已保留的平面截面恢复可编辑草图。
std::pair<SketchPlane, SketchModel> recoverSection(const Model::Parameters& section);

/// @brief Convert a supported profile into a registered geometry document.
QString extrudeSketch(const SketchModel& sketch, const SketchContour& contour,
                      const SketchPlane& plane, double length,
                      const QString& generation, bool replace,
                      std::optional<Vector3> direction = std::nullopt);
void replaceFeatureBlocks(Model::Parameters& geometry, int first, int count,
                           const Model::Parameters& replacement);
QString revolveSketch(const SketchModel& sketch, const SketchContour& contour,
                      const SketchPlane& plane, Vector3 axisStart, Vector3 axisEnd,
                      double degrees, const QString& generation, bool replace);

} // namespace SF::GUI
