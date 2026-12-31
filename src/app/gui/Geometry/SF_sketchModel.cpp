/// @file
/// @brief 将局部平面草图和截面转换为拉伸、旋转或放样的块几何。

#include "SF_sketchModel.h"

#include "infrastructure/mesh/createMesh/SF_edges.h"
#include "infrastructure/mesh/createMesh/SF_blockFaces.h"
#include "infrastructure/io/mesh/SF_meshParameters.h"

#include <QPolygonF>
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <set>
#include <stdexcept>

namespace SF::GUI {
namespace {

const double pi = std::acos(-1.0);
constexpr int arcSegments = 48;

Vector3 xyz(QPointF p) { return {p.x(), p.y(), 0}; }
QPointF xy(Vector3 p) { return {p.x, p.y}; }

ArcGeometry arc(QPointF a, QPointF b, QPointF through)
{
    ArcGeometry value;
    arcGeometry(xyz(a), xyz(b), xyz(through), value.center, value.radius,
                value.axis, value.angle, value.startDir, value.bitangent);
    return value;
}

QPointF at(const ArcGeometry& a, double t)
{
    return xy(arcPoint(a.center, a.radius, a.startDir, a.bitangent, t * a.angle));
}

double distance(QPointF a, QPointF b) { return std::hypot(a.x() - b.x(), a.y() - b.y()); }
double cross2(QPointF a, QPointF b) { return a.x()*b.y() - a.y()*b.x(); }

Vector3 unit(Vector3 value)
{
    const auto size = norm(value);
    if (!(size > 0.0) || !std::isfinite(size))
        throw std::runtime_error("两个定义点必须不同，且坐标必须有限。");
    return value / size;
}

bool intersects(QPointF a, QPointF b, QPointF c, QPointF d, double tolerance)
{
    const auto side = [tolerance](QPointF x, QPointF y, QPointF z) {
        const double signedArea = cross2(y - x, z - x);
        const double areaTolerance = tolerance * distance(x, y);
        return signedArea > areaTolerance ? 1 : signedArea < -areaTolerance ? -1 : 0;
    };
    const auto on = [tolerance](QPointF p, QPointF x, QPointF y) {
        return p.x() >= std::min(x.x(), y.x()) - tolerance
            && p.x() <= std::max(x.x(), y.x()) + tolerance
            && p.y() >= std::min(x.y(), y.y()) - tolerance
            && p.y() <= std::max(x.y(), y.y()) + tolerance;
    };
    const int s1 = side(a, b, c), s2 = side(a, b, d), s3 = side(c, d, a), s4 = side(c, d, b);
    return (s1*s2 < 0 && s3*s4 < 0) || (!s1 && on(c, a, b)) || (!s2 && on(d, a, b))
        || (!s3 && on(a, c, d)) || (!s4 && on(b, c, d));
}

std::vector<QPointF> lineCircle(QPointF a, QPointF b, const ArcGeometry& circle)
{
    const auto d = xyz(b-a);
    const auto r = xyz(a)-circle.center;
    const double dd = dot(d,d);
    const double t = -dot(r,d)/dd;
    const auto closest = r+d*t;
    const double delta = circle.radius*circle.radius - dot(closest,closest);
    if (delta < 0) return {};
    const double dt = std::sqrt(delta/dd);
    return {a+(b-a)*(t-dt), a+(b-a)*(t+dt)};
}

std::vector<QPointF> intersections(QPointF a, QPointF b, const std::optional<ArcGeometry>& first,
                                    QPointF c, QPointF d, const std::optional<ArcGeometry>& second)
{
    if (!first && second) return lineCircle(a,b,*second);
    if (first && !second) return lineCircle(c,d,*first);
    if (!first && !second) {
        const double determinant = cross2(b-a,d-c);
        if (std::abs(determinant) <= 1e-14*distance(a,b)*distance(c,d)) return {};
        return {a+(b-a)*(cross2(c-a,d-c)/determinant)};
    }
    const auto centers = second->center-first->center;
    const double length = norm(centers);
    if (length == 0 || length > first->radius+second->radius
        || length < std::abs(first->radius-second->radius)) return {};
    const auto direction = centers/length;
    const double t = (length*length + first->radius*first->radius
                     - second->radius*second->radius)/(2*length);
    const double h = std::sqrt(std::max(0.0,first->radius*first->radius - t*t));
    const auto base = first->center+direction*t;
    const auto offset = Vector3{-direction.y,direction.x,0}*h;
    return {xy(base+offset),xy(base-offset)};
}

double parameterAt(QPointF point, QPointF a, QPointF b, const std::optional<ArcGeometry>& circle)
{
    if (circle) {
        const auto radial = xyz(point)-circle->center;
        double angle = std::atan2(dot(radial,circle->bitangent),dot(radial,circle->startDir));
        if (angle < 0) angle += 2*pi;
        return angle/circle->angle;
    }
    const auto chord = xyz(b-a);
    return dot(xyz(point-a),chord)/dot(chord,chord);
}

bool containsPoint(QPointF point, QPointF a, QPointF b,
                   const std::optional<ArcGeometry>& circle, double tolerance)
{
    if (distance(point,a)<=tolerance || distance(point,b)<=tolerance) return true;
    const auto t = parameterAt(point,a,b,circle);
    if (t < 0 || t > 1) return false;
    return distance(point,circle ? at(*circle,t) : a+(b-a)*t) <= tolerance;
}

struct Profile {
    std::vector<QPointF> points;
    std::vector<std::array<int, 4>> quads;
    std::map<std::pair<int, int>, QPointF> arcs;
};

std::pair<int, int> edgeKey(int a, int b) { return std::minmax(a, b); }

Profile splitThreeSides(const SketchModel& sketch, const SketchContour& loop,
                        const QPolygonF& outline, double orientation, double scale)
{
    const double tolerance = 1e-8 * scale;
    std::array<QPointF, 3> corners;
    std::array<std::optional<ArcGeometry>, 3> curves;
    for (int i = 0; i < 3; ++i) {
        const auto& edge = loop[i];
        corners[i] = sketch.points[edge.start];
        if (edge.through) curves[i] = arc(corners[i], sketch.points[edge.end], *edge.through);
    }
    const auto& [a, b, c] = corners;
    if (orientation * cross2(b-a, c-a) <= tolerance * scale)
        throw std::runtime_error("三边分块需要三个不同方向的凸角。");
    const auto dot2 = QPointF::dotProduct;
    const bool straight = std::none_of(curves.begin(), curves.end(), [](const auto& edge) { return edge.has_value(); });
    const bool acute = dot2(b-a, c-a) > tolerance * scale && dot2(a-b, c-b) > tolerance * scale
                    && dot2(a-c, b-c) > tolerance * scale;
    QPointF center;
    if (straight && acute) {
        const auto side = c-b;
        const QPointF altitude(-side.y(), side.x());
        center = a + altitude * (dot2(b-a, c-a) / dot2(altitude, c-a));
    } else {
        // The chord triangle's incenter is interior even when its orthocenter is outside.
        const double wa = distance(b,c), wb = distance(a,c), wc = distance(a,b);
        center = a + ((b-a)*wb + (c-a)*wc) / (wa+wb+wc);
    }
    if (!outline.containsPoint(center, Qt::OddEvenFill))
        throw std::runtime_error("三边轮廓的分块中心位于边界外。");

    Profile result;
    result.points.assign(corners.begin(), corners.end());
    for (int i = 0; i < 3; ++i) {
        const int next = (i+1)%3;
        const auto start = corners[i], end = corners[next];
        const auto& curve = curves[i];
        if (curve && distance(center, xy(curve->center)) <= tolerance)
            throw std::runtime_error("分块中心与边界圆心重合，无法确定垂足。");
        const double t = parameterAt(center, start, end, curve);
        if (!(t > 0 && t < 1))
            throw std::runtime_error("三边轮廓无法在边内取得三个非退化垂足。");
        const auto foot = curve ? at(*curve, t) : start+(end-start)*t;
        if (distance(foot,start) <= tolerance || distance(foot,end) <= tolerance
            || distance(foot,center) <= tolerance)
            throw std::runtime_error("三边轮廓无法在边内取得三个非退化垂足。");
        for (int j = 0; j < 3; ++j) {
            const auto s = corners[j], e = corners[(j+1)%3];
            for (auto hit : intersections(center, foot, std::nullopt, s, e, curves[j])) {
                if (containsPoint(hit, center, foot, std::nullopt, tolerance) &&
                    containsPoint(hit, s, e, curves[j], tolerance) &&
                    (i != j || distance(hit, foot) > tolerance))
                    throw std::runtime_error("三边分块的垂线穿过轮廓边界。");
            }
        }
        result.points.push_back(foot);
        if (curve) {
            const auto firstMid = at(*curve, t/2), secondMid = at(*curve, (1+t)/2);
            (void)arc(start, foot, firstMid);
            (void)arc(foot, end, secondMid);
            result.arcs.emplace(edgeKey(i, i+3), firstMid);
            result.arcs.emplace(edgeKey(i+3, next), secondMid);
        }
    }
    result.points.push_back(center);
    const auto tangent = [&](int start, int end) {
        const auto& a = result.points[start];
        const auto& b = result.points[end];
        const auto curved = result.arcs.find(edgeKey(start, end));
        return curved == result.arcs.end()
            ? (b-a)/distance(a,b) : xy(arc(a,b,curved->second).bitangent);
    };
    for (int i = 0; i < 3; ++i) {
        std::array<int, 4> quad{i, i+3, 6, (i+2)%3+3};
        if (orientation < 0) std::swap(quad[1], quad[3]);
        for (int j = 0; j < 4; ++j) {
            const int cornerId = quad[j], outId = quad[(j+1)%4], inId = quad[(j+3)%4];
            const auto corner = result.points[cornerId];
            const auto out = result.points[outId]-corner, in = result.points[inId]-corner;
            if (cross2(out, in) <= tolerance * scale)
                throw std::runtime_error("三边轮廓分出退化或凹的四边形。");
            if (cross2(tangent(cornerId, outId), tangent(cornerId, inId)) <= 1e-8)
                throw std::runtime_error("三边分块的圆弧切向在角点处导致退化或翻转。");
        }
        result.quads.push_back(quad);
    }
    return result;
}

Profile profile(const SketchModel& sketch, const SketchContour& loop)
{
    QPolygonF outline;
    std::vector<ArcGeometry> curves;
    for (const auto& edge : loop) {
        auto sampled = sketch.sample(edge);
        for (auto point = sampled.begin(); point != sampled.end()-1; ++point) outline.append(*point);
        if (edge.through) curves.push_back(arc(sketch.points[edge.start], sketch.points[edge.end], *edge.through));
    }

    double scale = 0.0;
    double area = 0.0;
    for (std::size_t i = 0; i < outline.size(); ++i) {
        scale = std::max(scale, distance(outline[i], outline.front()));
        area += cross2(outline[i] - outline.front(), outline[(i+1)%outline.size()] - outline.front());
    }
    const double tolerance = 1e-8 * scale;
    if (!(scale > 0.0) || std::abs(area) <= tolerance * scale)
        throw std::runtime_error("闭合草图的面积为零。");
    for (std::size_t i = 0; i < outline.size(); ++i)
        for (std::size_t j = i+2; j < outline.size(); ++j) {
            if (i == 0 && j+1 == outline.size()) continue;
            if (intersects(outline[i], outline[(i+1)%outline.size()],
                           outline[j], outline[(j+1)%outline.size()], tolerance))
                throw std::runtime_error("闭合草图的边有相交或重叠。");
        }

    if (curves.size() == loop.size()) {
        const auto& first = curves.front();
        double swept = 0;
        for (const auto& curve : curves) {
            if (norm(curve.center - first.center) > tolerance
                || std::abs(curve.radius - first.radius) > tolerance
                || dot(curve.axis, first.axis) < 0.99) {
                swept = 0;
                break;
            }
            swept += curve.angle;
        }
        if (std::abs(swept - 2*pi) < 1e-7) {
            Profile result;
            const double theta = std::atan2(first.startDir.y, first.startDir.x);
            const auto polar = [&](double angle, double fraction) {
                return xy(first.center) + QPointF(std::cos(angle), std::sin(angle)) * (first.radius * fraction);
            };
            for (int i = 0; i < 4; ++i) result.points.push_back(polar(theta + i*pi/2, 0.55));
            for (int i = 0; i < 4; ++i) result.points.push_back(polar(theta + i*pi/2, 1));
            result.quads.push_back({0, 1, 2, 3});
            for (int i = 0; i < 4; ++i) {
                const int next = (i+1)%4;
                result.quads.push_back({i, i+4, next+4, next});
                result.arcs.emplace(edgeKey(i+4, next+4), polar(theta + (i+0.5)*pi/2, 1));
            }
            return result;
        }
    }

    const double orientation = area > 0 ? 1 : -1;
    if (loop.size() == 3) return splitThreeSides(sketch, loop, outline, orientation, scale);
    if (loop.size() != 4)
        throw std::runtime_error("请选择三边或四边闭合轮廓，或由同心圆弧组成的完整圆。");
    Profile result;
    for (int i = 0; i < 4; ++i) {
        result.points.push_back(sketch.points[loop[i].start]);
        if (loop[i].through) result.arcs.emplace(edgeKey(i, (i+1)%4), *loop[i].through);
    }
    for (int i = 0; i < 4; ++i) {
        const auto a = result.points[i], b = result.points[(i+1)%4], c = result.points[(i+2)%4];
        if (orientation * cross2(b-a, c-b) <= tolerance * scale)
            throw std::runtime_error("六面体截面必须有四个不同的凸角。");
    }
    result.quads.push_back(area > 0
        ? std::array<int, 4>{0, 1, 2, 3} : std::array<int, 4>{0, 3, 2, 1});
    return result;
}

YAML::Node xyzNode(Vector3 p, double scale)
{
    YAML::Node result(YAML::NodeType::Sequence);
    for (double component : {p.x, p.y, p.z}) {
        if (!std::isfinite(component / scale))
            throw std::runtime_error("实体坐标超过可保存范围。");
        result.push_back(component / scale);
    }
    return result;
}

template<class Sweep>
QString writeBody(Profile shape, const SketchPlane& plane, const QString& generation, bool replace,
                  int segments, bool periodic, bool reverse, bool curvedSweep, Sweep sweep)
{
    auto doc = YAML::Load(generation.toStdString());
    const double scale = doc["scale"].as<double>(1.0);
    if (!(scale > 0) || !std::isfinite(scale)) throw std::runtime_error("无效的 generation.scale。");
    for (const auto* key : {"vertices", "blocks", "edges", "patches"})
        if (replace || !doc[key]) doc[key] = YAML::Node(YAML::NodeType::Sequence);

    const int count = static_cast<int>(shape.points.size());
    const int offset = static_cast<int>(doc["vertices"].size());
    const int layers = periodic ? segments : segments + 1;
    const auto id = [&](int layer, int vertex) { return offset + (layer % layers)*count + vertex; };
    const auto station = [&](int layer) { return static_cast<double>(layer)/segments; };
    std::vector<Vector3> coordinates;
    coordinates.reserve(layers*count);
    for (int layer = 0; layer < layers; ++layer) {
        for (auto p : shape.points) {
            const auto position = sweep(plane.world(p),station(layer));
            coordinates.push_back(position);
            doc["vertices"].push_back(xyzNode(position,scale));
        }
    }
    const auto vertex = [&](int layer, int point) { return coordinates.at(id(layer,point)-offset); };
    const auto addArc = [&](int a, int b, Vector3 through) {
        ArcGeometry geometry;
        arcGeometry(coordinates.at(a-offset)/scale, coordinates.at(b-offset)/scale, through/scale,
                    geometry.center, geometry.radius, geometry.axis, geometry.angle,
                    geometry.startDir, geometry.bitangent);
        YAML::Node edge;
        edge["type"] = "arc";
        edge["vertices"].push_back(a);
        edge["vertices"].push_back(b);
        edge["point"] = xyzNode(through, scale);
        doc["edges"].push_back(edge);
    };

    for (int layer = 0; layer < layers; ++layer) {
        const double t = station(layer);
        for (const auto& entry : shape.arcs)
            addArc(id(layer, entry.first.first), id(layer, entry.first.second),
                   sweep(plane.world(entry.second), t));
    }
    for (int layer = 0; layer < segments; ++layer) {
        if (curvedSweep) for (int point = 0; point < count; ++point)
            addArc(id(layer, point), id(layer+1, point),
                   sweep(plane.world(shape.points[point]), station(layer+1) - 0.5/segments));
        for (auto quad : shape.quads) {
            if (reverse) std::swap(quad[1], quad[3]);
            for (int cap : {layer,layer+1}) {
                for (int i=0;i<4;++i) {
                    const auto p = vertex(cap,quad[i]);
                    const auto x = vertex(cap,quad[(i+1)%4])-p;
                    const auto y = vertex(cap,quad[(i+3)%4])-p;
                    const auto along = vertex(layer+1,quad[i])-vertex(layer,quad[i]);
                    const double signedVolume = dot(cross(x,y),along);
                    if (!(signedVolume > 1e-12*norm(x)*norm(y)*norm(along)))
                        throw std::runtime_error("扫描生成了退化或翻转的 hex，请调整轮廓、方向或长度。");
                }
            }
            YAML::Node block;
            for (int cap : {layer, layer+1})
                for (int corner : quad) block["vertices"].push_back(id(cap, corner));
            // Initial seed counts are compatible on every new shared face.
            for (int i = 0; i < 3; ++i) {
                block["cells"].push_back(8);
                block["grading"].push_back(1.0);
            }
            doc["blocks"].push_back(block);
        }
    }
    return QString::fromStdString(YAML::Dump(doc)) + '\n';
}

} // namespace

SketchPlane SketchPlane::through(Vector3 point1, Vector3 point2)
{
    SketchPlane plane;
    plane.origin = point1;
    plane.normal = unit(point2 - point1);
    const Vector3 reference = std::abs(plane.normal.x) < 0.9 ? Vector3{1,0,0} : Vector3{0,1,0};
    plane.u = unit(reference - plane.normal * dot(reference, plane.normal));
    plane.v = cross(plane.normal, plane.u);
    return plane;
}

SketchPlane SketchPlane::through(Vector3 point1, Vector3 point2, Vector3 point3)
{
    const auto u = unit(point2 - point1);
    const auto crossDirection = cross(u, unit(point3 - point1));
    if (norm(crossDirection) <= 1e-10)
        throw std::runtime_error("三个平面点必须不共线。");
    const auto normal = unit(crossDirection);
    return {point1, normal, u, cross(normal, u)};
}

Vector3 SketchPlane::world(QPointF p) const { return origin + u*p.x() + v*p.y(); }
QPointF SketchPlane::local(Vector3 p) const { return {dot(p-origin, u), dot(p-origin, v)}; }

std::size_t SketchModel::addPoint(QPointF point)
{
    if (!std::isfinite(point.x()) || !std::isfinite(point.y()))
        throw std::runtime_error("草图坐标必须有限。");
    const auto found = std::find(points.begin(), points.end(), point);
    if (found != points.end()) return static_cast<std::size_t>(found - points.begin());
    points.push_back(point);
    return points.size()-1;
}

void SketchModel::addEdge(QPointF a, QPointF b, std::optional<QPointF> through)
{
    if (a == b) throw std::runtime_error("边的两个端点必须不同。");
    if (through) (void)arc(a, b, *through);
    edges.push_back({addPoint(a), addPoint(b), through});
}

std::vector<QPointF> SketchModel::sample(const SketchEdge& edge) const
{
    const auto a = points.at(edge.start), b = points.at(edge.end);
    if (!edge.through) return {a, b};
    return sampleSketchArc(a, b, *edge.through);
}

std::vector<QPointF> sampleSketchArc(QPointF start, QPointF end, QPointF through)
{
    const auto circle = arc(start, end, through);
    std::vector<QPointF> result{start};
    result.reserve(arcSegments + 1);
    for (int i = 1; i < arcSegments; ++i) result.push_back(at(circle, double(i)/arcSegments));
    result.push_back(end);
    return result;
}

void SketchModel::trim(std::size_t index, double parameter)
{
    const auto edge = edges.at(index);
    const auto a = points[edge.start], b = points[edge.end];
    const double tolerance = 1e-8 * distance(a,b);
    const auto circle = edge.through ? std::optional<ArcGeometry>(arc(a,b,*edge.through)) : std::nullopt;
    const auto position = [&](double t) { return circle ? at(*circle,t) : a+(b-a)*t; };
    double lower = 0, upper = 1;
    QPointF lowerPoint = a, upperPoint = b;
    const auto consider = [&](QPointF p) {
        if (distance(p,a) <= tolerance || distance(p,b) <= tolerance) return;
        const auto t = parameterAt(p,a,b,circle);
        if (t <= 0 || t >= 1 || distance(position(t),p) > tolerance) return;
        if (t <= parameter && t > lower) { lower=t; lowerPoint=p; }
        if (t > parameter && t < upper) { upper=t; upperPoint=p; }
    };
    for (auto point : points) consider(point);
    for (std::size_t i=0;i<edges.size();++i) {
        if (i == index) continue;
        const auto& other = edges[i];
        const auto c = points[other.start], d = points[other.end];
        const auto otherCircle = other.through
            ? std::optional<ArcGeometry>(arc(c,d,*other.through)) : std::nullopt;
        for (auto p : intersections(a,b,circle,c,d,otherCircle)) {
            if (containsPoint(p,c,d,otherCircle,1e-8*distance(c,d))) consider(p);
        }
    }
    const auto endpoint = [&](QPointF p) {
        for (std::size_t i=0;i<points.size();++i)
            if (distance(points[i],p) <= tolerance) return i;
        return addPoint(p);
    };
    const auto lowerId = endpoint(lowerPoint);
    const auto upperId = endpoint(upperPoint);
    edges.erase(edges.begin()+static_cast<std::ptrdiff_t>(index));
    if (lower > 0) edges.push_back({edge.start, lowerId, circle ? std::optional<QPointF>(position(lower/2)) : std::nullopt});
    if (upper < 1) edges.push_back({upperId, edge.end, circle ? std::optional<QPointF>(position((upper+1)/2)) : std::nullopt});
}

void SketchModel::removePoint(std::size_t vertex)
{
    (void)points.at(vertex);
    edges.erase(std::remove_if(edges.begin(), edges.end(), [vertex](const auto& edge) {
        return edge.start == vertex || edge.end == vertex;
    }), edges.end());
    for (auto& edge : edges) {
        if (edge.start > vertex) --edge.start;
        if (edge.end > vertex) --edge.end;
    }
    points.erase(points.begin() + static_cast<std::ptrdiff_t>(vertex));
}

QPointF SketchModel::closestPoint(const SketchEdge& edge, QPointF point) const
{
    const auto a = points[edge.start], b = points[edge.end];
    if (!edge.through)
        return a + (b-a)*std::clamp(parameterAt(point, a, b, std::nullopt), 0.0, 1.0);
    const auto curve = arc(a, b, *edge.through);
    const auto t = parameterAt(point, a, b, curve);
    if (t <= 1) return at(curve, t);
    return distance(point, a) <= distance(point, b) ? a : b;
}

SketchTopology SketchModel::topology() const
{
    SketchTopology result;
    if (edges.empty()) return result;
    auto& graph = result.graph;
    graph.points = points;

    struct Curve {
        std::optional<ArcGeometry> circle;
        std::vector<std::pair<double, std::size_t>> cuts;
        QRectF bounds;
    };
    std::vector<Curve> curves;
    curves.reserve(edges.size());
    double scale = 0;
    for (const auto& edge : edges) {
        const auto a = points[edge.start], b = points[edge.end];
        const auto circle = edge.through ? std::optional(arc(a, b, *edge.through)) : std::nullopt;
        const auto bounds = circle
            ? QRectF(circle->center.x-circle->radius, circle->center.y-circle->radius,
                     2*circle->radius, 2*circle->radius)
            : QRectF(a, b).normalized();
        curves.push_back({circle, {{0.0, edge.start}, {1.0, edge.end}}, bounds});
        scale = std::max(scale, circle ? circle->radius*circle->angle : distance(a, b));
    }
    const double tolerance = 1e-10*scale;
    const auto onEdge = [&](std::size_t id, QPointF point) {
        const auto& edge = edges[id];
        return containsPoint(point, points[edge.start], points[edge.end], curves[id].circle, tolerance);
    };
    const auto cut = [&](std::size_t id, std::size_t vertex) {
        const auto& edge = edges[id];
        if (vertex == edge.start || vertex == edge.end) return;
        const auto a = points[edge.start], b = points[edge.end];
        const auto point = graph.points[vertex];
        const double t = parameterAt(point, a, b, curves[id].circle);
        if (t > 0 && t < 1 && distance(a, point) > tolerance && distance(b, point) > tolerance)
            curves[id].cuts.emplace_back(t, vertex);
    };

    // Node T-junctions and crossings before walking the half-edges. Endpoint cuts also expose
    // partial collinear/co-circular overlaps so each coincident atomic edge can be stored once.
    for (std::size_t i = 0; i < edges.size(); ++i) {
        const auto& a = edges[i];
        for (std::size_t j = i+1; j < edges.size(); ++j) {
            const auto& b = edges[j];
            const auto& first = curves[i].bounds;
            const auto& second = curves[j].bounds;
            if (first.right()+tolerance < second.left() || second.right()+tolerance < first.left()
                || first.bottom()+tolerance < second.top() || second.bottom()+tolerance < first.top()) continue;
            for (auto v : {a.start, a.end}) if (onEdge(j, points[v])) cut(j, v);
            for (auto v : {b.start, b.end}) if (onEdge(i, points[v])) cut(i, v);
            const auto hits = intersections(points[a.start], points[a.end], curves[i].circle,
                                            points[b.start], points[b.end], curves[j].circle);
            for (const auto hit : hits) {
                if (!onEdge(i, hit) || !onEdge(j, hit)) continue;
                const auto existing = std::find_if(graph.points.begin(), graph.points.end(),
                    [&](QPointF point) { return distance(point, hit) <= tolerance; });
                const auto vertex = existing == graph.points.end() ? graph.addPoint(hit)
                    : static_cast<std::size_t>(existing - graph.points.begin());
                cut(i, vertex);
                cut(j, vertex);
            }
        }
    }

    std::map<std::pair<std::size_t, std::size_t>, std::vector<std::optional<QPointF>>> fragments;
    for (std::size_t i = 0; i < curves.size(); ++i) {
        const auto& circle = curves[i].circle;
        auto& cuts = curves[i].cuts;
        std::sort(cuts.begin(), cuts.end());
        cuts.erase(std::unique(cuts.begin(), cuts.end(), [](const auto& a, const auto& b) {
            return a.second == b.second;
        }), cuts.end());
        for (std::size_t j = 1; j < cuts.size(); ++j) {
            const auto [low, start] = cuts[j-1];
            const auto [high, end] = cuts[j];
            if (start == end || high <= low) continue;
            const auto through = circle && cuts.size() > 2
                ? std::optional(at(*circle, (low+high)/2)) : edges[i].through;
            const auto middle = circle ? std::optional(at(*circle, (low+high)/2)) : std::nullopt;
            auto& equivalents = fragments[std::minmax(start, end)];
            if (std::any_of(equivalents.begin(), equivalents.end(), [&](const auto& other) {
                return bool(other) == bool(middle) && (!middle || distance(*other, *middle) <= tolerance);
            })) continue;
            equivalents.push_back(middle);
            graph.edges.push_back({start, end, through});
        }
    }

    const auto halfEdge = [&](int id) {
        auto edge = graph.edges[id/2];
        if (id%2) std::swap(edge.start, edge.end);
        return edge;
    };
    std::vector<std::vector<int>> outgoing(graph.points.size());
    const int halfCount = 2*static_cast<int>(graph.edges.size());
    for (int id = 0; id < halfCount; ++id) outgoing[halfEdge(id).start].push_back(id);
    std::vector<int> discovered(graph.points.size(), -1), low(graph.points.size());
    std::vector<bool> bridge(graph.edges.size());
    int clock = 0;
    std::function<void(std::size_t, int)> findBridges = [&](std::size_t vertex, int parentEdge) {
        low[vertex] = discovered[vertex] = clock++;
        for (const int id : outgoing[vertex]) {
            if (id/2 == parentEdge) continue;
            const auto next = halfEdge(id).end;
            if (discovered[next] < 0) {
                findBridges(next, id/2);
                low[vertex] = std::min(low[vertex], low[next]);
                bridge[id/2] = low[next] > discovered[vertex];
            } else low[vertex] = std::min(low[vertex], discovered[next]);
        }
    };
    for (std::size_t vertex = 0; vertex < outgoing.size(); ++vertex)
        if (discovered[vertex] < 0) findBridges(vertex, -1);

    std::vector<std::pair<double, double>> anglesAndCurvature(halfCount);
    for (int id = 0; id < halfCount; ++id) {
        if (bridge[id/2]) continue;
        const auto edge = halfEdge(id);
        auto tangent = graph.points[edge.end]-graph.points[edge.start];
        double bend = 0.0, curvature = 0.0;
        if (edge.through) {
            const auto circle = arc(graph.points[edge.start], graph.points[edge.end], *edge.through);
            tangent = xy(circle.bitangent);
            // Compare one-sided chords at the same local arclength to resolve tangent branches.
            curvature = circle.axis.z/circle.radius;
            bend = std::copysign(std::min(circle.angle/4, tolerance*std::abs(curvature)/2), curvature);
        }
        const double angle = std::atan2(tangent.y(), tangent.x()) + bend;
        anglesAndCurvature[id] = {angle < 0 ? angle+2*pi : angle, curvature};
    }
    std::vector<int> next(halfCount, -1);
    for (auto& fan : outgoing) {
        fan.erase(std::remove_if(fan.begin(), fan.end(), [&](int id) { return bridge[id/2]; }), fan.end());
        std::sort(fan.begin(), fan.end(), [&](int a, int b) {
            return std::pair{anglesAndCurvature[a], a} < std::pair{anglesAndCurvature[b], b};
        });
        for (std::size_t i = 0; i < fan.size(); ++i)
            next[fan[i]^1] = fan[(i+fan.size()-1)%fan.size()];
    }

    std::vector<bool> visited(halfCount);
    std::vector<SketchContour> bounded;
    std::vector<QPolygonF> outlines;
    for (int start = 0; start < halfCount; ++start) {
        if (visited[start] || next[start] < 0) continue;
        SketchContour loop;
        QPolygonF outline;
        auto id = start;
        do {
            visited[id] = true;
            const auto edge = halfEdge(id);
            loop.push_back(edge);
            const auto path = graph.sample(edge);
            for (auto p = path.begin(); p != path.end()-1; ++p) outline.append(*p);
            id = next[id];
        } while (!visited[id]);
        const auto origin = outline.front();
        double twiceArea = 0.0;
        for (int i = 0; i < outline.size(); ++i)
            twiceArea += cross2(outline[i]-origin, outline[(i+1)%outline.size()]-origin);
        if (id != start || twiceArea <= tolerance*tolerance) continue;
        std::set<std::size_t> vertices;
        for (const auto& edge : loop) vertices.insert(edge.start);
        if (vertices.size() != loop.size()) {
            result.hasHoles = true;
            continue;
        }
        bounded.push_back(std::move(loop));
        outlines.push_back(std::move(outline));
    }

    // Holes have an inner boundary chain. A single-loop sweep cannot represent that face.
    for (std::size_t i = 0; i < bounded.size(); ++i) {
        bool hole = false;
        for (std::size_t j = 0; j < bounded.size() && !hole; ++j) {
            if (i == j || !outlines[i].boundingRect().contains(outlines[j].boundingRect())) continue;
            hole = std::all_of(outlines[j].begin(), outlines[j].end(), [&](QPointF p) {
                return outlines[i].containsPoint(p, Qt::OddEvenFill);
            });
        }
        result.hasHoles |= hole;
        if (!hole) result.faces.push_back(std::move(bounded[i]));
    }
    return result;
}

std::vector<SketchContour> SketchModel::legacyContours() const
{
    std::vector<std::vector<std::size_t>> incident(points.size());
    for (std::size_t i = 0; i < edges.size(); ++i) {
        incident[edges[i].start].push_back(i);
        incident[edges[i].end].push_back(i);
    }
    std::vector<bool> visited(edges.size());
    std::vector<SketchContour> result;
    for (std::size_t i = 0; i < edges.size(); ++i) {
        if (visited[i]) continue;
        std::vector<std::size_t> component{i};
        visited[i] = true;
        bool closed = true;
        for (std::size_t j = 0; j < component.size(); ++j) {
            const auto edge = edges[component[j]];
            for (auto endpoint : {edge.start, edge.end}) {
                closed &= incident[endpoint].size() == 2;
                for (auto next : incident[endpoint]) if (!visited[next]) {
                    visited[next] = true;
                    component.push_back(next);
                }
            }
        }
        if (!closed) continue;

        SketchContour loop;
        auto next = i;
        const auto first = edges[i].start;
        auto point = first;
        do {
            auto edge = edges[next];
            if (edge.start != point) std::swap(edge.start, edge.end);
            loop.push_back(edge);
            point = edge.end;
            const auto& neighbours = incident[point];
            next = neighbours.front() == next ? neighbours.back() : neighbours.front();
        } while (point != first && loop.size() < component.size());
        if (point == first && loop.size() == component.size()) result.push_back(std::move(loop));
    }
    return result;
}

std::optional<std::vector<std::array<QPointF, 2>>> hexSectionDividers(
    const SketchModel& sketch, const SketchContour& contour)
{
    try {
        const auto shape = profile(sketch, contour);
        std::set<std::pair<int, int>> seen;
        std::vector<std::array<QPointF, 2>> dividers;
        for (const auto& quad : shape.quads)
            for (int i = 0; i < 4; ++i) {
                const auto edge = edgeKey(quad[i], quad[(i+1)%4]);
                if (!seen.insert(edge).second)
                    dividers.push_back({shape.points[edge.first], shape.points[edge.second]});
            }
        return dividers;
    } catch (const std::runtime_error&) {
        return std::nullopt;
    }
}

LoftSection loftSection(const SketchModel& sketch, const SketchContour& contour,
                        const SketchPlane& plane)
{
    const auto shape = profile(sketch, contour);
    if (shape.quads.size() != 1)
        throw std::runtime_error("放样需要单个四边形截面。三边轮廓和完整圆可用拉伸或旋转。");

    LoftSection section;
    const auto& quad = shape.quads.front();
    for (int i = 0; i < 4; ++i) {
        section.vertices[i] = plane.world(shape.points[quad[i]]);
        const auto edge = shape.arcs.find(edgeKey(quad[i], quad[(i+1)%4]));
        if (edge != shape.arcs.end()) section.arcPoints[i] = plane.world(edge->second);
    }
    return section;
}

QString loftSketch(const LoftSection& start, const LoftSection& end, int offset,
                   bool reverse, const QString& generation, bool reuseVertices)
{
    auto doc = YAML::Load(generation.toStdString());
    const double scale = doc["scale"].as<double>(1.0);
    if (!std::isfinite(scale) || scale <= 0)
        throw std::runtime_error("无效的 generation.scale。");
    if (!doc["edges"]) doc["edges"] = YAML::Node(YAML::NodeType::Sequence);

    const auto target = [offset, reverse](int i) {
        return (offset + 4 + (reverse ? -i : i)) % 4;
    };
    int orientation = 0;
    for (int i = 0; i < 4; ++i) {
        const auto span = end.vertices[target(i)] - start.vertices[i];
        for (bool top : {false, true}) {
            const auto corner = [&](int j) { return top ? end.vertices[target(j)] : start.vertices[j]; };
            const auto a = corner((i+1)%4) - corner(i);
            const auto b = corner((i+3)%4) - corner(i);
            const double volume = dot(cross(a,b),span);
            const double tolerance = 1e-12 * norm(a) * norm(b) * norm(span);
            if (!std::isfinite(volume) || std::abs(volume) <= tolerance
                || (orientation && orientation * volume <= 0))
                throw std::runtime_error("放样截面匹配产生退化或翻转的 hex，请调整起点偏移或反转绕序。");
            orientation = volume > 0 ? 1 : -1;
        }
    }

    const auto readPoint = [](const YAML::Node& p) {
        return Vector3{p[0].as<double>(), p[1].as<double>(), p[2].as<double>()};
    };
    const auto samePoint = [](Vector3 a, Vector3 b) {
        return a.x == b.x && a.y == b.y && a.z == b.z;
    };
    const auto oldCount = static_cast<int>(doc["vertices"].size());
    const auto vertexId = [&](Vector3 point) {
        const auto local = point / scale;
        int match = -1;
        if (reuseVertices) {
            for (int i = 0; i < oldCount; ++i) {
                if (!samePoint(readPoint(doc["vertices"][i]), local)) continue;
                if (match >= 0) throw std::runtime_error("重合位置存在多个已有顶点，无法唯一复用。");
                match = i;
            }
        }
        if (match >= 0) return match;
        const int id = static_cast<int>(doc["vertices"].size());
        doc["vertices"].push_back(xyzNode(point, scale));
        return id;
    };

    std::array<int, 4> lower, upper;
    for (int i = 0; i < 4; ++i) {
        lower[i] = vertexId(start.vertices[i]);
        upper[i] = vertexId(end.vertices[i]);
    }
    const auto addEdge = [&](int a, int b, const std::optional<Vector3>& midpoint) {
        for (const auto& edge : doc["edges"]) {
            if (edgeKey(edge["vertices"][0].as<int>(), edge["vertices"][1].as<int>()) != edgeKey(a,b))
                continue;
            if (!midpoint || !samePoint(readPoint(edge["point"]), *midpoint / scale))
                throw std::runtime_error("复用顶点的已有圆弧与放样截面不一致。");
            return;
        }
        if (!midpoint) return;
        if (a < oldCount && b < oldCount) {
            // An existing block owns the edge shape between these endpoints.
            for (const auto& block : doc["blocks"]) {
                for (const auto& face : MeshGen::hexFaces) {
                    for (int i = 0; i < 4; ++i) {
                        const auto vertices = block["vertices"];
                        if (edgeKey(vertices[face[i]].as<int>(), vertices[face[(i+1)%4]].as<int>())
                                == edgeKey(a,b))
                            throw std::runtime_error("复用顶点会把已有直边改为圆弧。");
                    }
                }
            }
        }
        YAML::Node edge;
        edge["type"] = "arc";
        edge["vertices"].push_back(a);
        edge["vertices"].push_back(b);
        edge["point"] = xyzNode(*midpoint, scale);
        doc["edges"].push_back(edge);
    };

    for (int i = 0; i < 4; ++i) {
        addEdge(lower[i], lower[(i+1)%4], start.arcPoints[i]);
        addEdge(upper[i], upper[(i+1)%4], end.arcPoints[i]);
        for (const auto& edge : doc["edges"]) {
            if (edgeKey(edge["vertices"][0].as<int>(), edge["vertices"][1].as<int>())
                == edgeKey(lower[i], upper[target(i)]))
                throw std::runtime_error("放样的直线连接与已有圆弧冲突。");
        }
    }

    MeshBlock block{};
    for (int i = 0; i < 4; ++i) {
        const int index = (orientation > 0 ? i : (4-i)%4);
        block.verts[i] = lower[index];
        block.verts[i+4] = upper[target(index)];
    }
    std::vector<MeshBlock> existing;
    for (const auto& native : doc["blocks"]) {
        MeshBlock prior{};
        for (int i = 0; i < 8; ++i) prior.verts[i] = native["vertices"][i].as<int>();
        if (std::is_permutation(std::begin(prior.verts), std::end(prior.verts), std::begin(block.verts)))
            throw std::runtime_error("放样与现有 Body 共用全部顶点。");
        existing.push_back(prior);
    }
    const auto owners = MeshGen::blockFaceOwners(existing);
    for (int side = 0; side < MeshGen::hexFaces.size(); ++side) {
        const auto it = owners.find(MeshGen::faceKey(MeshGen::blockFace(block, side)));
        if (it != owners.end() && it->second > 1)
            throw std::runtime_error("放样试图占用已经由两个 Body 共享的面。");
    }

    YAML::Node native;
    for (int id : block.verts) native["vertices"].push_back(id);
    for (int i = 0; i < 3; ++i) {
        native["cells"].push_back(8);
        native["grading"].push_back(1.0);
    }
    doc["blocks"].push_back(native);
    return QString::fromStdString(YAML::Dump(doc)) + '\n';
}

void removeBody(Model::Parameters& generation, std::size_t index,
                const std::optional<std::array<std::string, 2>>& sectionIds)
{
    using P = Model::Parameters;
    MeshParameters mesh;
    MeshIO::decodeParameters(generation, mesh);
    const auto block = mesh.blocks.at(index);
    const auto world = [&](Vector3 point) {
        const auto p = point * mesh.scale;
        return P::array({p.x, p.y, p.z});
    };
    if (sectionIds && !generation.contains("sketches")) generation["sketches"] = P::array();
    for (int cap = 0; sectionIds && cap < 2; ++cap) {
        P saved{{"id", (*sectionIds)[cap]}, {"points", P::array()}, {"arcs", P::array()}};
        for (int i = 0; i < 4; ++i) {
            const int a = block.verts[4*cap+i], b = block.verts[4*cap+(i+1)%4];
            saved["points"].push_back(world(mesh.vertices[a]));
            const auto edge = std::find_if(mesh.edges.begin(), mesh.edges.end(), [=](const MeshEdge& e) {
                return edgeKey(e.v0, e.v1) == edgeKey(a, b);
            });
            saved["arcs"].push_back(edge == mesh.edges.end() ? P() : world(edge->arcP));
        }
        generation["sketches"].push_back(std::move(saved));
    }

    auto& blocks = generation.at("blocks");
    blocks.erase(blocks.begin() + index);
    mesh.blocks.erase(mesh.blocks.begin() + index);
    const auto owners = MeshGen::blockFaceOwners(mesh.blocks);
    std::set<int> used;
    std::set<std::pair<int, int>> usedEdges;
    for (const auto& remaining : mesh.blocks) {
        used.insert(std::begin(remaining.verts), std::end(remaining.verts));
        for (const auto& axis : MeshGen::blockAxisEdges)
            for (const auto& e : axis)
                usedEdges.insert(edgeKey(remaining.verts[e[0]], remaining.verts[e[1]]));
    }

    P vertices = P::array();
    std::map<int, int> ids;
    for (int old : used) {
        ids.emplace(old, vertices.size());
        vertices.push_back(generation.at("vertices").at(old));
    }
    for (auto& remaining : blocks)
        for (auto& id : remaining.at("vertices")) id = ids.at(id.get<int>());
    generation["vertices"] = std::move(vertices);

    P edges = P::array();
    for (const auto& e : generation.value("edges", P::array())) {
        const int a = e.at("vertices").at(0), b = e.at("vertices").at(1);
        if (!usedEdges.count(edgeKey(a, b))) continue;
        auto edge = e;
        edge["vertices"] = {ids.at(a), ids.at(b)};
        edges.push_back(std::move(edge));
    }
    generation["edges"] = std::move(edges);

    P patches = P::array();
    for (const auto& p : generation.at("patches")) {
        auto patch = p;
        patch["faces"] = P::array();
        for (const auto& f : p.at("faces")) {
            const auto face = f.get<MeshGen::BlockFace>();
            const auto owner = owners.find(MeshGen::faceKey(face));
            if (owner != owners.end() && owner->second == 1)
                patch["faces"].push_back({ids.at(face[0]), ids.at(face[1]), ids.at(face[2]), ids.at(face[3])});
        }
        if (!patch["faces"].empty()) patches.push_back(std::move(patch));
    }
    generation["patches"] = std::move(patches);
}

void replaceFeatureBlocks(Model::Parameters& geometry, int first, int count,
                           const Model::Parameters& replacement)
{
    using P = Model::Parameters;
    const auto& blocks = geometry.at("blocks");
    const auto& newBlocks = replacement.at("blocks");
    std::set<int> owned, outside;
    std::set<MeshGen::BlockFace> ownedFaces;
    MeshParameters old;
    MeshIO::decodeParameters(geometry, old);
    for (int i = 0; i < static_cast<int>(old.blocks.size()); ++i) {
        const auto& block = old.blocks[i];
        const bool affected = i >= first && i < first + count;
        auto& vertices = affected ? owned : outside;
        vertices.insert(std::begin(block.verts), std::end(block.verts));
        if (affected)
            for (int side = 0; side < 6; ++side)
                ownedFaces.insert(MeshGen::faceKey(MeshGen::blockFace(block, side)));
    }
    const auto shared = std::any_of(owned.begin(), owned.end(), [&](int v) { return outside.count(v); });
    const auto& newVertices = replacement.at("vertices");
    const auto newEdges = replacement.value("edges", P::array());
    std::map<int, int> vertexMap, reverseMap;
    bool sameLayout = newBlocks.size() == static_cast<std::size_t>(count);
    for (int i = 0; sameLayout && i < count; ++i) {
        const auto& a = blocks.at(first + i).at("vertices");
        const auto& b = newBlocks.at(i).at("vertices");
        for (int j = 0; j < 8 && sameLayout; ++j) {
            const int oldId = a.at(j), newId = b.at(j);
            sameLayout = vertexMap.emplace(newId, oldId).first->second == oldId
                && reverseMap.emplace(oldId, newId).first->second == newId;
        }
    }
    if (sameLayout) {
        auto& vertices = geometry.at("vertices");
        const auto originalEdges = geometry.value("edges", P::array());
        P edges = P::array();
        P originalGroupEdges = P::array(), newGroupEdges = P::array();
        for (const auto& edge : originalEdges) {
            const auto& ids = edge.at("vertices");
            if (owned.count(ids.at(0)) && owned.count(ids.at(1))) originalGroupEdges.push_back(edge);
            else edges.push_back(edge);
        }
        for (auto edge : newEdges) {
            const auto ids = edge.at("vertices");
            edge["vertices"] = {vertexMap.at(ids.at(0)), vertexMap.at(ids.at(1))};
            newGroupEdges.push_back(std::move(edge));
        }
        if (shared && (originalGroupEdges != newGroupEdges ||
            std::any_of(vertexMap.begin(), vertexMap.end(), [&](const auto& entry) {
                return outside.count(entry.second) && vertices.at(entry.second) != newVertices.at(entry.first);
            })))
            throw std::runtime_error("修改会移动共用顶点或改变共用拓扑的弧线。");
        for (const auto& [newId, oldId] : vertexMap) vertices.at(oldId) = newVertices.at(newId);
        for (auto& edge : newGroupEdges) edges.push_back(std::move(edge));
        geometry["edges"] = std::move(edges);
        return;
    }
    if (shared) throw std::runtime_error("共用顶点的实体不能更换分块拓扑。");
    for (const auto& patch : geometry.at("patches"))
        for (const auto& face : patch.at("faces"))
            if (ownedFaces.count(MeshGen::faceKey(face.get<MeshGen::BlockFace>())))
                throw std::runtime_error("实体已分配 patch，不能自动映射新的分块拓扑。");
    for (int i = first; i < first + count; ++i) {
        const auto& block = old.blocks.at(i);
        for (int axis = 0; axis < 3; ++axis)
            if (block.cells[axis] != 8 || block.grade[axis] != 1.0)
                throw std::runtime_error("实体已有布种设置，不能自动映射新的分块拓扑。");
    }
    // Preserve the slots of unrelated blocks when updating the generated group.
    auto updated = geometry;
    for (int i = first + count; i > first; --i) removeBody(updated, i - 1);
    auto& vertices = updated.at("vertices");
    const int offset = vertices.size();
    for (const auto& vertex : newVertices) vertices.push_back(vertex);
    auto& updatedBlocks = updated.at("blocks");
    auto position = updatedBlocks.begin() + first;
    for (auto block : newBlocks) {
        for (auto& id : block.at("vertices")) id = id.get<int>() + offset;
        position = updatedBlocks.insert(position, std::move(block)) + 1;
    }
    for (auto edge : newEdges) {
        for (auto& id : edge.at("vertices")) id = id.get<int>() + offset;
        updated["edges"].push_back(std::move(edge));
    }
    geometry = std::move(updated);
}

std::pair<SketchPlane, SketchModel> recoverSection(const Model::Parameters& section)
{
    const auto vec = [](const Model::Parameters& p) {
        return Vector3{p.at(0).get<double>(), p.at(1).get<double>(), p.at(2).get<double>()};
    };
    std::array<Vector3, 4> points;
    for (int i = 0; i < 4; ++i) points[i] = vec(section.at("points").at(i));
    const auto a = cross(points[1]-points[0], points[2]-points[0]);
    const auto b = cross(points[2]-points[0], points[3]-points[0]);
    const auto normal = unit(norm(a) > norm(b) ? a : b);
    SketchPlane plane;
    plane.origin = points[0];
    plane.normal = normal;
    plane.u = unit(points[1] - points[0]);
    plane.v = unit(cross(plane.normal, plane.u));
    double scale = 0.0;
    for (const auto& p : points) scale = std::max(scale, norm(p - plane.origin));
    const auto project = [&](Vector3 p) {
        if (std::abs(dot(p - plane.origin, plane.normal)) > scale * 1e-8)
            throw std::runtime_error("此截面保留了三维坐标，无法作为二维草图编辑。");
        return plane.local(p);
    };
    SketchModel sketch;
    for (const auto& p : points) sketch.addPoint(project(p));
    for (int i = 0; i < 4; ++i) {
        const auto& arcPoint = section.at("arcs").at(i);
        const auto through = arcPoint.is_null() ? std::nullopt : std::optional(project(vec(arcPoint)));
        sketch.addEdge(project(points[i]), project(points[(i+1)%4]), through);
    }
    return {plane, sketch};
}

QString extrudeSketch(const SketchModel& sketch, const SketchContour& contour,
                      const SketchPlane& plane, double length, const QString& generation, bool replace,
                      std::optional<Vector3> direction)
{
    if (length == 0 || !std::isfinite(length)) throw std::runtime_error("拉伸长度必须为有限非零值。");
    const auto axis = direction ? unit(*direction) : plane.normal;
    const double orientation = dot(axis, plane.normal);
    if (std::abs(orientation) <= 1e-12)
        throw std::runtime_error("拉伸方向平行于草图平面，无法围成实体。");
    const auto displacement = axis * length;
    return writeBody(profile(sketch,contour),plane,generation,replace,1,false,
                     orientation*length < 0,false,
                     [&](Vector3 p,double t){ return p+displacement*t; });
}

QString revolveSketch(const SketchModel& sketch, const SketchContour& contour,
                      const SketchPlane& plane, Vector3 axisStart, Vector3 axisEnd,
                      double degrees, const QString& generation, bool replace)
{
    if (!std::isfinite(degrees) || degrees == 0 || std::abs(degrees) > 360)
        throw std::runtime_error("旋转角度必须为有限非零值，绝对值不超过 360°。");
    const auto axis = unit(axisEnd-axisStart);
    const double angle = degrees*pi/180;
    int sign = 0;
    for (const auto& edge : contour) for (auto p : sketch.sample(edge)) {
        const auto relative = plane.world(p)-axisStart;
        const double velocity = dot(cross(axis,relative),plane.normal);
        if (std::abs(velocity) <= 1e-9 * norm(relative) || velocity == 0)
            throw std::runtime_error("轮廓接触或切过旋转的退化位置，无法生成非退化六面体。");
        const int current = velocity * angle > 0 ? 1 : -1;
        if (sign && sign != current)
            throw std::runtime_error("旋转方向在截面内发生翻转，无法生成六面体。");
        sign = current;
    }
    const int segments = static_cast<int>(std::ceil(std::abs(degrees)/90));
    return writeBody(profile(sketch,contour),plane,generation,replace,segments,
                     std::abs(degrees)==360,sign<0,true,[&](Vector3 p,double t){
        const auto relative = p-axisStart;
        const auto axial = axis*dot(axis,relative);
        const auto radial = relative-axial;
        return axisStart+axial+radial*std::cos(angle*t)+cross(axis,radial)*std::sin(angle*t);
    });
}

} // namespace SF::GUI
