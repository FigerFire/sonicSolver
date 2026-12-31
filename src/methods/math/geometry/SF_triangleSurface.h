#pragma once
/// @file SF_triangleSurface.h
/// @brief 共享同一面片序号的三角网格拓扑、BVH、距离与线段查询。
#include "SF_triangleFoot.h"
#include <limits>
#include <utility>
namespace SF::Math::Geometry {
struct SDFResult {
    double signedDistance = std::numeric_limits<double>::max();
    double distance = std::numeric_limits<double>::max();
    bool inside = false;
    Point closestPoint;
    Point normal;
    std::size_t triangleIndex = 0;
};

struct WatertightReport {
    bool watertight = false;
    int boundaryEdges = 0;
    int nonManifoldEdges = 0;
    int duplicateEdges = 0;
};

class TriangleSurface {
public:
    TriangleSurface()=default;
    /// @brief 接管面片，建立不可分离的查询索引。重建时旧查询引用失效。
    explicit TriangleSurface(std::vector<Triangle> triangles)
        : triangles_(std::move(triangles)), topology_(triangles_) { finalize(); }
    const SurfaceTopology& topology() const { return topology_; }
    struct Hit { double fraction; int face; };
    /// @brief 闭线段 a+t(b-a) 上按 t 排序的交点，同一共享边合并。重叠时拒绝不唯一求交。
    std::vector<Hit> intersections(Point a,Point b) const {
        const Point d=b-a;
        if (!(norm(d)>0.) || !std::isfinite(norm(d))) throw std::invalid_argument("Invalid segment");
        std::vector<Hit> hits;
        if (!nodes_.empty()) collect(0,a,d,hits);
        std::sort(hits.begin(),hits.end(),[](Hit x,Hit y){
            return x.fraction==y.fraction ? x.face<y.face : x.fraction<y.fraction;
        });
        std::vector<Hit> result;
        for (auto h:hits) {
            if (!result.empty() && h.fraction-result.back().fraction<=64.*std::numeric_limits<double>::epsilon()) {
                const auto& u=topology_.vertices[h.face];
                const auto& v=topology_.vertices[result.back().face];
                bool shared=false;
                for (int i:u) for (int j:v) shared|=i==j;
                if (!shared) throw std::runtime_error("Unresolved separate surface intersections");
                continue;
            }
            result.push_back(h);
        }
        return result;
    }
    /// @brief 仅对同一不可变表面和同一查询轨迹有效。半径耗尽后重新搜索。
    struct NearestCache { std::size_t face=0; double radius=0.; };

    /// @brief 开片和封闭体均按全部交点判断，端点触壁也计为遮挡。
    bool visible(Point a,Point b) const { return intersections(a,b).empty(); }
    const std::vector<Triangle>& triangles() const { return triangles_; }
    const WatertightReport& watertightReport() const { return watertight_; }
    bool watertight() const { return watertight_.watertight; }
    bool normalsOutward() const { return normalsOutward_; }

    /// @brief 开片和封闭体均可查询最近点，不作内外推断。
    SDFResult nearest(const Point& p,NearestCache* cache=nullptr) const {
        if (triangles_.empty()) throw std::runtime_error("Empty triangle surface");
        SDFResult out;
        double competitor=std::numeric_limits<double>::max();
        nearestTriangle(0,p,out,cache?&competitor:nullptr);
        // Both candidate distances are 1-Lipschitz. A gap g protects the winner
        // for displacements strictly below g/2, including across pruned boxes.
        if (cache) *cache={out.triangleIndex,(competitor-out.distance)*0.5};
        return out;
    }

    /// @brief 延用封闭体的射线奇偶法。开片没有全局内外，使用 nearest 和 intersections。
    SDFResult signedDistance(const Point& p,NearestCache* cache=nullptr) const {
        if (triangles_.empty()) return {};
        auto out=nearest(p,cache);

        return orientDistance(p,out,contains(p));
    }

    /// @brief 参考点相对位移小于当前最近距离时，闭曲面不可能隔开两个点。
    /// @param[in] bound 包含舍入误差与旧点贴壁容差的位移上界。
    SDFResult movedDistance(const Point& p,double bound,bool previouslyInside,
                            NearestCache& cache,bool& reused) const {
        SDFResult out;
        reused=bound<cache.radius;
        if (reused) {
            const auto& tri=triangles_.at(cache.face);
            out.triangleIndex=cache.face;
            out.closestPoint=triangleFoot(p,tri.v[0],tri.v[1],tri.v[2]).point;
            out.normal=tri.normal;
            out.distance=norm(p-out.closestPoint);
            cache.radius-=bound;
        } else out=nearest(p,&cache);
        return orientDistance(p,out,out.distance>bound?previouslyInside:contains(p));
    }

private:
    static SDFResult orientDistance(const Point& p,SDFResult out,bool inside) {
        out.inside=inside;
        out.signedDistance = out.inside ? -out.distance : out.distance;
        if (norm2(out.normal) < 1e-24) out.normal = normalize(p - out.closestPoint);
        if (out.inside && dot(p - out.closestPoint, out.normal) > 0.0) out.normal = -1.0 * out.normal;
        if (!out.inside && dot(p - out.closestPoint, out.normal) < 0.0) out.normal = -1.0 * out.normal;
        return out;
    }

public:
    bool contains(const Point& p) const {
        if (triangles_.empty() || !insideBounds(p)) return false;

        static constexpr Point dirs[3] = {
            {1.0, 0.1732050808, 0.0977197538},
            {0.131557, 1.0, 0.213791},
            {0.271828, 0.314159, 1.0}
        };

        int votes = 0;
        for (const Point& dir : dirs) {
            int hits = countRayHits(0, p, dir);
            if ((hits % 2) == 1) ++votes;
        }
        return votes >= 2;
    }

private:
    std::vector<Triangle> triangles_;
    std::vector<int> triIndices_;
    struct BVHNode {
        Point min;
        Point max;
        int left = -1;
        int right = -1;
        int start = 0;
        int count = 0;
    };
    std::vector<BVHNode> nodes_;
    Point min_, max_;
    WatertightReport watertight_;
    bool normalsOutward_ = true;


    SurfaceTopology topology_;
    void collect(int id,Point a,Point d,std::vector<Hit>& hits) const {
        const auto& node=nodes_[id];
        if (!rayIntersectsBox(a,d,node.min,node.max,1.)) return;
        if (node.left>=0) {
            collect(node.left,a,d,hits);
            collect(node.right,a,d,hits);
            return;
        }
        constexpr double tol=64.*std::numeric_limits<double>::epsilon();
        for (int i=0;i<node.count;++i) {
            int face=triIndices_[node.start+i];
            const auto& v=triangles_[face].v;
            const Point n=cross(v[1]-v[0],v[2]-v[0]);
            const double den=dot(n,d),offset=dot(n,v[0]-a);
            double lo=0.,hi=1.;
            // 先按三条边的内侧半空间裁剪，避免将同平面但不相交的线段判为重叠。
            for (int j=0;j<3;++j) {
                const Point inward=cross(n,v[(j+1)%3]-v[j]);
                const double c=dot(inward,a-v[j]),slope=dot(inward,d);
                if (slope>0.) lo=std::max(lo,-c/slope);
                else if (slope<0.) hi=std::min(hi,-c/slope);
                else if (c < -tol*norm2(n)) { lo=2.; break; }
            }
            if (lo>hi+tol) continue;
            if (std::abs(den)<=tol*norm(n)*norm(d)) {
                if (std::abs(offset)<=tol*norm(n)*(norm(v[0]-a)+norm(d)))
                    throw std::runtime_error("Unresolved coplanar surface contact");
                continue;
            }
            const double t=offset/den;
            if (t>=lo-tol && t<=hi+tol) hits.push_back({std::clamp(t,0.,1.),face});
        }
    }
    void finalize() {
        if (triangles_.empty()) return;
        min_ = { std::numeric_limits<double>::max(),  std::numeric_limits<double>::max(),  std::numeric_limits<double>::max()};
        max_ = {-std::numeric_limits<double>::max(), -std::numeric_limits<double>::max(), -std::numeric_limits<double>::max()};

        double volume6=0.;
        for (const auto& tri : triangles_) {
            for (const auto& v : tri.v) {
                min_.x = std::min(min_.x, v.x); min_.y = std::min(min_.y, v.y); min_.z = std::min(min_.z, v.z);
                max_.x = std::max(max_.x, v.x); max_.y = std::max(max_.y, v.y); max_.z = std::max(max_.z, v.z);
            }
            volume6 += dot(tri.v[0], cross(tri.v[1], tri.v[2]));
        }


        for (const auto& entry:topology_.edges) {
            const int count=static_cast<int>(entry.second.faces.size());
            if (count==1) ++watertight_.boundaryEdges;
            if (count>2) ++watertight_.nonManifoldEdges;
            watertight_.duplicateEdges+=count-1;
        }
        watertight_.watertight=!watertight_.boundaryEdges && !watertight_.nonManifoldEdges;
        normalsOutward_=volume6>=0.;
        buildBVH();
    }

    void buildBVH() {
        nodes_.clear();
        triIndices_.resize(triangles_.size());
        for (std::size_t i = 0; i < triangles_.size(); ++i) triIndices_[i] = (int)i;
        if (!triIndices_.empty()) buildNode(0, (int)triIndices_.size());
    }

    int buildNode(int start, int count) {
        int id = (int)nodes_.size();
        nodes_.push_back({});
        nodes_[id].start = start;
        nodes_[id].count = count;
        nodes_[id].min = { std::numeric_limits<double>::max(),  std::numeric_limits<double>::max(),  std::numeric_limits<double>::max()};
        nodes_[id].max = {-std::numeric_limits<double>::max(), -std::numeric_limits<double>::max(), -std::numeric_limits<double>::max()};

        Point cmin = nodes_[id].min;
        Point cmax = nodes_[id].max;
        for (int n = 0; n < count; ++n) {
            const Triangle& tri = triangles_[triIndices_[start + n]];
            Point c = (tri.v[0] + tri.v[1] + tri.v[2]) / 3.0;
            cmin.x = std::min(cmin.x, c.x); cmin.y = std::min(cmin.y, c.y); cmin.z = std::min(cmin.z, c.z);
            cmax.x = std::max(cmax.x, c.x); cmax.y = std::max(cmax.y, c.y); cmax.z = std::max(cmax.z, c.z);
            for (const auto& v : tri.v) {
                nodes_[id].min.x = std::min(nodes_[id].min.x, v.x); nodes_[id].min.y = std::min(nodes_[id].min.y, v.y); nodes_[id].min.z = std::min(nodes_[id].min.z, v.z);
                nodes_[id].max.x = std::max(nodes_[id].max.x, v.x); nodes_[id].max.y = std::max(nodes_[id].max.y, v.y); nodes_[id].max.z = std::max(nodes_[id].max.z, v.z);
            }
        }

        if (count <= 12) return id;

        Point extent = cmax - cmin;
        int axis = 0;
        if (extent.y > extent.x && extent.y >= extent.z) axis = 1;
        else if (extent.z > extent.x && extent.z >= extent.y) axis = 2;

        auto centroidCoord = [&](int triId) {
            const Triangle& tri = triangles_[triId];
            Point c = (tri.v[0] + tri.v[1] + tri.v[2]) / 3.0;
            return axis == 0 ? c.x : (axis == 1 ? c.y : c.z);
        };

        int mid = start + count / 2;
        std::nth_element(triIndices_.begin() + start, triIndices_.begin() + mid,
                         triIndices_.begin() + start + count,
                         [&](int a, int b) { return centroidCoord(a) < centroidCoord(b); });

        int left = buildNode(start, mid - start);
        int right = buildNode(mid, start + count - mid);
        nodes_[id].left = left;
        nodes_[id].right = right;
        nodes_[id].count = 0;
        return id;
    }

    bool insideBounds(const Point& p) const {
        constexpr double pad = 1e-12;
        return p.x >= min_.x - pad && p.x <= max_.x + pad
            && p.y >= min_.y - pad && p.y <= max_.y + pad
            && p.z >= min_.z - pad && p.z <= max_.z + pad;
    }

    void nearestTriangle(int nodeId, const Point& p, SDFResult& out,double* competitor) const {
        if (nodeId < 0 || nodeId >= (int)nodes_.size()) return;
        const BVHNode& node = nodes_[nodeId];
        double best2 = out.distance * out.distance;
        const double box2=distance2ToBox(p,node.min,node.max);
        if (box2>best2) {
            if (competitor) *competitor=std::min(*competitor,std::sqrt(box2));
            return;
        }

        if (node.left < 0 && node.right < 0) {
            for (int n = 0; n < node.count; ++n) {
                int triId = triIndices_[node.start + n];
                const Triangle& tri = triangles_[triId];
                Point c = triangleFoot(p, tri.v[0], tri.v[1], tri.v[2]).point;
                double d2 = norm2(p - c);
                if (competitor) *competitor=std::min(*competitor,std::max(out.distance,std::sqrt(d2)));
                if (d2 < out.distance * out.distance) {
                    out.distance = std::sqrt(d2);
                    out.closestPoint = c;
                    out.normal = tri.normal;
                    out.triangleIndex = (std::size_t)triId;
                }
            }
            return;
        }

        double dl = node.left >= 0 ? distance2ToBox(p, nodes_[node.left].min, nodes_[node.left].max)
                                   : std::numeric_limits<double>::max();
        double dr = node.right >= 0 ? distance2ToBox(p, nodes_[node.right].min, nodes_[node.right].max)
                                    : std::numeric_limits<double>::max();
        if (dl < dr) {
            nearestTriangle(node.left, p, out,competitor);
            nearestTriangle(node.right, p, out,competitor);
        } else {
            nearestTriangle(node.right, p, out,competitor);
            nearestTriangle(node.left, p, out,competitor);
        }
    }

    int countRayHits(int nodeId, const Point& p, const Point& dir) const {
        if (nodeId < 0 || nodeId >= (int)nodes_.size()) return 0;
        const BVHNode& node = nodes_[nodeId];
        if (!rayIntersectsBox(p, dir, node.min, node.max)) return 0;
        if (node.left < 0 && node.right < 0) {
            int hits = 0;
            for (int n = 0; n < node.count; ++n) {
                double t = 0.0;
                if (rayIntersectsTriangle(p, dir, triangles_[triIndices_[node.start + n]], t) && t > 1e-12) ++hits;
            }
            return hits;
        }
        return countRayHits(node.left, p, dir) + countRayHits(node.right, p, dir);
    }

    static double distance2ToBox(const Point& p, const Point& bmin, const Point& bmax) {
        double d2 = 0.0;
        auto axis = [&](double x, double lo, double hi) {
            if (x < lo) return (lo - x) * (lo - x);
            if (x > hi) return (x - hi) * (x - hi);
            return 0.0;
        };
        d2 += axis(p.x, bmin.x, bmax.x);
        d2 += axis(p.y, bmin.y, bmax.y);
        d2 += axis(p.z, bmin.z, bmax.z);
        return d2;
    }

    static bool rayIntersectsBox(const Point& p, const Point& dir, const Point& bmin, const Point& bmax,
                                 double tmax=std::numeric_limits<double>::max()) {
        double tmin = 0.0;
        auto slab = [&](double origin, double d, double lo, double hi) {
            if (d == 0.) return origin >= lo && origin <= hi;
            double inv = 1.0 / d;
            double t0 = (lo - origin) * inv;
            double t1 = (hi - origin) * inv;
            if (t0 > t1) std::swap(t0, t1);
            tmin = std::max(tmin, t0);
            tmax = std::min(tmax, t1);
            return tmax >= tmin;
        };
        return slab(p.x, dir.x, bmin.x, bmax.x)
            && slab(p.y, dir.y, bmin.y, bmax.y)
            && slab(p.z, dir.z, bmin.z, bmax.z);
    }

    static bool rayIntersectsTriangle(const Point& origin, const Point& dir,
                                      const Triangle& tri, double& t) {
        constexpr double eps = 1e-12;
        Point e1 = tri.v[1] - tri.v[0];
        Point e2 = tri.v[2] - tri.v[0];
        Point h = cross(dir, e2);
        double a = dot(e1, h);
        if (std::abs(a) < eps) return false;
        double f = 1.0 / a;
        Point s = origin - tri.v[0];
        double u = f * dot(s, h);
        if (u < -eps || u > 1.0 + eps) return false;
        Point q = cross(s, e1);
        double v = f * dot(dir, q);
        if (v < -eps || u + v > 1.0 + eps) return false;
        t = f * dot(e2, q);
        return t > eps;
    }
};

} // namespace SF::Math::Geometry
