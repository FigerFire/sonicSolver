/// @file SF_boundaryRegions.cpp
/// @brief 沿共享边建立有限曲面区域。分区内的三角形对角线不构成物理边界。
#include "SF_boundaryRegions.h"

namespace SF::Math::Geometry {
BoundaryRegions::BoundaryRegions(const SurfaceTopology& mesh,double turn,const std::set<EdgeKey>& marked)
    :regionOf(mesh.vertices.size(),-1),features(marked),featureTurn(turn) {
    if (regionOf.empty() || !(turn>0. && turn<=std::acos(-1.)))
        throw std::invalid_argument("Need surface faces and feature turn in (0,pi]");
    for (auto e:marked) if (!mesh.edges.count(e)) throw std::invalid_argument("Unknown marked edge");
    std::vector<std::vector<int>> adjacency(regionOf.size());
    std::vector<int> degree(mesh.points.size());
    for (const auto& [key,edge]:mesh.edges) {
        const auto& f=edge.faces;
        if (f.size()>2) throw std::invalid_argument("Non-manifold surface edge");
        if (f.size()==1) closed=false;
        else {
            auto forward=[&mesh,key=key](int face) {
                const auto& v=mesh.vertices[face];
                for (int i=0;i<3;++i) if (v[i]==key[0]) return v[(i+1)%3]==key[1];
                throw std::logic_error("Invalid surface incidence");
            };
            if (forward(f[0])==forward(f[1])) throw std::invalid_argument("Inconsistent STL winding");
        }
        if (edge.feature(turn) || marked.count(key)) {
            features.insert(key);
            for (int id:key) ++degree[id];
        } else {
            adjacency[f[0]].push_back(f[1]);
            adjacency[f[1]].push_back(f[0]);
        }
    }
    for (int seed=0;seed<static_cast<int>(regionOf.size());++seed) {
        if (regionOf[seed]>=0) continue;
        const int id=static_cast<int>(regions.size());
        auto& r=regions.emplace_back();
        r.faces.push_back(seed);
        regionOf[seed]=id;
        std::map<int,int> next;
        std::set<int> vertices;
        double largest=0.;
        for (std::size_t k=0;k<r.faces.size();++k) {
            int face=r.faces[k];
            for (int f:adjacency[face]) if (regionOf[f]<0) {
                regionOf[f]=id;
                r.faces.push_back(f);
            }
            const auto& v=mesh.vertices[face];
            const auto& p=mesh.points;
            auto n=cross(p[v[1]]-p[v[0]],p[v[2]]-p[v[0]]);
            if (norm(n)>largest) {
                largest=norm(n);
                r.origin=p[v[0]];
                r.normal=n/largest;
            }
            for (int i=0;i<3;++i) {
                int a=v[i],b=v[(i+1)%3];
                vertices.insert(a);
                if (features.count(edgeKey(a,b)) && !next.emplace(a,b).second)
                    throw std::invalid_argument("Branched region boundary or non-separating crease");
            }
        }
        r.vertices.assign(vertices.begin(),vertices.end());
        for (int i:vertices) r.planeError=std::max(r.planeError,std::abs(dot(mesh.points[i]-r.origin,r.normal)));
        while (!next.empty()) {
            auto& loop=r.loops.emplace_back();
            const int start=next.begin()->first;
            int a=start;
            do {
                const auto it=next.find(a);
                if (it==next.end()) throw std::invalid_argument("Broken boundary loop");
                loop.push_back({a,it->second});
                a=it->second;
                next.erase(it);
            } while (a!=start);
            if (loop.size()<3) throw std::invalid_argument("Degenerate boundary loop");
            for (std::size_t i=0;i<loop.size();++i) {
                int b=loop[i].from;
                auto u=mesh.points[b]-mesh.points[loop[(i+loop.size()-1)%loop.size()].from];
                auto v=mesh.points[loop[i].to]-mesh.points[b];
                if (degree[b]!=2 || std::atan2(norm(cross(u,v)),dot(u,v))>=turn) r.corners.insert(b);
            }
        }
    }
}
} // namespace SF::Math::Geometry
