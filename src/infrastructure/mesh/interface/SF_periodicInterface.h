#pragma once
/// @file SF_periodicInterface.h
/// @brief 将单块、整面、一一对应的平移生成节点和半面 COPY 表。
#include "SF_meshInterface.h"
#include "core/config/SF_configTypes.h"
#include "core/field/SF_field.h"
#include "core/mesh/SF_dimension.h"
#include <set>

namespace SF::MeshCommunication {
/// @brief lower 是唯一节点 owner，upper 是周期副本。零阶、旋转或非共形映射不在本入口处理。
inline void bindTranslation(Field& f,const FDM::TranslationPair& spec) {
    using Index=PeriodicAxis::Index;
    const int g=f.NG(),a=spec.axis;
    const Index n{f.NX(),f.NY(),f.NZ()},m{f.MX(),f.MY(),f.MZ()};
    if(a<0 || a>2 || !Math::isDirectionActiveIndex(a) || n[a]-1<=2*g || !(spec.length>0.)
        || !std::isfinite(spec.length) || spec.lower.empty() || spec.upper.empty() || spec.lower==spec.upper)
        throw std::invalid_argument("Invalid periodic axis, length, patch names or stencil depth");
    PeriodicAxis map;
    map.first=g;map.last=g+n[a]-1;map.axis=a;map.length=spec.length;
    const int t=(a+1)%3,u=(a+2)%3;
    const auto id=[&](Index x){return f.getIdx(x[0],x[1],x[2]);};
    const auto coord=[&](Index x){
        const auto [i,j,k]=x;
        return std::array<double,3>{f.X(i,j,k),f.Y(i,j,k),f.Z(i,j,k)};
    };
    const auto patch=[&](const std::string& name){
        std::set<int> points;
        auto found=f.getAllSets().find(name);
        if(found==f.getAllSets().end()) throw std::invalid_argument("Unknown periodic patch "+name);
        for(int cell:found->second) {
            Index x; f.getIJK(cell,x[0],x[1],x[2]);
            bool interior=true;
            for(int d=0;d<3;++d) interior &= x[d]>=g && x[d]<g+n[d];
            if(interior) points.insert(cell);
        }
        return points;
    };
    auto lo=patch(spec.lower),hi=patch(spec.upper);
    const double h=spec.length/(n[a]-1);
    const auto origin=coord({g,g,g});
    for(int j=0;j<m[t];++j) for(int k=0;k<m[u];++k) {
        Index x{};x[t]=j;x[u]=k;x[a]=g;
        const bool real=j>=g && j<g+n[t] && k>=g && k<g+n[u];
        if(real) {
            const auto base=coord(x);
            if(!lo.erase(id(x))) throw std::invalid_argument("Incomplete periodic lower face "+spec.lower);
            x[a]=map.last;
            if(!hi.erase(id(x))) throw std::invalid_argument("Incomplete periodic upper face "+spec.upper);
            for(int i=g;i<=map.last;++i) {
                x[a]=i;
                auto q=coord(x);
                for(int d=0;d<3;++d) {
                    const double expected=d==a?origin[a]+(i-g)*h:base[d];
                    if(!std::isfinite(q[d]) || std::abs(q[d]-expected)>1.e-9*h+
                       128*std::numeric_limits<double>::epsilon()*std::abs(expected))
                        throw std::invalid_argument("Periodic translation requires matching uniform straight grid lines");
                }
            }
        }
        for(int i=0;i<m[a];++i) {
            if(i>=g && i<map.last) continue;
            x[a]=i;
            auto owner=x;owner[a]=map.wrap(i);
            map.nodes.push_back({owner,x});
            if(real && i!=map.last) f.setCommunicationHalo(x[0],x[1],x[2],true);
        }
    }
    if(!lo.empty() || !hi.empty()) throw std::invalid_argument("Unexpected points on periodic patches");
    for(int d=0;d<3;++d) if(Math::isDirectionActiveIndex(d)) {
        for(int j=g-(d==t);j<g+n[t];++j) for(int k=g-(d==u);k<g+n[u];++k) {
            Index x{};x[t]=j;x[u]=k;
            for(int i:{g-1,map.last}) {
                if(d!=a && i==g-1) continue;
                x[a]=i;
                auto owner=x;owner[a]=map.wrap(i);
                map.faces[d].push_back({owner,x});
            }
        }
    }
    f.periodic=std::move(map);
}
}
