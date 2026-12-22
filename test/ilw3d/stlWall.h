#pragma once
/// @file stlWall.h
/// @brief Surface samples for the plane and the graded sphere stencil tests.
#include "stencilExact.h"
#include "models/ibm/geoProcessing/SF_STLGeometry.h"
#include <fstream>
using STL=SF::IBM::GeoProcessing::STLGeometry;

void surface(const std::string& path,bool sphere,double h,Point origin={},bool undoTranslation=false) {
    std::ofstream out(path);
    out<<std::setprecision(17)<<"solid manufactured\n";
    auto tri=[&](Point a,Point b,Point c){
        const auto n=unit(cross(b-a,c-a));
        out<<" facet normal "<<n.x<<" "<<n.y<<" "<<n.z<<"\n outer loop\n";
        for(auto p:{a+origin,b+origin,c+origin}) {
            // In the round-trip control, only the lost vertex precision remains.
            if(undoTranslation) p=p-origin;
            out<<"vertex "<<p.x<<" "<<p.y<<" "<<p.z<<"\n";
        }
        out<<"endloop\nendfacet\n";
    };
    if(!sphere) {
        tri({-1.,0.,-1.},{-1.,0.,1.},{1.,0.,1.});
        tri({1.,0.,1.},{1.,0.,-1.},{-1.,0.,-1.});
    } else {
        // Graded spherical rings retain the pole spacing h while keeping
        // meridional and circumferential edges comparable away from the pole.
        constexpr int count=6, sectors=6;
        const double pi=std::acos(-1.),start=count*h/R;
        const int steps=int(std::ceil(std::log(.5*pi/start)/std::log(1.19)));
        using Ring=std::vector<Point>;
        auto ring=[&](int i) {
            Ring points;
            if(!i) return Ring{{0.,0.,0.}};
            const int size=sectors*std::min(i,count);
            const double polar=i<=count ? i*h/R : start*std::pow(.5*pi/start,double(i-count)/steps);
            for(int j=0;j<size;++j) {
                const double angle=2*pi*(j+.5*std::max(0,i-count))/size;
                const double radius=R*std::sin(polar);
                points.push_back({radius*std::cos(angle),-2*R*std::pow(std::sin(polar*.5),2),
                                  radius*std::sin(angle)});
            }
            return points;
        };
        auto connect=[&](Point a,Point b,Point c){
            const auto opposite=[&](Point q){return Point{q.x,q.y==-R ? -R:-2*R-q.y,q.z};};
            tri(a,c,b);
            tri(opposite(a),opposite(b),opposite(c));
        };
        auto inner=ring(0);
        for(int i=1;i<=count+steps;++i) {
            auto outer=ring(i);
            if(i==count+steps) for(auto& q:outer) q.y=-R;
            auto p=[&](int j){return inner[(j+inner.size())%inner.size()];};
            auto q=[&](int j){return outer[(j+outer.size())%outer.size()];};
            if(i<=count) {
                for(int s=0;s<sectors;++s) for(int j=0;j<i;++j) {
                    const int u=s*(i-1)+j,v=s*i+j;
                    connect(p(u),q(v),q(v+1));
                    if(j<i-1) connect(p(u),q(v+1),p(u+1));
                }
            } else for(int j=0;j<count*sectors;++j) {
                connect(p(j),q(j-1),q(j));
                connect(p(j),q(j),p(j+1));
            }
            inner.swap(outer);
        }
    }
    out<<"endsolid manufactured\n";
}

