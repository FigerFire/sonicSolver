/// @file section.cpp
/// @brief 验证离散截面交点、无固体节点的薄板分侧、曲率符号和坐标旋转。
#include "models/ibm/method/ghost/SF_wallSection.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
using namespace SF::IBM::GhostIBM;

void require(bool ok,const char* why) { if (!ok) throw std::runtime_error(why); }
int main() {
    std::cout<<std::setprecision(14);
    using Edge=WallSection::Edge;
    const WallPoint lower{0.,0.},upper{0.,1.};
    for (double width:{0.,.04,.4}) {
        const double a=.5-width/2,b=.5+width/2;
        std::vector<Edge> edges{Edge{{{-8.,a},{8.,a}}}};
        if (width>0.) {
            edges.push_back(Edge{{{8.,a},{8.,b}}});
            edges.push_back(Edge{{{8.,b},{-8.,b}}});
            edges.push_back(Edge{{{-8.,b},{-8.,a}}});
        }
        WallSection section(edges,width==0.,6);
        const auto up=section.first(lower,upper),down=section.first(upper,lower);
        require(up && down && section.classify(lower).second && section.classify(upper).second,"sub-grid intersection");
        require(!section.classify({0.,.5}).second && !section.classify({0.,a}).second,"wall or interior");
        auto lo=section.frame(*up,lower,1.),hi=section.frame(*down,upper,1.);
        require(std::abs(lo.origin.y-a)<1.e-13 && std::abs(hi.origin.y-b)<1.e-13,"first side");
        require(lo.normal.y==-1 && hi.normal.y==1,"normals into fluid");
        require(!section.first(lo.origin,lower,true) && !section.first(hi.origin,upper,true),"visible donors");
        require(section.first(lower,{3.,a}).has_value(),"endpoint");
        std::cout<<"thickness "<<width<<" first hits "<<lo.origin.y<<" "<<hi.origin.y
                 <<" normals "<<lo.normal.y<<" "<<hi.normal.y<<'\n';
    }
    WallSection finite({Edge{{{0.,0.},{1.,0.}}}},true,6);
    auto contact=finite.first({-1.,0.},{2.,0.});
    require(contact && std::abs(contact->fraction-1./3.)<1.e-13,"collinear plate tip");
    bool rejected=false;
    try { (void)finite.frame(*contact,{-1.,0.},1.); }
    catch (const std::runtime_error& e) { rejected=true;std::cout<<"rejected "<<e.what()<<'\n'; }
    require(rejected,"ambiguous tangent must be rejected");
    WallSection corner({Edge{{{-1.,0.},{0.,0.}}},Edge{{{0.,0.},{0.,-1.}}}},true,6);
    contact=corner.first({1.,1.},{-1.,-1.});
    require(contact && std::abs(contact->fraction-.5)<1.e-13,"corner intersection");
    rejected=false;
    try { (void)corner.frame(*contact,{1.,1.},1.); }
    catch (const std::runtime_error& e) { rejected=true;std::cout<<"rejected "<<e.what()<<'\n'; }
    require(rejected,"corner has no unique normal");
    const auto exact=[](double x){return -.27*x*x+.063*std::pow(x,4)-.041*std::pow(x,6);};
    for(double angle:{0.,.71,1.5707963267948966}) {
        const WallPoint t{std::cos(angle),std::sin(angle)},n{-t.y,t.x},b{1.3,-.6};
        const auto xy=[&](double x){return b+x*t+exact(x)*n;};
        std::vector<Edge> edges;
        for(int i=-12;i<12;++i) edges.push_back({xy(.05*(i+.5)),xy(.05*(i+1.5))});
        WallSection section(edges,true,6);
        for(double side:{1.,-1.}) {
            const auto rd=b+(.3*side)*n,goal=b-(.3*side)*n;
            auto hit=section.first(rd,goal);
            require(hit && std::abs(hit->fraction-.5)<1.e-12,"curved intersection");
            auto w=section.frame(*hit,rd,.5);
            require(std::abs(w.graph[2]+side*.27*.5)<1.e-10 && std::abs(w.graph[4]-side*.063*.125)<1.e-9
             && std::abs(w.graph[6]+side*.041*.03125)<1.e-8 && std::abs(w.graph[3])<1.e-10,"wall series");
            require(!section.first(w.origin,rd,true),"curved visibility");
            std::cout<<"angle "<<angle<<" side "<<side<<" fraction "<<hit->fraction
                     <<" B2,4,6 "<<w.graph[2]<<" "<<w.graph[4]<<" "<<w.graph[6]<<'\n';
        }
    }
}
