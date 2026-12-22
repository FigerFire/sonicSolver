/// @file check.cpp
/// @brief 独立有限曲面验证，直接链接生产几何库。
#include "methods/math/geometry/SF_boundaryRepresentation.h"
#include "methods/math/geometry/SF_primitiveFit.h"
#include <iostream>
#include <iomanip>
using namespace SF::Math::Geometry;
void require(bool ok,const char* msg){if(!ok) throw std::runtime_error(msg);}
void error(double x,double limit=1e-10){
    std::cout<<" error "<<x<<" limit "<<limit<<'\n';
    require(std::isfinite(x)&&std::abs(x)<=limit,"outside tolerance");
}
template<class F> void reject(F f,std::string expected){
    try {f();} catch(const std::exception& e){
        std::cout<<"rejected "<<e.what()<<'\n';
        if(std::string(e.what()).find(expected)!=std::string::npos)return;
        throw;
    }
    throw std::runtime_error("missing rejection");
}
SurfaceTopology box(double x,double y,double z){
    Point p[8];
    for(int i=0;i<8;i++)p[i]={i&1?x:0,i&2?y:0,i&4?z:0};
    std::vector<Triangle> t;
    auto quad=[&](int a,int b,int c,int d){
        t.push_back({{},{p[a],p[b],p[c]}});
        t.push_back({{},{p[a],p[c],p[d]}});
    };
    quad(0,2,3,1);quad(4,5,7,6);quad(0,1,5,4);
    quad(2,6,7,3);quad(0,4,6,2);quad(1,3,7,5);
    return SurfaceTopology(t);
}
void cuboid(bool thin){
    double x=thin?1.:10000.,z=thin?1e-6:2.;
    auto m=box(x,1,z);
    BoundaryRegions r(m,acos(-1.)/6.);
    require(r.closed && r.regions.size()==6 && r.features.size()==12,"box topology");
    for(auto& region:r.regions)require(region.loops.size()==1&&region.corners.size()==4,"loop");
    BoundaryRepresentation g(m,r,{6,3,0.,1e-10,.001,{}});
    Point a{x/2,.5,-1},b{x/2,.5,3};
    auto h=g.intersections(a,b);
    std::cout<<"regions 6 features 12 hits "<<h.size()<<" jump "<<g.normalJumpUpperBound()<<'\n';
    require(h.size()==2 && !g.visible(a,b),"visibility");
    for(auto& q:h)require(q.incident.size()==2,"diagonal");
    error(h[0].fraction-.25);error(h[1].fraction-(z+1)/4);
    error(g.intersections(b,a).at(0).fraction-(3-z)/4);
    error(norm(g.nearest(a).point-a)-1);
    using Side=BoundaryRepresentation::Side;
    require(g.classify({x/2,.5,z/2},{0,0,1})==Side::Inside,"inside");
    require(g.classify(a,{0,0,1})==Side::Outside,"outside");
    require(g.classify({x/2,.5,0},{0,0,1})==Side::OnSurface,"on surface");
}
void primitive(bool sphere){
    std::vector<Point> p;
    Point center{2,-3,1};
    for(int i=0;i<9;++i)for(int j=0;j<4;++j){
        double t=.1*i,v=.2+.1*j,r=sphere?2*sin(v):2.;
        p.push_back(center+Point{r*cos(t),r*sin(t),sphere?2*cos(v):double(j)});
    }
    auto f=sphere?fitSphere(p,1e-10):fitCylinder(p,{0,0,1},1e-10);
    error(f.radius-2);error(norm(f.center-center));error(f.maxError);
    auto k=f.surface.jet(p[0],center,1.,6).curvature();
    error(k[0]-(sphere?.5:0.));error(k[1]);error(k[2]-.5);
}
void sparse(){
    SurfaceTopology m({Triangle{{},{{0,0,0},{1,0,0},{0,1,0}}}});
    BoundaryRegions r(m,.5);
    reject([&]{BoundaryRepresentation g(m,r,{6,3,0.,1e-10,.01,{}});},"28 independent samples");
    std::vector<Point> p;
    for(int i=0;i<20;++i)for(double z:{0.,1.})p.push_back({.05*i,.01*i*i,z});
    reject([&]{HeightPatch h(Frame({},{0,1,0},{1,0,0},1),6,false,p);},"rank");
}
void seam(){
    SurfaceTopology m({Triangle{{},{{0,0,0},{1,0,0},{0,1,0}}},Triangle{{},{{1,1,0},{0,1,0},{1,0,0}}}});
    BoundaryRegions r(m,.5);
    auto line=[](Point a,Point b){return BezierCurve{{a,b}};};
    auto q=coons({line({},{1,0,0}),line({0,1,0},{1,1,0}),line({},{0,1,0}),line({1,0,0},{1,1,0})},1e-10);
    BoundaryRepresentation g(m,r,{q[0],q[1]},1e-10,1e-8);
    error(g.normalJumpUpperBound());
    q[1].at(0,1).z=.15;
    reject([&]{BoundaryRepresentation bad(m,r,{q[0],q[1]},1e-10,.01);},"normal jump");
}
void tfi(){
    // S=(u,v,uv), Hermite additionally includes u(1-u)v(1-v).
    BoundaryCurves sides{{{{{0,0,0},{1,0,0}}},{{{0,1,0},{1,1,1}}},
                          {{{0,0,0},{0,1,0}}},{{{1,0,0},{1,1,1}}}}};
    BoundaryCurves slopes{{{{{0,1,0},{0,1,1},{0,1,1}}},{{{0,1,0},{0,1,0},{0,1,1}}},
                           {{{1,0,0},{1,0,1},{1,0,1}}},{{{1,0,0},{1,0,0},{1,0,1}}}}};
    for(int k:{0,1}){
        auto q=k?hermiteCoons(sides,slopes,1e-10):coons(sides,1e-10);
        double worst=0.;
        for(int i=0;i<=10;++i)for(int j=0;j<=10;++j){
            double u=i*.1,v=j*.1;
            auto p=i+j<=10?q[0].value({u,v}):q[1].value({1-u,1-v});
            worst=std::max(worst,norm(p-Point{u,v,u*v+k*u*(1-u)*v*(1-v)}));
        }
        SurfaceTopology mesh({Triangle{{},{{0,0,0},{1,0,0},{0,1,0}}},
                              Triangle{{},{{1,1,1},{0,1,0},{1,0,0}}}});
        BoundaryRegions regions(mesh,2.);
        BoundaryRepresentation surface(mesh,regions,{q[0],q[1]},1e-8,1e-8);
        for(double u:{.25,.5,.75}){
            double v=.5,z=u*v+k*u*(1-u)*v*(1-v);
            Point a{u,v,1},b{u,v,-1},p{u,v,z};
            auto hits=surface.intersections(a,b);
            require(hits.size()==1,"one TFI crossing");
            error(norm(hits[0].incident[0].point-p),1e-8);
            error(norm(surface.nearest(p).point-p),1e-8);
            auto jet=surface.jet(hits[0].incident[0],a,1.,6);
            error(norm(jet.frame.y-unit(Point{-v-k*(1-2*u)*v*(1-v),-u,1})),1e-8);
        }
        auto vertex=q[0].jet({0,0},{0,0,1},1.,6);
        error(vertex.graph[1][1]+1.+k);
        error(worst);
        error(normalJumpBound(q[0].edgeNormals(1,false),q[1].edgeNormals(1,true),1e-8));
    }
    auto q=BezierPatch::triangle({sides[0],BezierCurve{{{1,0,0},{0,1,0}}},sides[2].reversed()},1e-12);
    error(norm(q.value({.2,.3})-Point{.2,.3,0}));
}
void reproduce(){
    for(int n=1;n<=6;++n){
        std::vector<Point> p;
        auto y=[&](double x,double z){return .13+.17*pow(x+.4*z,n)-.21*pow(z,n);};
        for(int i=-4;i<=4;++i)for(int j=-4;j<=4;++j)p.push_back({i*.2,y(i*.2,j*.2),j*.2});
        HeightPatch h(Frame({},{0,1,0},{1,0,0},1),n,false,p);
        HeightPatch c(Frame({},{0,1,0},{1,0,0},1),n,true,{p[4],p[13],p[22],p[31],p[40],p[49],p[58],p[67],p[76]});
        double worst=0.;
        for(int i=-6;i<=6;++i)for(int j=-6;j<=6;++j){
            double x=i*.113,z=j*.101;
            worst=std::max({worst,std::abs(h.lift({x,0,z}).y-y(x,z)),std::abs(c.lift({x,0,0}).y-y(x,0))});
        }
        std::cout<<"degree "<<n;error(worst);
    }
}
int main(int argc,char** argv){
    std::cout<<std::setprecision(16)<<std::unitbuf;
    if(argc!=2)return 2;
    std::map<std::string,void(*)()> jobs{{"box",[]{cuboid(false);}},{"thin",[]{cuboid(true);}},
        {"cap",[]{primitive(true);}},{"cylinder",[]{primitive(false);}},{"sparse",sparse},
        {"seam",seam},{"tfi",tfi},{"powers",reproduce}};
    try{jobs.at(argv[1])();std::cout<<"PASS\n";}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
