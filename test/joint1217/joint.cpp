/// @file joint.cpp
/// @brief 共同锚点的无滑移相容投影，解析再现及拒绝检查。
#include "solver/boundary/reconstruction/ILW/SF_wallPolynomial.h"
#include "methods/math/geometry/SF_surfaceGraph.h"
#include <iostream>
using namespace SF::Boundary::ILW;
using namespace SF::Math::Geometry;
using Law=SF::FDM::WallTemperature;
template<class F> void reject(F f,std::string expected){
    try{f();}catch(const std::exception& e){
        if(std::string(e.what()).find(expected)==std::string::npos) throw;
        std::cout<<e.what()<<'\n';return;
    }
    throw std::runtime_error("Missing refusal");
}
int main(){
    std::cout<<std::unitbuf;
    SurfaceJet x{Frame({},{1,0,0},{0,1,0},1),{},6},y{Frame({},{0,1,0},{1,0,0},1),{},6},
        z{Frame({},{0,0,1},{1,0,0},1),{},6},curve=y;
    curve.graph[2][0]=-.1;curve.graph[4][0]=.003;
    Law gx{Law::Law::FixedGradient,.2},gy{Law::Law::FixedGradient,-.1},tw{Law::Law::FixedValue,3};
    std::vector<SpacePoint> p;
    for(int i=1;i<=5;++i)for(int j=1;j<=5;++j)for(int k=1;k<=5;++k)p.push_back({i*.1,j*.1,k*.1});
    SpacePoint target{-.07,-.04,-.05};
    auto verify=[&](std::string name,int r,std::vector<SurfaceJet> walls,std::vector<Law> laws,auto field){
        auto w=jointProjection(r,.12,3.,walls,laws,p,target);
        std::vector<WallValues> v;
        for(auto q:p)v.push_back(field(q));
        auto a=w.evaluate(v),b=field(target);
        double err=std::max({std::abs(a.tangent-b.tangent),std::abs(a.normal-b.normal),
            std::abs(a.span-b.span),std::abs(a.pressure-b.pressure),std::abs(a.temperature-b.temperature)});
        std::cout<<name<<" error "<<err<<" gain "<<w.amplification<<'\n';
        if(!(err<1e-9)) throw std::runtime_error(name);
    };
    auto edge=[](SpacePoint q){auto [a,b,c]=q;return WallValues{0,0,a*b,5,3+.2*a-.1*b};};
    verify("single",1,{y},{gy},edge);
    verify("edge",1,{x,y},{gx,gy},edge);
    verify("duplicate",1,{y,x,x},{gy,gx,gx},edge);
    SurfaceJet tilted{Frame({},{1,1,0},{1,-1,0},1),{},6};
    verify("oblique",1,{x,tilted},{gx,{Law::Law::FixedGradient,.1/std::sqrt(2.)}},[](SpacePoint q){
        auto [a,b,c]=q;return WallValues{0,0,a*(a+b),5+.24*c,3+.2*a-.1*b};});
    verify("prescribed",1,{x,y,z},{tw,tw,tw},[](SpacePoint){return WallValues{0,0,0,5,3};});
    verify("corner",2,{x,y,z},{tw,tw,tw},[](SpacePoint q){
        auto [a,b,c]=q;return WallValues{a*b*c,0,0,5+.04*b*c,3+a*b*c};});
    verify("curved",3,{x,curve},{tw,tw},[](SpacePoint q){
        auto [a,b,c]=q;double f=a*b+.1*a*(a*a-3*b*b);return WallValues{0,0,f,5,3+f};});
    reject([&]{jointProjection(1,.12,3,{x,x},{gx,gy},p,target);},"Conflicting constraints");
    reject([&]{jointProjection(1,.12,3,{x,y},{tw,{Law::Law::FixedValue,4}},p,target);},"Conflicting wall");
    reject([&]{jointProjection(1,.12,3,{x,y},{gx,gy},{p.front()},target);},"insufficient observations");
    reject([&]{jointProjection(1,.12,3,{x,y},{gx,gy},std::vector<SpacePoint>(125,p.front()),target);},"Visible donor matrix");
    std::cout<<"PASS\n";
}
