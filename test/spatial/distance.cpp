/// @file distance.cpp
/// @brief Compare production seeds and sweeps against all-node reconstructed distances.
#include "methods/math/geometry/SF_boundaryRepresentation.h"
#include "methods/math/geometry/SF_fastSweeping.h"
#include "methods/math/geometry/SF_primitiveFit.h"
#include <iostream>
#include <fstream>
#include <iomanip>
using namespace SF::Math::Geometry;
int main(int argc,char** argv){
    std::string name=argv[1],word;
    std::ifstream input("mesh/geometry/"+name+".stl");
    std::vector<Triangle> triangles;
    Triangle t{};int n=0;
    while(input>>word) if(word=="vertex"){
        Point& v=t.v[n++];input>>v.x>>v.y>>v.z;
        if(n==3){triangles.push_back(t);n=0;}
    }
    SurfaceTopology mesh(triangles);
    BoundaryRegions regions(mesh,std::acos(-1.)/6.);
    BoundaryRepresentation s(mesh,regions,Reconstruction{2,3,0.,1e-10,std::acos(-1.)/6.,{}});
    std::cout<<std::setprecision(12)<<name<<" regions "<<regions.regions.size()<<" features "<<regions.features.size();
    if(name=="sphere") std::cout<<" R "<<fitSphere(mesh.points,1e-10).radius;
    if(name=="cylinder"){
        std::vector<Point> rim,side;
        for(auto p:mesh.points) if(std::hypot(p.x-.23,p.y-.19)>1.){
            side.push_back(p);if(p.z>2.)rim.push_back(p);
        }
        std::cout<<" R "<<fitCylinder(side,{0,0,1},1e-10).radius<<" rim "<<fitCircle(rim,1e-10).radius;
        auto spline=BezierCurve::spline(rim);
        for(std::size_t i=0;i<spline.size();++i)
            if(norm(spline[i].value(0)-rim[i])>1e-10 || norm(spline[i].value(1)-rim[i+1])>1e-10) return 2;
    }
    if(name=="sheet")std::cout<<" plane residual "<<fitPlane(mesh.points,1e-10).maxError;
    std::vector<double> ref,d;
    for(int k=-7;k<=7;++k) for(int j=-7;j<=7;++j) for(int i=-7;i<=7;++i) {
        Point p{double(i),double(j),double(k)};
        double exact=norm(s.nearest(p).point-p);
        ref.push_back(exact);
        d.push_back(exact<=3.+1e-10 && s.nearBounds(p,3.+1e-10)?exact:INFINITY);
    }
    int rounds=fastSweeping({15,15,15},{1.,1.,1.},d,1e-10);
    double maxErr=0.,rms=0.,res=0.;
    for(int i=0;i<3375;++i){
        double e=std::abs(d[i]-ref[i]);maxErr=std::max(maxErr,e);rms+=e*e;
        if(ref[i]<=3.+1e-10){if(e!=0.)return 3;continue;}
        double sum=0.;
        for(int step:{1,15,225}){
            double m=d[i];if(i/step%15)m=std::min(m,d[i-step]);if(i/step%15<14)m=std::min(m,d[i+step]);
            sum+=(d[i]-m)*(d[i]-m);
        }
        res=std::max(res,std::abs(sum-1));
    }
    std::cout<<" rounds "<<rounds<<" maxError "<<maxErr<<" rms "<<sqrt(rms/d.size())<<" residual "<<res<<std::endl;
    if(res>1e-10 || maxErr>1.) return 4;
}
