/// @file jets.cpp
/// @brief Isolate sphere position and Taylor coefficient errors on the cut stencils.
#include "stlWall.h"
#include "methods/math/geometry/SF_boundaryRepresentation.h"
int main() {
    std::cout<<std::setprecision(10)<<std::unitbuf;
    const auto exactSphere=AnalyticSurface::sphere({0,-R,0},R);
    for(double h:{.04,.02,.01,.005,.0025}) {
        const auto file="result/sphere-"+std::to_string(h)+".stl";
        surface(file,true,h);
        STL mesh;
        if(!mesh.loadSTLFiles({file},".")) throw std::runtime_error("Failed to load STL");
        constexpr double turn=0.5235987755982988;
        BoundaryRegions partition(mesh.topology(),turn);
        for(int r=1;r<=5;++r) {
            const int m=r+1;
            const double L=h*(r+3);
            BoundaryRepresentation fitted(mesh.topology(),partition,Reconstruction{m,std::max(3,m),0.,1.e-10*h,turn,{}});
            const Point first=h*Point{.23,.37,-.31};
            std::array<double,7> errors{};
            int count=0;
            for(int n=0;n<3;++n) for(int side:{-1,1}) {
                Index left{},right{};
                left[n]=side<0?-1:0;
                right[n]=left[n]+1;
                SF::Viscous::central6Face(n,{h,h,h},[&](int offset,int tangent,int shift){
                    Index target=left;
                    target[n]+=offset;
                    target[tangent]+=shift;
                    const Index reader=left[1]>=0 && offset<=0 ? left : right;
                    const auto point=[&](Index at){return first+h*Point{double(at[0]),double(at[1]),double(at[2])};};
                    if(target[1]<0) {
                        auto hits=fitted.intersections(point(reader),point(target));
                        if(hits.size()!=1) throw std::runtime_error("Ambiguous crossing");
                        const auto& at=hits[0].incident.at(0);
                        auto w=fitted.jet(at,point(reader),L,m);
                        auto ref=exactSphere.jet(at.point,point(reader),L,m);
                        errors[0]=std::max(errors[0],std::abs(at.point.y+.5*norm2(at.point)/R));
                        errors[1]=std::max(errors[1],L*norm(w.frame.y-ref.frame.y));
                        for(int d=2;d<=m;++d) for(int j=0;j<=d;++j)
                            errors[d]=std::max(errors[d],L*std::abs(w.graph[d-j][j]-ref.graph[d-j][j]));
                        ++count;
                    }
                    return ViscousSample{{},1.,1.,1.};
                });
            }
            std::cout<<"jet h "<<h<<" r "<<r<<" count "<<count<<" max";
            for(int i=0;i<=m;++i) std::cout<<" "<<errors[i];
            std::cout<<'\n';
        }
    }
}
