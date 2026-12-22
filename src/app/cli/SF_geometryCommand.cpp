/// @file SF_geometryCommand.cpp
/// @brief 解析 geometry 子命令，按指定次数及误差范围请求只读几何报告。
#include "SF_cli.h"
#include "app/application/SF_surfaceInspection.h"
#include <iostream>

namespace SF::CLI {
int geometryCommand(int argc,char* argv[]) {
    if (argc<3) throw std::invalid_argument("Usage: sonicSolver geometry FILE.stl [--degree N --tol LENGTH]");
    Application::SurfaceRequest r;
    int i=3;
    auto word=[&]()->std::string {
        if (i>=argc) throw std::invalid_argument("Missing geometry argument");
        return argv[i++];
    };
    auto number=[&]() {
        auto s=word();
        std::size_t n=0;
        double v=std::stod(s,&n);
        if (n!=s.size() || !std::isfinite(v)) throw std::invalid_argument("Invalid geometry number "+s);
        return v;
    };
    auto integer=[&]() {
        auto s=word();
        std::size_t n=0;
        int v=std::stoi(s,&n);
        if (n!=s.size() || v<0) throw std::invalid_argument("Invalid geometry integer "+s);
        return v;
    };
    auto point=[&]() {return Application::SurfaceRequest::Point{number(),number(),number()};};
    std::set<std::string> seen;
    while (i<argc) {
        auto key=word();
        if (!seen.insert(key).second) throw std::invalid_argument("Repeated option "+key);
        if (key=="--included-angle") r.includedAngle=number();
        else if (key=="--degree") {r.degree=integer(); Math::Geometry::requireDegree(r.degree);}
        else if (key=="--rings") r.rings=integer();
        else if (key=="--tol") r.tolerance=number();
        else if (key=="--plane-tol") r.planeTolerance=number();
        else if (key=="--normal-jump") r.normalJumpDegrees=number();
        else if (key=="--nearest") r.nearest=point();
        else if (key=="--segment") r.segment=std::array{point(),point()};
        else if (key=="--classify") r.classification=std::array{point(),point()};
        else if (key=="--fit") {
            r.primitive=word();
            r.region=integer();
            if (r.primitive=="cylinder") r.axis=point();
        } else throw std::invalid_argument("Unknown geometry option "+key);
    }
    if (!r.degree && (r.nearest || r.segment || r.classification || r.normalJumpDegrees
            || seen.count("--rings") || seen.count("--plane-tol")))
        throw std::invalid_argument("Surface reconstruction needs --degree 1..6");
    if ((r.degree || !r.primitive.empty()) && !(r.tolerance>0.))
        throw std::invalid_argument("Specify --tol in STL length units");
    std::cout<<Application::inspectSurface(argv[2],r);
    return 0;
}
} // namespace SF::CLI
