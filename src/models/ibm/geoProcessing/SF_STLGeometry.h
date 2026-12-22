/// @file SF_STLGeometry.h
/// @brief STL 读取、三角形查询、内外分类和最近点几何工具。
///
/// @par 接口约定
/// 壁面锚点、法向、镜像点和有符号距离含义不同。拟合局部坐标时同时使用锚点及其法向，不能把切平面距离当作一般曲面的真实距离。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

#include "core/interfaces/SF_log.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "methods/math/geometry/SF_triangleSurface.h"
namespace SF::IBM::GeoProcessing {
using Math::Geometry::Point;
using Math::Geometry::Triangle;
using Math::Geometry::SDFResult;
using Math::Geometry::WatertightReport;
using Math::Geometry::dot;
using Math::Geometry::cross;
using Math::Geometry::norm2;
using Math::Geometry::norm;
using Math::Geometry::normalize;

class STLGeometry : public Math::Geometry::TriangleSurface {
public:
    /// @brief 将完整闭合母体扩展到查询带。相邻副本相差一个节距，最近像的轴向偏差不超过半节距。
    void extendPeriod(int axis,double lower,double period) {
        if(!watertight()) throw std::invalid_argument("Periodic IBM needs a closed, uncut STL");
        double lo=std::numeric_limits<double>::infinity(),hi=-lo;
        for(const auto& tri:triangles()) for(auto p:tri.v) {
            double x=axis==0?p.x:axis==1?p.y:p.z;
            lo=std::min(lo,x);hi=std::max(hi,x);
        }
        const double start=std::ceil((lower-hi)/period-.5);
        const double end=std::floor((lower-lo)/period+1.5);
        if(!std::isfinite(start) || !std::isfinite(end) || start> end ||
           start<std::numeric_limits<int>::min() || end>=std::numeric_limits<int>::max())
            throw std::invalid_argument("Invalid periodic image range");
        std::vector<Triangle> expanded;
        for(int r=int(start);r<=int(end);++r) for(auto tri:triangles()) {
            for(auto& p:tri.v) (axis==0?p.x:axis==1?p.y:p.z)+=r*period;
            expanded.push_back(tri);
        }
        Math::Geometry::TriangleSurface::operator=(Math::Geometry::TriangleSurface(std::move(expanded)));
        if(!watertight()) throw std::invalid_argument("Invalid periodic image topology");
        broadcast("Periodic STL copies including reference: ",int(end-start+1));
    }

    /// @brief 所有文件读入并完成拓扑检查后一次替换旧几何。失败不发布部分网格。
    bool loadSTLFiles(const std::vector<std::string>& files, const std::string& caseDir) {
        std::vector<Triangle> triangles_;
        bool ok = true;
        for (const auto& file : files) {
            std::string path = resolvePath(file, caseDir);
            const auto before=triangles_.size();
            bool loaded = loadASCIISTL(path,triangles_);
            if (!loaded) {
                triangles_.resize(before);
                loaded=loadBinarySTL(path,triangles_);
            }
            ok = ok && loaded;
            if (!loaded) broadcast("IBM warning: failed to read STL ", path);
        }
        if (!ok || triangles_.empty()) return false;
        Math::Geometry::TriangleSurface::operator=(Math::Geometry::TriangleSurface(std::move(triangles_)));
        std::ostringstream message;
        message<<triangles().size()<<" triangle(s), watertight="<<(watertight()?"true":"false")
               <<", normals="<<(normalsOutward()?"outward":"inward");
        broadcast("IBM STL loaded: ",message.str());
        return true;
    }
private:
    static std::string resolvePath(const std::string& file, const std::string& caseDir) {
        if (!file.empty() && (file[0] == '/' || file[0] == '\\')) return file;
        return caseDir + "/" + file;
    }

    static bool loadASCIISTL(const std::string& path,std::vector<Triangle>& triangles_) {
        std::ifstream in(path);
        if (!in) return false;

        std::string first;
        std::getline(in, first);
        if (first.find("solid") == std::string::npos) return false;
        in.clear();
        in.seekg(0);

        std::string word;
        std::size_t before = triangles_.size();
        while (in >> word) {
            if (word != "facet") continue;
            Triangle tri;
            std::string normalWord;
            in >> normalWord >> tri.normal.x >> tri.normal.y >> tri.normal.z;
            in >> word >> word;
            for (int v = 0; v < 3; ++v) in >> word >> tri.v[v].x >> tri.v[v].y >> tri.v[v].z;
            in >> word;
            in >> word;
            if (!in) return false;
            normalizeTriangle(tri);
            triangles_.push_back(tri);
        }
        return triangles_.size() > before;
    }

    static bool loadBinarySTL(const std::string& path,std::vector<Triangle>& triangles_) {
        std::ifstream in(path, std::ios::binary);
        if (!in) return false;

        char header[80];
        uint32_t count = 0;
        in.read(header, 80);
        in.read(reinterpret_cast<char*>(&count), sizeof(uint32_t));
        if (!in || count == 0) return false;

        std::size_t before = triangles_.size();
        for (uint32_t n = 0; n < count; ++n) {
            float data[12];
            uint16_t attr = 0;
            in.read(reinterpret_cast<char*>(data), sizeof(data));
            in.read(reinterpret_cast<char*>(&attr), sizeof(attr));
            if (!in) return false;

            Triangle tri;
            tri.normal = {data[0], data[1], data[2]};
            tri.v[0] = {data[3], data[4], data[5]};
            tri.v[1] = {data[6], data[7], data[8]};
            tri.v[2] = {data[9], data[10], data[11]};
            if (!in) return false;
            normalizeTriangle(tri);
            triangles_.push_back(tri);
        }
        return triangles_.size() > before;
    }

    static void normalizeTriangle(Triangle& tri) {
        Point geomN = normalize(cross(tri.v[1] - tri.v[0], tri.v[2] - tri.v[0]));
        tri.normal = (norm2(tri.normal) < 1e-24) ? geomN : normalize(tri.normal);
        if (dot(tri.normal, geomN) < 0.0) tri.normal = -1.0 * tri.normal;
    }

};
} // namespace SF::IBM::GeoProcessing
