/// @file SF_boundary.cpp
/// @brief 物理边界共用的镜像索引与度量复制工具。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#include "SF_boundary.h"

namespace SF {
namespace Boundary {

namespace {
bool linearSymmetry(const FDM::BoundaryConfig& config,const std::string& patch) {
    const auto has=[&](const auto& conditions) {
        return std::any_of(conditions.begin(),conditions.end(),
            [&](const auto& c){return c.name==patch && c.type==SYMMETRY;});
    };
    return config.reconstructionFor(patch).method==FDM::ExteriorReconstruction::Method::Linear &&
           has(config.pressure) && has(config.velocity) && has(config.density) &&
           std::none_of(config.thermal.begin(),config.thermal.end(),
              [&](const auto& c){return c.name==patch && c.type!=ThermalBCType::Empty;});
}

} // namespace

void collectSideConditions(const Field& field,const FDM::BoundaryConfig& config,const std::string& own,
                           std::set<int>& occupied,std::map<int,std::array<int,3>>& symmetry,
                           bool includeSlipEndpoints) {
    std::set<std::string> claimedSymmetry;
    // Slip::bind 已核对零梯度、绝热、均匀几何及积分行支撑。只有该壁的端点留给给定态。
    std::set<std::string> slipWalls;
    if (includeSlipEndpoints && field.hasIntegratedSlipWall())
        for (const auto& bc:config.velocity)
            if (bc.type==SLIP_WALL &&
                config.reconstructionFor(bc.name).method==FDM::ExteriorReconstruction::Method::Linear)
                slipWalls.insert(bc.name);
    const auto claim=[&](const auto& conditions,auto empty) {
        for(const auto& bc:conditions) if(bc.type!=empty && bc.name!=own) {
            const auto& cells=field.getSet(bc.name);
            const bool slip=slipWalls.count(bc.name)!=0;
            if(!slip && !linearSymmetry(config,bc.name)) {
                occupied.insert(cells.begin(),cells.end());
                continue;
            }
            if(!claimedSymmetry.insert(bc.name).second) continue;
            const int axis=Geometry::activeBoundaryAxisForSet(field,bc.name);
            if(axis<0 || Geometry::axisSize(field,axis)<=field.NG())
                throw std::invalid_argument(bc.name+": insufficient symmetry support");
            for(int cell:cells) {
                int i,j,k;field.getIJK(cell,i,j,k);
                if(!Geometry::isPhysicalPoint(field,i,j,k)) continue;
                if(slip && field.slipWallNormal(i,j,k)) {
                    occupied.insert(cell);
                    continue;
                }
                symmetry[cell][axis]=std::array<int,3>{i,j,k}[axis]==field.NG()?-1:1;
            }
        }
    };
    claim(config.pressure,EMPTY);claim(config.density,EMPTY);claim(config.velocity,EMPTY);
    claim(config.thermal,ThermalBCType::Empty);
}

// Central6 reads mixed derivatives in the edge halo. Reflect the completed
// open-face extension only after all of its tangential neighbours exist.
void publishSymmetryEdges(Field& field,const std::array<int,3>& at,int axis,int sign,
                          const std::array<int,3>& symmetry) {
    for(int t=0;t<3;++t) if(symmetry[t]) {
        const int normal=field.stateModel()->momentumIndex(t);
        for(int l=0;l<=field.NG();++l) {
            auto p=at;
            p[axis]+=l*sign;
            for(int k=1;k<=field.NG();++k) {
                auto from=p,to=p;
                from[t]-=symmetry[t]*k;
                to[t]+=symmetry[t]*k;
                for(int v=0;v<5;++v) field(to[0],to[1],to[2],v)=
                    (v==normal?-1.:1.)*field(from[0],from[1],from[2],v);
            }
        }
    }
}


void copyMetrics(Field& field, int i, int j, int k,
                 int ii, int jj, int kk) {
    field.XiX(i, j, k) = field.XiX(ii, jj, kk);
    field.XiY(i, j, k) = field.XiY(ii, jj, kk);
    field.XiZ(i, j, k) = field.XiZ(ii, jj, kk);
    field.EtX(i, j, k) = field.EtX(ii, jj, kk);
    field.EtY(i, j, k) = field.EtY(ii, jj, kk);
    field.EtZ(i, j, k) = field.EtZ(ii, jj, kk);
    field.ZeX(i, j, k) = field.ZeX(ii, jj, kk);
    field.ZeY(i, j, k) = field.ZeY(ii, jj, kk);
    field.ZeZ(i, j, k) = field.ZeZ(ii, jj, kk);
    field.Jac(i, j, k) = field.Jac(ii, jj, kk);
}

void getMirrorIJK(int i, int j, int k,
                  int ng, int nx, int ny, int nz,
                  int& ii, int& jj, int& kk) {
    ii = i;
    jj = j;
    kk = k;
    if (i < ng) ii = 2 * ng - 1 - i;
    else if (i >= nx + ng) ii = 2 * (nx + ng) - 1 - i;
    if (j < ng) jj = 2 * ng - 1 - j;
    else if (j >= ny + ng) jj = 2 * (ny + ng) - 1 - j;
    if (k < ng) kk = 2 * ng - 1 - k;
    else if (k >= nz + ng) kk = 2 * (nz + ng) - 1 - k;
}

} // namespace Boundary
} // namespace SF
