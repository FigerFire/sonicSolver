/// @file SF_immersedLinks.cpp
/// @brief 为固定速度压力模板登记分侧读点，核对几何可见性和流体邻接的一致性。

#include "SF_immersedLinks.h"
#include "core/field/SF_field.h"
#include "core/mesh/SF_dimension.h"
#include <string>

namespace SF::Boundary {

ImmersedLinks::ImmersedLinks(const Field& field,const std::vector<int>& cells,
        const std::vector<unsigned char>& exterior,FDM::IStencilBoundary& boundary,double mu,FDM::ViscousForm form,
        std::array<double,3> forceDensity)
    :boundary_(boundary),sides_(field.TotalSize()) {
    for(auto& node:sides_) for(auto& pair:node) pair.fill(noReader);
    const int g=field.NG();
    const int shape[]={field.NX(),field.NY(),field.NZ()};
    std::vector<unsigned char> active(field.TotalSize(),0);
    for(int cell:cells) active.at(cell)=1;
    // 全部物理外面保留原边界行。被物体截断的外边界需要联合定律。
    for(int k=g;k<g+shape[2];++k) for(int j=g;j<g+shape[1];++j) for(int i=g;i<g+shape[0];++i) {
        const int cell=field.getIdx(i,j,k);
        const int p[]={i,j,k};
        bool outer=false;
        for(int d=0;d<3;++d) if(Math::isDirectionActiveIndex(d))
            outer=outer || p[d]==g || p[d]==g+shape[d]-1;
        if(outer!=bool(exterior.at(cell)) || (outer && field.CellFlag(i,j,k)!=FLUID_CELL))
            throw std::invalid_argument("Immersed velocity-pressure support requires intact exterior planes and no interior boundary sets");
        // 开口面梯度也读取沿外边界的相邻点。薄壁可从两个流体节点间穿过。
        if(outer) for(int d=0;d<3;++d) if(Math::isDirectionActiveIndex(d) && p[d]+1<g+shape[d]) {
            const int target=field.getIdx(i+(d==0),j+(d==1),k+(d==2));
            if(exterior.at(target) && !boundary.visible(cell,target))
                throw std::invalid_argument("Immersed wall cuts exterior boundary link "+std::to_string(cell)+" -> "+std::to_string(target));
        }
    }
    const auto bind=[&](int cell,int to) {
        const int slot=boundary.bindSample(cell,to);
        if(slot < -1 || (exterior.at(to) && slot>=0) || (!exterior.at(to) && !active[to] && slot<0))
            throw std::invalid_argument("Unresolved immersed/exterior link "+std::to_string(cell)+" -> "+std::to_string(to));
        return slot;
    };
    for(int cell:cells) {
        int p[3];
        field.getIJK(cell,p[0],p[1],p[2]);
        for(int d=0;d<3;++d) if(Math::isDirectionActiveIndex(d)) for(int sign:{-1,1}) {
            p[d]+=sign;
            const int to=field.getIdx(p[0],p[1],p[2]);
            const int slot=bind(cell,to);
            auto& side=sides_[std::min(cell,to)][d][sign<0];
            side=-1;
            if(slot>=0) {
                side=static_cast<int>(walls_.size());
                auto& wall=walls_.emplace_back();
                wall.center=slot;
                for(auto& tangent:wall.tangent) tangent.fill(noReader);
                // 仅虚拟一端缺少自己的中心差分。所有额外射线都从真实流体读点出发。
                if(form==FDM::ViscousForm::DeviatoricStress) {
                    for(int t=0;t<3;++t) if(t!=d && Math::isDirectionActiveIndex(t)) for(int shift:{-1,1}) {
                        p[t]+=shift;
                        wall.tangent[t][shift>0]=bind(cell,field.getIdx(p[0],p[1],p[2]));
                        p[t]-=shift;
                    }
                }
            }
            p[d]-=sign;
        }
    }
    // 薄板两侧都是流体时，正反两次截交必须一致。
    for(int cell:cells) {
        int p[3];
        field.getIJK(cell,p[0],p[1],p[2]);
        for(int d=0;d<3;++d) if(Math::isDirectionActiveIndex(d)) {
            ++p[d];
            const int upper=field.getIdx(p[0],p[1],p[2]);
            --p[d];
            const auto& pair=sides_[cell][d];
            if(active[upper] && (pair[0]>=0)!=(pair[1]>=0))
                throw std::runtime_error("Asymmetric immersion on fluid link "+std::to_string(cell)+" -> "+std::to_string(upper));
        }
    }
    boundary.finishBinding(mu,forceDensity);
}
} // namespace SF::Boundary
