/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_laplacian.h
/// @brief 在既有对流候选上扣除牛顿应力、应力功和热流，形成规范有向总通量。
/// @details 方向槽和面工作区共用一次求值。周期与分区 COPY 由上层统一执行，随后才允许计算散度。

#include "SF_field.h"
#include "core/residual/SF_residual.h"
#include "SF_transportModel.h"
#include "methods/numerics/structured/SF_structured.h"
#include "SF_viscous.h"
#include "SF_viscousCentral6.h"
#include "solver/discretization/convection/SF_facePlan.h"

#include <cstdlib>
#include <string>

namespace SF {

/// @brief 在均匀笛卡尔网格求六阶黏性面通量。分侧的壁面牵引单独累加入对应单元的边界项。
/// @param[in] plan 可选壁面支撑，虚拟样本须已从本阶段 Q 发布。
/// @param[in,out] residual 已有的方向槽和边界残差，借用至本次调用结束。
/// @param[out] faces 有向总面通量的存储。独立单块残差测量可省略。
inline void subtractCentral6(Field& field,Residual& residual,const Viscous::TransportProperties& tr,
                             const Flux::FacePlan* plan=nullptr,FluxField* faces=nullptr) {
    const bool sided=plan && plan->boundary;
    if (sided && (!field.hasStateModel() || tr.transportModel))
        throw std::runtime_error("Side-specific CENTRAL6 requires molecular transport from a bound state model");
    const int g=field.NG();
    if(g<3)throw std::runtime_error("CENTRAL6 needs three viscous ghost layers");
    std::array<double,3> h{};
    const auto xyz=[&](int i,int j,int k){return Vector3(field.X(i,j,k),field.Y(i,j,k),field.Z(i,j,k));};
    const auto origin=xyz(g,g,g);
    for(int n=0;n<3;++n)if(Math::isDirectionActiveIndex(n)) {
        h[n]=plan && plan->cartesianSpacing ? (*plan->cartesianSpacing)[n]
            : xyz(g+(n==0),g+(n==1),g+(n==2))[n]-origin[n];
        if(!(h[n]>0.) || !std::isfinite(h[n]))throw std::runtime_error("CENTRAL6 requires positive Cartesian spacing");
    }
    std::array<int,3> m{RU,RV,RW};
    if (field.hasStateModel()) for (int c=0;c<3;++c) m[c]=field.stateModel()->momentumIndex(c);
    const int e=field.hasStateModel()?field.stateModel()->energyIndex():E;
    std::vector<double> flux(field.NVar(),0.);
    for(int n=0;n<3;++n)if(h[n]>0.) {
        const auto dir=static_cast<Math::Dir>(n);
        const int shape[]={field.NX(),field.NY(),field.NZ()};
        const int t=(n+1)%3,u=(n+2)%3;
        const auto visit=[&](int i,int j,int k,Viscous::Central6Line& line) {
            if(!Math::shouldCalculateFaceFlux(field,dir,i,j,k))return;
            // 计算顺序改为沿法线滑动。分侧计划的面号仍按原来的 i 最快、低端外面为零编号。
            std::size_t idx=0;
            if(sided) {
                idx=(i-g+(n==0))+static_cast<std::size_t>(shape[0]+(n==0))*
                    ((j-g+(n==1))+static_cast<std::size_t>(shape[1]+(n==1))*(k-g+(n==2)));
                if(plan->directions[n].at(idx)==Flux::FaceOperation::Zero)return;
            }
            const auto* side=sided ? plan->side(n,idx) : nullptr;
            int at[]={i,j,k};
            if(at[n]>=g && !(plan && plan->cartesianSpacing)) {
                const auto x=xyz(i,j,k);
                const double expected=origin[n]+(at[n]-g)*h[n];
                if(!std::isfinite(x[n]) || std::abs(x[n]-expected)>1.e-10*h[n])
                    throw std::runtime_error("CENTRAL6 requires uniform Cartesian axes");
            }
            double area[4];
            Math::faceMetrics(field,i,j,k,dir,area);
            const auto evaluate=[&](const Flux::StencilSide* support) {
                const auto read=[&](int offset,int tangent,int shift){
                    if (support) if (const auto* virtualQ=support->read(*plan->boundary,plan->support,offset,shift,
                            shift && plan->support.tangentCount==2 && tangent==(n+2)%3 ? 1 : 0)) {
                        const auto q=field.stateModel()->close(virtualQ,field.NVar());
                        if (q.dynamicViscosity!=tr.mu || !(q.thermalConductivity>0.) || !std::isfinite(q.thermalConductivity))
                            throw std::runtime_error("Invalid molecular transport at virtual CENTRAL6 sample");
                        return Viscous::ViscousSample{{q.velocity[0],q.velocity[1],q.velocity[2]},
                                                      q.temperature,q.dynamicViscosity,q.thermalConductivity};
                    }
                    int a[]={i,j,k};
                    a[n]+=offset;
                    a[tangent]+=shift;
                    const auto q=Viscous::primitiveAt(field,a[0],a[1],a[2],tr);
                    // 横移点只求速度导数，不读取未请求的棱角 μ_t。完整端点才求有效系数。
                    if(shift)return Viscous::ViscousSample{{q.u,q.v,q.w},q.T,tr.mu,q.thermalConductivity};
                    const double mu=Viscous::dynamicViscosityAt(field,a[0],a[1],a[2],tr);
                    const double conductivity=Viscous::thermalConductivityAt(field,a[0],a[1],a[2],tr,q);
                    return Viscous::ViscousSample{{q.u,q.v,q.w},q.T,mu,conductivity};
                };
                if(sided)return Viscous::central6Face(n,h,read);
                return line.face(at[n],n,h,read);
            };
            const bool split=side && side->split;
            for (int s=0;s<(split?2:1);++s) {
                const auto f=evaluate(side ? side+s : nullptr);
                int p[]={i,j,k};
                p[n]+=s;
                for (int c=0;c<4;++c) {
                    const double value=f[c]*area[n];
                    if (!std::isfinite(value)) throw std::runtime_error("Non-finite CENTRAL6 viscous flux");
                    const int variable=c==3?e:m[c];
                    if (split) residual.addBoundaryFlux(p[0],p[1],p[2],variable,s==0 ? -value : value);
                    else flux[variable]=value;
                }
            }
            if (!split) Viscous::subtractFlux(field,residual,i,j,k,dir,flux,faces);
        };
        for(int b=g;b<g+shape[u];++b)for(int a=g;a<g+shape[t];++a) {
            Viscous::Central6Line line;
            int at[3];
            at[t]=a;at[u]=b;
            for(at[n]=g-1;at[n]<g+shape[n];++at[n])visit(at[0],at[1],at[2],line);
        }
    }
}

/// @brief 将已编译的扩散算子贡献到同一套有向面，禁止用其它阶数替代缺少支撑的模板。
/// @param[in,out] faces 上一算子生成的对流候选，返回为尚未 COPY 的规范总通量。
/// @param[in,out] residual 方向槽与边界项，尚未做共享面 COPY 和全局自由度 SUM。
/// @param[in] tr 动力黏度 [Pa s]、Pr、热物性和已准备的闭合读取接口。
inline void laplacianDispatch(Field& field, FluxField& faces, Residual& residual,
                              const FDM::TermRecipe& recipe, const Viscous::TransportProperties& tr,
                              const Flux::FacePlan* plan) {
    using Scheme=FDM::ViscousScheme;
    const auto scheme=recipe.diffusion();
    if(scheme==Scheme::Central6) {
        subtractCentral6(field,residual,tr,plan,&faces);
        return;
    }
    if(scheme!=Scheme::Central2 && scheme!=Scheme::Central4)
        throw std::invalid_argument("No face stencil selected for conservative diffusion");
    const bool fourth=scheme==Scheme::Central4;
    // 物理边界外的半面还要在外端点再求一次中心导数。
    if(recipe.haloWidth()!=recipe.conservativeFaceDiffusion().haloWidth() || field.NG()<recipe.haloWidth())
        throw std::runtime_error("Conservative diffusion needs the complete bound endpoint-gradient stencil");
    Viscous::computeCentralViscousRHS(field,faces,residual,
        fourth?Viscous::CentralOrder::FOURTH:Viscous::CentralOrder::SECOND,tr);
}

} // namespace SF
