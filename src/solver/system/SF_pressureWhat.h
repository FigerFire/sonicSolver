/// @file
/// @brief 定义速度及守恒形式下的压力约束和通量发布数学关系。
///
/// @par 接口约定
/// 此处描述数学关系或其算子。符号和算子携带形状与量纲；得到表达式不等于已选择空间格式或求解顺序。

#pragma once

/// @brief 压力约束及发布关系的 typed WHAT。作用域和顺序由压力组合调用方提供。

#include "core/system/SF_formula.h"

#include <utility>

namespace SF::System {
namespace PressureMathematics {
inline Math::Signature signature(std::string_view name,bool conservative=false) {
    if(name=="rho")return Math::signature(0,{1,-3,0,0,0,0,0});
    if(name=="U")return Math::signature(1,{0,1,-1,0,0,0,0});
    if(name=="rhoU")return Math::signature(1,{1,-2,-1,0,0,0,0});
    if(name=="rhoE" || name=="p" || name=="deltaP")return Math::signature(0,{1,-1,-2,0,0,0,0});
    if(name=="soundSpeed")return Math::signature(0,{0,1,-1,0,0,0,0});
    if(name=="dt")return Math::signature(0,{0,0,1,0,0,0,0});
    if(name=="momentumRelaxation" || name=="pressureRelaxation" || name=="fluxValidity" || name=="converged")return Math::signature(0,{});
    if(name=="rAU" || name=="faceResponse")return Math::signature(0,{-1,3,1,0,0,0,0});
    if(name=="phi" || name=="correctedFlux")return Math::signature(0,{0,3,-1,0,0,0,0});
    if(name=="iterate" || name=="laggedIterate")return conservative
        ? Math::product({signature("rho"),signature("rhoU"),signature("rhoE")})
        : Math::product({signature("U"),signature("p"),signature("phi")});
    throw std::runtime_error("Unknown pressure mathematical symbol: "+std::string(name));
}
inline FormulaExpr symbol(const std::string& id,bool conservative=false) {return FormulaExpr::symbol(id,signature(id,conservative));}
inline FormulaExpr op(std::string_view name,std::vector<FormulaExpr> args,std::string occurrence={}) {
    using S=Math::Signature;
    static const Math::OperatorRule rules[]={
        {"faceAverage",[](const std::vector<S>& a){if(a.size()!=1 || a[0].rank)throw std::runtime_error("Face average requires scalar");return a[0];}},
        {"faceVolumeDivergence",[](const std::vector<S>& a){if(a.size()!=1)throw std::runtime_error("Face divergence needs one volume rate");Math::requireCompatible(a[0],signature("phi"),"face rate");return Math::signature(0,{0,0,-1,0,0,0,0});}},
        {"pressureFlux",[](const std::vector<S>& a){if(a.size()!=2)throw std::runtime_error("Pressure flux needs response/p");Math::requireCompatible(a[0],signature("faceResponse"),"pressure response");Math::requireCompatible(a[1],signature("deltaP"),"pressure flux");return signature("phi");}},
        {"invalidateDerivedFlux",[](const std::vector<S>& a){if(a.size()!=1)throw std::runtime_error("Flux invalidation needs momentum");Math::requireCompatible(a[0],signature("rhoU"),"flux invalidation");return signature("fluxValidity");}},
        {"totalEnergyFromPressure",[](const std::vector<S>& a){if(a.size()!=3)throw std::runtime_error("Energy closure needs rho/rhoU/p");for(unsigned i=0;i<3;++i)Math::requireCompatible(a[i],signature(i==0?"rho":i==1?"rhoU":"p"),"energy closure");return signature("rhoE");}},
        {"relax",[](const std::vector<S>& a){if(a.size()!=2 || !a[0].tupleSize)throw std::runtime_error("Relaxation requires typed iterate products");Math::requireCompatible(a[0],a[1],"relax");return a[0];}},
        {"residualConvergence",[](const std::vector<S>& a){if(a.size()!=2 || !a[0].tupleSize)throw std::runtime_error("Convergence requires typed iterate products");Math::requireCompatible(a[0],a[1],"convergence");return signature("converged");}},
        {"consistentFlux",[](const std::vector<S>& a){if(a.size()!=2)throw std::runtime_error("Flux consistency needs velocity/momentum and pressure");Math::requireCompatible(a[1],signature("p"),"flux pressure");if(Math::compatible(a[0],signature("U")))return signature("phi");Math::requireCompatible(a[0],signature("rhoU"),"flux momentum");return signature("fluxValidity");}}
    };
    for(const auto& r:rules)if(name==r.id)return FormulaExpr::op(r,std::move(args),std::move(occurrence));
    throw std::runtime_error("Unknown pressure mathematical relation: "+std::string(name));
}
}

/// @brief 固定速度压力实现可消费的各关系，保持各自稳定方程 ID。
const std::vector<Equation>& velocityPressureRelations();
/// @brief 守恒压力实现可消费的各关系。
const std::vector<Equation>& conservativePressureRelations();
/// @brief 固定速度压力方法按所注册的数学关系 ID 检查完整 AST 与扩展规则。
void requirePressureRelation(const Equation&,std::string_view relation);

} // namespace SF::System
