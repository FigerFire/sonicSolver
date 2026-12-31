/// @file SF_sourceContribution.cpp
/// @brief 按实际 WHAT 的平衡类型追加重力、旋转力、功和壁热，复核变换后的项。

#include "SF_sourceContribution.h"
#include "gravity/SF_uniformGravity.h"
#include <algorithm>
#include <array>
#include <stdexcept>
#include <string_view>

namespace SF::Physics::SourceContribution {
namespace {
using Balance=System::SourceBalance;
using E=System::FormulaExpr;
struct Source {
    FDM::SourceKind kind;
    const char* model;
    const char* power;

    const char* term(Balance balance) const {
        switch(balance) {
        case Balance::TotalEnergy:return power;
        // h_k 通过 h(T) 反算温度，不含动能。体力的机械功只由分相动量承接。
        case Balance::PhaseEnthalpy:return kind==FDM::SourceKind::WallHeat?power:nullptr;
        case Balance::Velocity:case Balance::Momentum:case Balance::PhaseMomentum:
            return kind==FDM::SourceKind::WallHeat?nullptr:model;
        case Balance::CarrierMomentum:return kind==FDM::SourceKind::Gravity?model:nullptr;
        case Balance::None:return nullptr;
        }
        throw std::invalid_argument("Unknown physical source balance");
    }
};
constexpr std::array<Source,3> models{{
    {FDM::SourceKind::Gravity,"gravity","gravityWork"},
    {FDM::SourceKind::MRF,"MRF","MRFWork"},
    {FDM::SourceKind::WallHeat,"wallHeat","wallHeat"}
}};

void check(const System::Equation& equation,const Source& model,const char* expected) {
    // 仅本模型产生的具名 occurrence 属于本契约。普通 source(field) 等仍由自己的提供者核对。
    int count=0;
    const auto visit=[&](const auto& self,const E& node,bool additive)->void {
        const auto& id=node.occurrence();
        if(id==model.model || id==model.power) {
            const bool correct=equation.sourceBalance==Balance::CarrierMomentum
                ?System::sameFormulaExpression(node,Gravity::carrierSource())
                :node.operation()==Math::Op::Source && node.arguments().size()==1
                    && node.arguments()[0].kind()==E::Kind::Symbol && node.arguments()[0].name()==id;
            if(!expected || id!=expected || !additive || !correct)
                throw std::runtime_error(equation.id+" / "+id+": incompatible source role, position or expression");
            ++count;
        }
        for(std::size_t i=0;i<node.arguments().size();++i)
            self(self,node.arguments()[i],additive &&
                (node.kind()==E::Kind::Add || (node.kind()==E::Kind::Subtract && i==0)));
    };
    visit(visit,equation.lhs,false);
    visit(visit,equation.rhs,true);
    if(expected && count!=1)
        throw std::runtime_error(equation.id+" requires exactly one positive source("+expected+")");
}
} // namespace

void contribute(System::SystemContribution& system,const FDM::SourceConfig& config,
                const System::EquationRegistry& equations) {
    for(const auto kind:config.enabled) {
        const auto item=std::find_if(models.begin(),models.end(),[&](const auto& m){return m.kind==kind;});
        if(item==models.end())throw std::runtime_error("No equation contribution registered for selected source");
        system.recordContribution(std::string("model.")+item->model,
            std::string(item->model)+" equation source contribution");
        bool applied=false;
        for(const auto& equation:equations.entries()) {
            const char* symbol=item->term(equation.sourceBalance);
            if(!symbol)continue;
            if(equation.sourceBalance==Balance::CarrierMomentum) {
                if(config.gravity.size()!=1 || config.gravity.front().zone!="all")
                    throw std::invalid_argument(equation.id+": carrier gravity needs one global acceleration");
                system.appendTerm(equation.id,Gravity::carrierSource());
            } else system.appendTerm(equation.id,E::op(Math::Op::Source,{E::symbol(symbol,equation.lhs.signature())},symbol));
            applied=true;
        }
        if(!applied)throw std::runtime_error(std::string(item->model)+
            ": no compatible WHAT sourceBalance. Declare the receiving balance in the equation.");
    }
}

void validate(const FDM::SourceConfig& config,const System::EquationRegistry& equations) {
    for(const auto& model:models) {
        if(std::find(config.enabled.begin(),config.enabled.end(),model.kind)==config.enabled.end())continue;
        bool consumed=false;
        for(const auto& equation:equations.entries()) {
            const char* symbol=model.term(equation.sourceBalance);
            check(equation,model,symbol);
            consumed|=symbol!=nullptr;
        }
        if(!consumed)throw std::runtime_error(std::string(model.model)+": mathematical transformation removed all source balances");
    }
}
} // namespace SF::Physics::SourceContribution
