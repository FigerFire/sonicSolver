#pragma once
/// @file SF_electrodeEquations.h
/// @brief 外向电流、接触层电压与耗散、入域产气质量通量及外向法速。仅声明 WHAT 与面 STATE。
#include "core/config/types/SF_electric.h"
#include "core/config/types/SF_immiscible.h"
#include "core/system/SF_systemContribution.h"

namespace SF::Physics::Electric {

inline Math::Signature potentialUnits(){return Math::signature(0,{1,2,-3,0,0,-1,0});}

/// @brief 规范面正轴电流密度 [A/m²]。电荷投影产生唯一的面值，定流端由外向电流给出该方向分量。
inline System::FormulaExpr orientedCurrent() {
    return System::FormulaExpr::symbol("orientedCurrent",Math::signature(0,{0,-2,0,0,0,1,0}));
}

/// @brief 接触层和产气共用同一个外向电流标量 [A/m²]，由电荷方程声明一次。
inline System::FormulaExpr outwardCurrent(const std::string& side) {
    return System::FormulaExpr::symbol("jOut_"+side,Math::signature(0,{0,-2,0,0,0,1,0}));
}

/// @brief 在组合贡献 c 中登记逐侧的规范面标量。常数只取本侧值，非常量取同一代面工作量。
/// @details 储存由求解电势或处理入口的操作管理，消元量无需复制到格心或重启列。
inline void faceScalar(System::SystemContribution& c,const System::FormulaExpr& variable,
                       std::optional<double> fixed,std::vector<std::string> dependencies={}) {
    using namespace System;
    StateSymbol field;
    field.id=field.name=variable.name();
    field.signature=variable.signature();
    field.location=VariableLocation::EulerianFace;
    field.ownership=OwnershipKind::CanonicalFace;
    field.role=StateRole::Derived;
    field.constantValue=fixed;
    field.dependencies=std::move(dependencies);
    field.storageBinding=StorageBinding::SpecializedExecutor;
    field.runtimeStorageRequired=field.outputEligible=field.initializationRequired=
        field.boundaryRequired=field.restartEligible=false;
    c.addState(std::move(field));
}

/// @brief 静止电极的接触层。法向由导体指向外电路，正电流对应导体表面电势较高。
/// @details surface 是半格消元的导体侧电势迹，terminal 是外端电势。零给定电流可直接
///          施加齐次通量，在绝缘格旁不能反推端电势。正面比电阻的发热单独按面积积分。
struct ElectricContact {
    using Symbol=System::FormulaExpr;
    std::string side;
    Symbol current,surface,terminal,resistance,loss;
    int exterior;
    explicit ElectricContact(std::size_t i):side(FDM::InterfacePatch::sides.at(i)),
        current(outwardCurrent(side)),surface(Symbol::symbol("surfacePotential_"+side,potentialUnits())),
        terminal(Symbol::symbol("terminalPotential_"+side,potentialUnits())),
        resistance(Symbol::symbol("contactResistance_"+side,Math::signature(0,{1,4,-3,0,0,-2,0}))),
        loss(Symbol::symbol("contactHeating_"+side,Math::signature(0,{1,0,-3,0,0,0,0}))),exterior(i%2?1:-1) {}

    std::string normalId() const {return "electrodeCurrent_"+side;}
    /// @return 正轴电流与电极外向迹之间的关系。定流端反解正轴分量，定势端读已投影的面。
    System::Equation normal() const {return {normalId(),current,Symbol::constantValue(exterior)*orientedCurrent()};}
    std::string jumpId() const {return "electrodeJump_"+side;}
    std::string lossId() const {return "contactDissipation_"+side;}
    /// @return 面电势跳跃 [V]。定势时与导体电流联立消元，定非零电流时求端电势。
    System::Equation jump() const {return {jumpId(),surface-terminal,resistance*current};}
    /// @return 单位电极面积耗散 [W/m²]。只计入端子功率闭合，不属于导体体热源。
    System::Equation dissipation() const {return {lossId(),loss,(resistance*current)*current};}
};

/// @brief 追加电极接触关系及其面状态。给定电流或端电势只出现一次，产气关系借用电流。
/// @param[in] drivers 当前欧姆定律声明的依赖，包含实际使用的动生速度与磁场版本。
inline void electricContacts(System::SystemContribution& c,const FDM::ElectricInput& input,
                             const std::vector<std::string>& drivers) {
    faceScalar(c,orientedCurrent(),std::nullopt,drivers);
    for(std::size_t i=0;i<input.potential.size();++i) {
        const auto voltage=input.potential[i],current=input.normalCurrent[i];
        if(!voltage && !current)continue;
        if(voltage && current)throw std::invalid_argument("An electrode cannot prescribe both terminal voltage and current");
        const ElectricContact face(i);
        const double r=input.contactResistance?input.contactResistance->at(i):0.;
        faceScalar(c,face.resistance,r);
        if(current)faceScalar(c,face.current,current);
        else faceScalar(c,face.current,std::nullopt,{orientedCurrent().name(),face.terminal.name(),face.resistance.name()});
        c.addEquation(face.normal());
        if(voltage || (current && *current!=0.)) {
            auto inputs=drivers;
            inputs.push_back(face.current.name());
            faceScalar(c,face.surface,std::nullopt,std::move(inputs));
            if(voltage)faceScalar(c,face.terminal,voltage);
            else faceScalar(c,face.terminal,std::nullopt,
                {face.surface.name(),face.resistance.name(),face.current.name()});
            c.addEquation(face.jump());
        }
        if(r>0.) {
            faceScalar(c,face.loss,std::nullopt,{face.resistance.name(),face.current.name()});
            c.addEquation(face.dissipation());
        }
    }
}

/// @brief 同一端子的产气、可选面暂存、释放和入流。生成器和数值方法共用此数学声明，实例不持有场值。
/// @details jOut、uOut 沿流体外法向为正。gasMassIn 向内为正，单位 kg/(m² s)。
///          单元中心 J 的对面均值不能替代 jOut。这里没有域内气体源项或液相反应。
struct GasElectrode {
    using Symbol=System::FormulaExpr;
    std::string side;
    Symbol current,rate,speed,density,sign;
    static Math::Signature massYield(){return Math::signature(0,{1,0,-1,0,0,-1,0});}
    static Math::Signature molar(){return Math::signature(0,{1,0,0,0,-1,0,0});}
    static Math::Signature faraday(){return Math::signature(0,{0,0,1,0,-1,1,0});}

    explicit GasElectrode(std::size_t i):side(FDM::InterfacePatch::sides.at(i)),
        current(outwardCurrent(side)),
        rate(Symbol::symbol("gasMassIn_"+side,Math::signature(0,{1,-2,-1,0,0,0,0}))),
        speed(Symbol::symbol("uOut_"+side,Math::signature(0,{0,1,-1,0,0,0,0}))),
        density(Symbol::symbol("gasDensity",Math::signature(0,{1,-3,0,0,0,0,0}))),
        sign(Symbol::symbol("reactionSign_"+side,Math::signature(0,{}))) {}

    /// @return 面物性符号，复用同一侧名与量纲。不按磁场或压力算法推断材料。
    Symbol material(const char* parameter,Math::Signature units) const {
        return Symbol::symbol(parameter+std::string("_")+side,units);
    }
    std::string productionId() const {return "gasProduction_"+side;}
    std::string deliveryId() const {return "gasInjection_"+side;}
    std::string storageId() const {return "surfaceGasBalance_"+side;}
    std::string releaseId() const {return "surfaceGasRelease_"+side;}
    Symbol generated() const {return material("gasMassGenerated",rate.signature());}
    Symbol inventory() const {return material("surfaceGas",Math::signature(0,{1,-2,0,0,0,0,0}));}
    Symbol initial() const {return material("initialSurfaceGas",inventory().signature());}
    Symbol residence() const {return material("residenceTime",Math::signature(0,{0,0,1,0,0,0,0}));}
    /// @return 面库存守恒 [kg/(m² s)]。生成先到表面，只有释放量进入流体。
    System::Equation balance() const {
        return {storageId(),Symbol::op(Math::Op::Ddt,{inventory()}),generated()-rate};
    }
    /// @return 局部一阶释放律。无切向输运，正时间常数由本端子提供。
    System::Equation release() const {return {releaseId(),rate,inventory()/residence()};}
    /// @return 质量产率由实测给定，或由一摩尔产物的电荷消耗与电流效率给出。
    System::Equation production(bool stoichiometric,bool stored) const {
        const auto yield=stoichiometric?
            (material("currentEfficiency",Math::signature(0,{}))*material("molarMass",molar()))/
            (material("electrons",Math::signature(0,{}))*material("faradayConstant",faraday())):
            material("gasMassPerCharge",massYield());
        return {productionId(),stored?generated():rate,(sign*yield)*current};
    }
    /// @return 左端是外向气体质量通量。此端子只进纯气，故 rho_g u_out = -m_in。
    System::Equation delivery() const {
        return {deliveryId(),density*speed,-rate};
    }
};

/// @brief 每个激活端子贡献产气和速度方程，选择暂存时再登记面密度及其守恒和释放律。
/// @param[in] phases 载流相物性与明确的产率输入，按 side 下标取物理端子。
/// @param[in] side 同一电荷方程已登记外向电流迹的物理侧号。
/// @return 组合贡献。只读输入，不分配物理数组，不安排全局时钟。
inline System::SystemContribution gasElectrode(const FDM::ImmiscibleInput& phases,
                                               std::size_t side) {
    using namespace System;
    const auto& input=phases.boundary.at(side).faradaic.value();
    const GasElectrode face(side);
    SystemContribution c;
    c.recordContribution("boundary.faradaicInlet","local electrochemical gas supply, pure gas and zero tangent",face.side);
    faceScalar(c,face.sign,input.cathodic?1.:-1.);
    const auto* chem=std::get_if<FDM::InterfacePatch::FaradaicInlet::Stoichiometry>(&input.yield);
    std::vector<std::string> parameters{face.sign.name(),face.current.name()};
    const auto material=[&](const char* name,Math::Signature units,double value) {
        const auto symbol=face.material(name,units);
        parameters.push_back(symbol.name());
        faceScalar(c,symbol,value);
    };
    if(chem) {
        material("molarMass",GasElectrode::molar(),chem->molarMass);
        material("electrons",Math::signature(0,{}),chem->electrons);
        material("currentEfficiency",Math::signature(0,{}),chem->currentEfficiency);
        material("faradayConstant",GasElectrode::faraday(),chem->faradayConstant);
    } else material("gasMassPerCharge",GasElectrode::massYield(),std::get<double>(input.yield));

    auto mass=face.production(chem!=nullptr,input.storage.has_value());
    std::vector<std::string> equations{mass.id,face.deliveryId(),"currentContinuity","continuity","volumeFraction","momentum"};
    std::string admissible=mass.lhs.name()+" >= 0, pure gas, zero tangential velocity";
    c.addEquation(std::move(mass));
    if(const auto& layer=input.storage) {
        faceScalar(c,face.generated(),std::nullopt,std::move(parameters));
        faceScalar(c,face.residence(),layer->residenceTime);
        faceScalar(c,face.initial(),layer->initialMassPerArea);
        // 初值由端子参数给出。表面状态存在规范面的稀疏记录中，不另建格心副本。
        StateSymbol surface;
        surface.id=surface.name=surface.storageKey=face.inventory().name();
        surface.signature=face.inventory().signature();
        surface.location=VariableLocation::EulerianFace;
        surface.ownership=OwnershipKind::CanonicalFace;
        surface.role=StateRole::Transported;
        surface.storageBinding=StorageBinding::SpecializedExecutor;
        surface.initializationRequired=surface.boundaryRequired=surface.outputEligible=surface.restartEligible=false;
        c.addState(std::move(surface));
        parameters={face.inventory().name(),face.residence().name()};
        c.addEquation(face.balance());
        c.addEquation(face.release());
        equations.push_back(face.storageId());
        equations.push_back(face.releaseId());
        admissible+=", "+face.inventory().name()+" >= 0";
    }
    faceScalar(c,face.rate,std::nullopt,std::move(parameters));
    faceScalar(c,face.speed,std::nullopt,{face.density.name(),face.rate.name()});
    c.addConstraint({"C_FARADAIC_FACE_"+face.side,"electrode gas flux on "+face.side,
        std::move(admissible),"",{},std::move(equations)});
    c.addEquation(face.delivery());
    return c;
}
} // namespace SF::Physics::Electric
