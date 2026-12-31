/// @file SF_electrodeFlux.cpp
/// @brief 将已注册的局部面方程编译为每个电极一次的常系数求值和逐面的对角消元。
#include "SF_electrodeFlux.h"
#include "SF_formulaCompiler.h"
#include "SF_numericalSystem.h"
#include "models/physics/interfaceModel/SF_electrodeEquations.h"
#include <cmath>

namespace SF::System {
namespace {
/// @brief 操作数都必须是已登记的有限常量。公式编译器保留量纲、算术顺序和除零检查。
double coefficient(const Equation& equation,const FormulaExpr& expression,const StateRegistry& state) {
    for(const auto& id:inspectFormula(expression).symbols)
        if(!state.at(id).constantValue)
            throw std::invalid_argument(equation.id+" needs a fixed coefficient: "+id);
    std::vector<std::string> used;
    const auto kernel=compileFormulaValue(equation,expression,{},used,{},&state);
    return kernel(FormulaValues{},0,0);
}

const Equation& requireFaceLaw(const ExecutableEquationSystem& system,const Equation& expected) {
    const auto& law=system.registry.at(expected.id);
    // 仅消去数值方法识别的结构，不吞掉追加的端子电压、热量或产气项。
    if(canonicalFormula(law)!=canonicalFormula(expected))
        throw std::invalid_argument(law.id+" has no local electrode elimination for "+formulaText(law)+
                                    ". Required: "+formulaText(expected));
    for(const auto* expression:{&law.lhs,&law.rhs})
        for(const auto& id:inspectFormula(*expression).symbols) {
            const auto& v=system.state.at(id);
            // 全域常量可直接取面迹，变量和逐端子参数必须来自规范面。
            const bool global=v.constantValue && v.location==VariableLocation::EulerianCell &&
                              v.ownership==OwnershipKind::EulerianGlobalDof;
            if((!global && (v.location!=VariableLocation::EulerianFace || v.ownership!=OwnershipKind::CanonicalFace)) ||
               v.shape!=ValueShape::Scalar || v.components!=1 || v.storageBinding!=StorageBinding::SpecializedExecutor)
                throw std::invalid_argument(law.id+" requires a scalar canonical electrode face for "+id);
        }
    return law;
}

/// @brief 用最终电势跳跃和面耗散公式重建数值方法读取的端子表。原始输入仍只读。
/// @details jOut 是电荷与产气的公共面 STATE，只有定流端才是常量。端子电势零点的选取
///          留给各自的线性装配。同一接触层在两式中必须有相同的电阻及外法向方向。
void compileContacts(const ExecutableEquationSystem& system,CompiledNumericalSystem& numerical) {
    if(!numerical.electric)return;
    const auto& input=*numerical.electric;
    auto compiled=std::make_shared<FDM::ElectricInput>(input);
    compiled->contactResistance.reset();
    for(std::size_t i=0;i<input.potential.size();++i) {
        const Physics::Electric::ElectricContact face(i);
        const bool active=input.potential[i] || input.normalCurrent[i];
        const bool jump=input.potential[i] || (input.normalCurrent[i] && *input.normalCurrent[i]!=0.);
        const bool loss=input.contactResistance && input.contactResistance->at(i)>0.;
        if(system.registry.contains(face.normalId())!=active ||
           system.registry.contains(face.jumpId())!=jump || system.registry.contains(face.lossId())!=loss ||
           system.state.contains(face.current.name())!=active)
            throw std::invalid_argument("Electrical boundary equations and normal current do not match "+face.side);
        if(!active)continue;
        requireFaceLaw(system,face.normal());
        const auto& state=system.state;
        const auto& j=state.at(face.current.name());
        compiled->normalCurrent[i]=j.constantValue;
        double resistance=0.;
        if(jump) {
            const auto& law=requireFaceLaw(system,face.jump());
            resistance=coefficient(law,law.rhs.arguments().at(0),state);
            compiled->potential[i]=state.at(face.terminal.name()).constantValue;
            if(state.at(face.surface.name()).readOnly())
                throw std::invalid_argument(law.id+" must eliminate the surface potential on the conducting side");
        }
        if(loss) {
            const auto& power=requireFaceLaw(system,face.dissipation());
            const double r=coefficient(power,power.rhs.arguments().at(0).arguments().at(0),state);
            if((jump && resistance!=r) || state.at(face.loss.name()).readOnly())
                throw std::invalid_argument(power.id+" requires the same resistance as the contact voltage drop");
            resistance=r;
        }
        if(!(resistance>=0. && std::isfinite(resistance)) ||
           resistance!=(input.contactResistance?input.contactResistance->at(i):0.) ||
           compiled->potential[i]!=input.potential[i] || compiled->normalCurrent[i]!=input.normalCurrent[i])
            throw std::invalid_argument("The compiled terminal requires the declared voltage or current and contact resistance on "+face.side);
        if(resistance>0.) {
            if(!compiled->contactResistance)compiled->contactResistance.emplace();
            compiled->contactResistance->at(i)=resistance;
        }
    }
    numerical.electric=std::move(compiled);
}
}

void compileElectrodeFluxes(const ExecutableEquationSystem& system,CompiledNumericalSystem& numerical) {
    compileContacts(system,numerical);
    if(!numerical.immiscible)return;
    const auto& phases=*numerical.immiscible;
    std::shared_ptr<FDM::ImmiscibleInput> fixed;
    for(std::size_t i=0;i<phases.boundary.size();++i) {
        const auto& inlet=phases.boundary[i].faradaic;
        if(!inlet)continue;
        const Physics::Electric::GasElectrode face(i);
        const auto path="U."+face.side+".faradaicInlet";
        const bool chemical=std::holds_alternative<FDM::InterfacePatch::FaradaicInlet::Stoichiometry>(inlet->yield);
        const auto& production=requireFaceLaw(system,face.production(chemical,inlet->storage.has_value()));
        const auto& delivery=requireFaceLaw(system,face.delivery());
        const auto& current=system.state.at(face.current.name());
        if(!numerical.electric || current.constantValue.has_value()==inlet->solved ||
           current.constantValue!=numerical.electric->normalCurrent.at(i) ||
           system.state.at(face.rate.name()).readOnly() || system.state.at(face.speed.name()).readOnly())
            throw std::invalid_argument(path+" needs matching electrical and face STATE contracts");
        auto& law=numerical.gasInlets[i].emplace(CompiledGasInlet{
            coefficient(production,production.rhs.arguments().at(0),system.state),
            coefficient(delivery,delivery.lhs.arguments().at(0),system.state),std::nullopt});
        if(!std::isfinite(law.signedYield) || !(inlet->cathodic?law.signedYield>0.:law.signedYield<0.) ||
           !(law.density>0. && law.density==phases.gas.rho))
            throw std::invalid_argument(path+" needs representable positive mass per charge and the same gas density as transport");
        bool valid=true;
        if(inlet->storage) {
            requireFaceLaw(system,face.balance());
            const auto& release=requireFaceLaw(system,face.release());
            const auto& row=system.state.at(face.inventory().name());
            const auto& init=system.state.at(face.initial().name());
            if(row.role!=StateRole::Transported || row.readOnly() || !row.runtimeStorageRequired ||
               row.storageKey!=row.id || system.state.at(face.generated().name()).readOnly() ||
               !init.constantValue || init.location!=VariableLocation::EulerianFace ||
               init.ownership!=OwnershipKind::CanonicalFace || init.storageBinding!=StorageBinding::SpecializedExecutor)
                throw std::invalid_argument(path+" needs one transported surface mass and one initial mass density per canonical face");
            Math::requireCompatible(init.signature,row.signature,path+" initial mass per area");
            const double tau=coefficient(release,release.rhs.arguments().at(1),system.state);
            const double initial=*init.constantValue;
            if(!(tau>0. && std::isfinite(tau) && initial>=0. && std::isfinite(initial)))
                throw std::invalid_argument(path+" needs finite positive residence time and finite nonnegative initial surface mass");
            law.storage=FDM::InterfacePatch::FaradaicInlet::SurfaceStorage{tau,initial};
            law.speed(law.release(initial,valid),valid);
            if(current.constantValue)law.production(*current.constantValue,valid);
            if(!valid)throw std::invalid_argument(path+" needs admissible current direction and representable source, initial release and gas speed");
            continue;
        }
        if(!current.constantValue)continue;
        const double j=*current.constantValue;
        const double u=law.normal(j,valid);
        if(!valid)
            throw std::invalid_argument(path+" needs J.n >= 0 for cathodic or J.n <= 0 for anodic gas production, and a finite positive gas volume rate for nonzero current");
        // 定流面仍使用原有固定速度离散。只有最终 WHAT 生效后才生成该速度。
        if(!fixed)fixed=std::make_shared<FDM::ImmiscibleInput>(phases);
        fixed->boundary[i].velocity[i/2]=(i%2?1.:-1.)*u;
    }
    if(fixed)numerical.immiscible=std::move(fixed);
}
} // namespace SF::System
