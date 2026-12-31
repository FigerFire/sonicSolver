/// @file SF_fusedSpatial.cpp
/// @brief 既有融合后端的操作数限制、term 能力和 lowering；保留原数学及执行顺序。
#include "SF_fusedSpatial.h"
#include "solver/discretization/source/SF_scalarFeedback.h"
#include "SF_formulaCompiler.h"
#include "models/physics/SF_newtonianBalance.h"
#include <cmath>
#include <algorithm>
#include <stdexcept>
namespace SF::System::FusedSpatial {
namespace {
void appendUnique(std::vector<std::string>& values,std::string value) {
    if (std::find(values.begin(),values.end(),value)==values.end()) values.push_back(std::move(value));
}
struct SelectedFormula {
    std::string formula;
    std::string execution;
    std::string output;
    std::string method;
    bool primitiveSourceRequired = false;
    std::string residualWorkspace;
};

std::vector<SelectedFormula> selectFormulas(const CompiledEquationCall& step) {
    std::vector<SelectedFormula> selected;
    if(!step.spatialTerms)
        throw std::invalid_argument(step.source.occurrence+": fused spatial lowering requires explicit spatial terms");
    for(const auto& call:step.calls)
        selected.push_back({call.equation,step.source.equation,
                            call.target,step.equationMethod,step.primitiveSourceRequired,step.residualWorkspace});
    return selected;
}

std::string symbolAt(const FormulaExpr& expression,std::size_t index,
                     const Equation& formula,const std::string& path) {
    if (expression.arguments().size()<=index
        || expression.arguments()[index].kind()!=FormulaExpr::Kind::Symbol)
        throw std::runtime_error("Equation '"+formula.id+"' occurrence '"+path
            +"' has an unsupported non-symbol operator operand.");
    return expression.arguments()[index].name();
}

}
namespace {
// 只允许同一已注册 μ_t 进入牵引、应力功和热流。由真实表达式确定反馈，忽略算子的展示标签。
void bindNewtonian(const StateRegistry& state,const FormulaExpr& term,const std::string& output,
                    CompiledNumericalSystem& result) {
    const bool energy=output=="rhoE";
    if(!energy && output!="rhoU")
        throw std::invalid_argument("Newtonian flux requires momentum or total energy, got "+output);
    const auto velocity=state.at("U").expression(),temperature=state.at("T").expression();
    Physics::NewtonianBalance material{state.at("mu").expression(),state.at("conductivity").expression()};
    const StateSymbol* eddy=nullptr;
    for(const auto& s:state.symbols()) {
        if(s.storageBinding!=StorageBinding::ProviderDistributed || s.storageKey!="mu_t" || !dependsOn(term,s.id))continue;
        if(eddy || s.role!=StateRole::Derived || s.componentOffset!=0 || s.components!=1)
            throw std::invalid_argument("Newtonian transport needs a unique scalar eddy viscosity publication");
        eddy=&s;
    }
    const auto matches=[&] {
        return sameFormulaExpression(term,energy?material.energy(velocity,temperature):material.momentum(velocity));
    };
    std::optional<double> factor;
    if(energy && eddy && dependsOn(term,"turbulence.Pr_t")) {
        const auto& cp=state.at("turbulence.cp");
        const auto& pr=state.at("turbulence.Pr_t");
        if(!cp.constantValue || !pr.constantValue || !(*cp.constantValue>0.) || !(*pr.constantValue>0.))
            throw std::invalid_argument("Turbulent heat flux requires constant positive cp and Pr_t");
        factor=*cp.constantValue / *pr.constantValue;
        if(!std::isfinite(*factor) || !(*factor>0.))
            throw std::invalid_argument("Turbulent heat flux requires a representable positive cp/Pr_t");
        material.addEddyHeat(eddy->expression(),cp.expression(),pr.expression());
    }
    const bool stress=eddy && !matches();
    if(stress)material.viscosity=material.viscosity+eddy->expression();
    if(!matches())
        throw std::invalid_argument(output+" has an unsupported stress, viscous work or heat flux expression");
    if(result.eddyTransport && result.eddyTransport->stress!=stress)
        throw std::invalid_argument("Traction and total energy work must use the same Newtonian stress");
    if(!result.eddyTransport)result.eddyTransport.emplace();
    result.eddyTransport->stress=stress;
    if(energy)result.eddyTransport->heatPerViscosity=factor;
}

// The fused conservative kernels implement these specific mathematical
// operands. Other symbols need their own provider, not the same flux kernel.
bool fusedOperandsSupported(const TermMatchContext& context) {
    if (context.equationMethod!="ConservativeResidual"
        && context.equationMethod!="ConservativePressureMomentum") return true;
    const auto& expression=context.expression;
    const auto symbol=[&](std::size_t n,std::string_view expected) {
        return n<expression.arguments().size()
            && expression.arguments()[n].kind()==FormulaExpr::Kind::Symbol
            && expression.arguments()[n].name()==expected;
    };
    if (expression.operation()==Math::Op::Div) {
        if(context.selectedRecipe && context.selectedRecipe->role()==FDM::TermRole::Diffusion)
            return expression.arguments().size()==1 && (context.output=="rhoU" || context.output=="rhoE");
        // 外部同名字段有自己的存储，不能被整组通量核误当成由守恒量求出的物理通量。
        if(context.state && expression.arguments().size()==1 && expression.arguments().front().kind()==FormulaExpr::Kind::Symbol
            && context.state->contains(expression.arguments().front().name()))return false;
        return expression.arguments().size()==1
            && ((context.output=="rho" && symbol(0,"massFlux"))
                || (context.output=="rhoU" && symbol(0,"momentumFlux"))
                || (context.output=="rhoE" && symbol(0,"energyFlux")));
    }
    if (expression.operation()==Math::Op::Diffusion)
        return false; // 标量拉普拉斯不含偏应力及机械功，不能交给守恒牛顿核。
    return true;
}
} // namespace


void registerProviders(TermProviderCatalog& catalog) {
    const auto add=[&](Math::Op op,TermProviderDescriptor value){value.operations={op};catalog.add(std::move(value));};
    TermProviderDescriptor field;field.id="source.field";field.operations={Math::Op::Source};
    field.match=[](const TermMatchContext& c) {
        if(!c.state || c.expression.arguments().size()!=1
            || (!c.state->contains(c.output) || (c.state->at(c.output).components!=3 && c.state->at(c.output).components!=1)))return false;
        const auto symbols=inspectFormula(c.expression.arguments()[0]).symbols;
        return !symbols.empty() && std::all_of(symbols.begin(),symbols.end(),[&](const auto& id){
            if(!c.state->contains(id))return false;
            const auto& state=c.state->at(id);
            return state.constantValue || (!state.signature.callable && state.location==VariableLocation::EulerianCell
                && state.storageBinding!=StorageBinding::SpecializedExecutor && !state.producer);
        });
    };
    field.compileFieldSource=[](const TermMatchContext& c) {
        FieldSource source;auto slots=inspectFormula(c.expression.arguments()[0]).symbols;
        slots.erase(std::remove_if(slots.begin(),slots.end(),[&](const auto& id){return c.state->at(id).constantValue.has_value();}),slots.end());
        for(const auto& id:slots) {
            if(!c.inputs)throw std::runtime_error("Field source has no STATE input contract: "+id);
            const auto use=std::find_if(c.inputs->begin(),c.inputs->end(),[&](const auto& read){return read.symbol==id;});
            if(use==c.inputs->end())throw std::runtime_error("Field source missing STATE version: "+id+" occurrence="+std::string(c.occurrence));
            source.inputs.push_back(*use);
        }
        std::vector<std::string> used;
        auto kernel=compileFormulaValue(c.formula,c.expression.arguments()[0],{},used,slots,c.state,&source.evaluation);
        source.bind=[kernel=std::move(kernel)](std::vector<FieldSource::Reader> reads) {
            FormulaValues values;values.boundReads=std::move(reads);
            return [kernel,values=std::move(values)](int cell,int component) {
                const double value=kernel(values,cell,component);
                if(!std::isfinite(value))throw std::runtime_error("Nonfinite bound field source");return value;
            };
        };
        return source;
    };
    catalog.add(std::move(field));
    for(bool work:{false,true}) {
        TermProviderDescriptor p;p.id=work?"source.stage.scalar-work":"source.stage.scalar-force";
        p.match=[work](const TermMatchContext& c) {
            const auto& e=c.expression;
            return c.equationMethod=="ConservativeResidual" && c.output==(work?"rhoE":"rhoU")
                && e.operation()==Math::Op::Source && e.arguments().size()==4
                && e.arguments()[0].kind()==FormulaExpr::Kind::Symbol
                && e.arguments()[0].name()==(work?"linearScalarWork":"linearScalarForce");
        };
        p.compileStageSource=[work](const auto& c){
            const auto& a=c.expression.arguments();using K=FormulaExpr::Kind;
            if(a.size()!=4 || a[1].kind()!=K::Symbol || a[2].kind()!=K::Constant || !std::isfinite(a[2].constant())
                || a[3].kind()!=K::Constant || a[3].constant()<0 || a[3].constant()>2 || a[3].constant()!=std::floor(a[3].constant()))
                throw std::runtime_error("Scalar feedback requires Stage symbol, finite coefficient and axis 0/1/2.");
            return Discretization::linearScalarFeedback(a[1].name(),a[2].constant(),static_cast<int>(a[3].constant()),work);
        };
        p.operations={Math::Op::Source};catalog.add(std::move(p));
    }
    TermProviderDescriptor gradient;gradient.id="gradient.central2";gradient.operations={Math::Op::Grad};
    gradient.match=[](const TermMatchContext& c){return c.expression.arguments().size()==1 && c.expression.arguments()[0].kind()==FormulaExpr::Kind::Symbol;};
    gradient.gradient=&Discretization::CellEquation::centralGradient;catalog.add(std::move(gradient));
    TermProviderDescriptor stress;stress.id="stress.central2.arithmetic-faces";stress.operations={Math::Op::Div};
    stress.match=[](const TermMatchContext& c) {
        const auto& a=c.expression.arguments();
        return c.equationMethod=="CellExplicit" && a.size()==1 && a[0].kind()==FormulaExpr::Kind::Multiply
            && a[0].arguments()[1].operation()==Math::Op::DevSymmGrad;
    };
    stress.primitiveSpatial=&Discretization::CellEquation::stressArithmeticCentral2;catalog.add(std::move(stress));
    add(Math::Op::Div,{ "convection.primitiveUpwind1",
        [](const TermMatchContext& context) {
            return context.expression.kind()==FormulaExpr::Kind::Operator
                && context.expression.operation()==Math::Op::Div
                && context.selectedRecipe
                && context.selectedRecipe->id()==FDM::TermRecipeId::PrimitiveUpwind1
                && context.expression.arguments().size()==1
                && context.expression.arguments()[0].operation()==Math::Op::Outer;
        },{},nullptr,
        &Discretization::CellEquation::primitiveUpwind1});
    add(Math::Op::Div,{ "convection.conservativeFlux",
        [](const TermMatchContext& context) {
            return context.expression.kind()==FormulaExpr::Kind::Operator
                && context.expression.operation()==Math::Op::Div
                && context.selectedRecipe
                && context.selectedRecipe->role()==FDM::TermRole::Convection
                && context.selectedRecipe->id()!=FDM::TermRecipeId::PrimitiveUpwind1
                && fusedOperandsSupported(context);
        },{}});
    const auto central=[&](const char* id,FDM::TermRecipeId recipe) {
        TermProviderDescriptor provider;
        provider.id=id;provider.operations={Math::Op::Diffusion,Math::Op::Div};
        provider.match=[recipe](const TermMatchContext& context) {
            if(!context.selectedRecipe || context.selectedRecipe->id()!=recipe
               || context.expression.kind()!=FormulaExpr::Kind::Operator)return false;
            const bool packed=context.equationMethod=="ConservativeResidual"
                           || context.equationMethod=="ConservativePressureMomentum";
            return context.expression.operation()==(packed?Math::Op::Div:Math::Op::Diffusion)
                && fusedOperandsSupported(context);
        };
        if(recipe==FDM::TermRecipeId::Central2Explicit)
            provider.primitiveSpatial=&Discretization::CellEquation::central2;
        catalog.add(std::move(provider));
    };
    central("diffusion.central2",FDM::TermRecipeId::Central2Explicit);
    central("diffusion.central4",FDM::TermRecipeId::Central4Explicit);
    central("diffusion.central6",FDM::TermRecipeId::Central6Explicit);
}
void lower(const ExecutableEquationSystem& equations,CompiledEquationCall& call,
        const FDM::NumericalRecipeSet& recipes,const TermProviderCatalog& catalog,
        const std::vector<FormulaOperatorBinding>& bindings,CompiledNumericalSystem& result) {
    if (result.time.recipe.topology()!=FDM::TimeTopology::ExplicitStages)
        throw std::runtime_error("Current fused numerical recipes require an explicit time topology.");
    const auto selectedFormulas=selectFormulas(call);
    const auto bindRecipe=[&](const FDM::TermRecipe& recipe,RecipeConsumerKind kind,std::string consumer) {
        result.recipeBindings.push_back({recipe,kind,std::move(consumer)});
    };
    for (const auto& selected:selectedFormulas) {
        const auto& formula=equations.registry.at(selected.formula);
        // 显式残差和压力预测都会一次组装五分量，二者的项数必须同样精确。
        const bool packed=selected.method=="ConservativeResidual" || selected.method=="ConservativePressureMomentum";
        int transientCount=0,convectionCount=0,diffusionCount=0;
        const auto visit=[&](const auto& self,const FormulaExpr& expression,
                             CompiledSpatialBinding::Side side,
                             const std::string& path)->void {
            if (expression.kind()==FormulaExpr::Kind::Subtract
                || expression.kind()==FormulaExpr::Kind::Multiply
                || expression.kind()==FormulaExpr::Kind::Divide
                || expression.kind()==FormulaExpr::Kind::Negate)
                throw std::runtime_error("Equation '"+formula.id
                    +"' at '"+path+"' requires unsupported signed/coefficient "
                    "lowering in the fused numerical backend.");
            if (side==CompiledSpatialBinding::Side::Right && expression.kind()==FormulaExpr::Kind::Symbol)
                throw std::runtime_error("Equation '"+formula.id+"' at '"+path
                    +"' requires an explicit Source AST for RHS symbol '"+expression.name()+"'.");
            const bool source=expression.kind()==FormulaExpr::Kind::Operator
                && expression.operation()==Math::Op::Source;
            const bool divergence=expression.kind()==FormulaExpr::Kind::Operator
                && expression.operation()==Math::Op::Div;
            const bool newtonian=packed && divergence && side==CompiledSpatialBinding::Side::Right;
            const bool convection=divergence && !newtonian;
            const bool diffusion=newtonian || (expression.kind()==FormulaExpr::Kind::Operator
                && expression.operation()==Math::Op::Diffusion);
            if ((source && side!=CompiledSpatialBinding::Side::Right)
                || ((convection || (diffusion && !newtonian)) && side!=CompiledSpatialBinding::Side::Left))
                throw std::runtime_error("Equation '"+formula.id+"' at '"+path
                    +"' requires unsupported term-side/sign lowering.");
            if (source || convection || diffusion) {
                if(packed) {
                    if(convection && (expression.arguments().size()!=1 || ++convectionCount!=1))
                        throw std::runtime_error(selected.method+" requires one unscaled convection occurrence: "+formula.id+"@"+path);
                    if(diffusion && (!newtonian || ++diffusionCount!=1))
                        throw std::runtime_error(selected.method+" cannot accumulate repeated/scaled diffusion: "+formula.id+"@"+path);
                }
                if(newtonian)bindNewtonian(equations.state,expression,selected.output,result);
                const FormulaExpr* numerical=&expression;
                const std::string occurrence=expression.occurrence().empty()
                    ? path : expression.occurrence();
                const auto opName=numerical->operation();
                const std::string primary=newtonian?(selected.output=="rhoU"?"tau":"tau.U + kappaEff grad(T)"):
                    source && numerical->arguments().size()==1 && numerical->arguments()[0].kind()!=FormulaExpr::Kind::Symbol
                    ? "expression" : symbolAt(*numerical,diffusion?1:0,formula,occurrence);
                const std::string secondary=diffusion && !newtonian
                    ? symbolAt(*numerical,0,formula,occurrence) : "";
                const FDM::TermRecipe* requested=nullptr;
                if (convection) {
                    if (!recipes.convection)
                        throw std::runtime_error("Equation '"+formula.id
                            +"' occurrence '"+occurrence
                            +"' has no convection TermRecipe.");
                    requested=&*recipes.convection;
                } else if (diffusion) {
                    if (!recipes.diffusion)
                        throw std::runtime_error("Equation '"+formula.id
                            +"' occurrence '"+occurrence
                            +"' has no diffusion TermRecipe.");
                    requested=&*recipes.diffusion;
                }
                auto provider=catalog.resolve({formula,*numerical,
                    occurrence,selected.output,selected.method,requested,&equations.state,&call.stateUses},bindings);
                const bool isSource=source;
                const bool primitiveSource=isSource && selected.primitiveSourceRequired
                    && provider.primitiveSource;
                if (provider.status!=BindingStatus::Resolved
                    || (!provider.recipe && !primitiveSource && !provider.stageSource.evaluate && !provider.fieldSource.bind))
                    throw std::runtime_error("Equation provider "
                        +std::string(provider.status==BindingStatus::Invalid
                            ? "Invalid: " : "Unsupported: ")
                        +(provider.reason.empty()
                            ? "missing recipe for '"+occurrence+"'"
                            : provider.reason));
                if (isSource && !selected.primitiveSourceRequired
                    && !provider.conservativeSource && !provider.stageSource.evaluate && !provider.fieldSource.bind)
                    throw std::runtime_error("Conservative source provider '"
                        +provider.id+"' has no compiled execution kernel.");
                if(packed && diffusion)
                    provider.recipe=provider.recipe->conservativeFaceDiffusion();
                result.operators.emplace_back(formula.id,selected.execution,
                    selected.output,selected.method,occurrence,opName,
                    primary,secondary,side,provider.recipe,provider.id,
                    provider.owner,provider.compiledDataAvailable,
                    provider.primitiveSource,provider.conservativeSource,
                    provider.primitiveSpatial);
                result.operators.back().stageSource=provider.stageSource;
                result.operators.back().fieldSource=provider.fieldSource;
                appendUnique(result.providerRequirements,provider.id);
                if (requested) {
                    const auto& actual=*provider.recipe;
                    if (actual.fdWeno() && selected.method!="ConservativeResidual")
                        throw std::runtime_error("FDWENO5 requires ConservativeResidual: "+formula.id+"@"+occurrence);
                    bindRecipe(actual,RecipeConsumerKind::EquationTerm,
                        formula.id+"@"+occurrence);
                    if(convection || (packed && diffusion))
                        call.halo.axial=std::max(call.halo.axial,actual.haloWidth());
                    if (convection) {
                        appendUnique(result.workspaceRequirements,selected.residualWorkspace);
                        if (actual.reconstruction()
                            ==FDM::ReconstructionVariable::Characteristic)
                            appendUnique(result.workspaceRequirements,
                                         "characteristicReconstruction");
                    } else {
                        appendUnique(result.workspaceRequirements,
                            selected.residualWorkspace);
                    }
                } else {
                    if (provider.recipe)
                        bindRecipe(*provider.recipe,RecipeConsumerKind::EquationTerm,
                            formula.id+"@"+occurrence);
                    appendUnique(result.workspaceRequirements,
                        selected.residualWorkspace);
                }
                return;
            }
            if (expression.kind()==FormulaExpr::Kind::Operator
                && expression.operation()!=Math::Op::Ddt)
                throw std::runtime_error("Equation '"+formula.id
                    +"' has unsupported numerical operator '"+expression.name()
                    +"' at '"+path+"'.");
            if (expression.kind()==FormulaExpr::Kind::Operator
                && expression.operation()==Math::Op::Ddt) {
                if (++transientCount!=1 || expression.arguments().size()!=1
                    || side!=CompiledSpatialBinding::Side::Left
                    || symbolAt(expression,0,formula,path)!=selected.output)
                    throw std::runtime_error("Equation ddt does not match HOW Output.");
                return;
            }
            if (expression.kind()==FormulaExpr::Kind::Symbol
                || (expression.kind()==FormulaExpr::Kind::Constant
                    && expression.constant()!=0.0))
                throw std::runtime_error("Equation '"+formula.id+"' at '"+path
                    +"' has unsupported unbound residual data.");
            for (std::size_t i=0;i<expression.arguments().size();++i)
                self(self,expression.arguments()[i],side,
                    path+"/"+std::to_string(i));
        };
        visit(visit,formula.lhs,CompiledSpatialBinding::Side::Left,"lhs");
        visit(visit,formula.rhs,CompiledSpatialBinding::Side::Right,"rhs");
        if(packed && convectionCount!=1)
            throw std::runtime_error(selected.method+" requires exactly one convection occurrence: "+formula.id);
        if (transientCount!=1)
            throw std::runtime_error("Fused transport Equation requires exactly one ddt(Output).");
    }
}
} // namespace SF::System::FusedSpatial
