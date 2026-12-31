/// @file
/// @brief 为已编译的标量块绑定矩阵装配、求解工作区及状态写回。

#include "solver/algorithm/SF_equationBinding.h"
#include "solver/system/SF_block.h"
#include "core/mesh/SF_dimension.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>

namespace SF::SolverAlgorithm {
namespace {
/// Owns matrix and solution workspace. State storage belongs to the original owners.
class BlockOperations {
    const System::CompiledEquationCall& call_;
    const System::CompiledLinearBlock& contract_;
    State::StateBundle& state_;
    System::StateRealization& realized_;
    Field& mesh_;
    std::array<int,3> shape_;
    std::array<double,3> spacing_{};
    std::vector<int> cells_,local_;
    std::vector<State::DistributedFieldView*> physical_;
    std::vector<std::weak_ptr<const FDM::ScalarEquationData>> ports_;
    System::FormulaValues values_;
    LinearAlgebra::GlobalDofSystem matrix_;
    std::unique_ptr<LinearAlgebra::StaticDistributedNumbering> numbering_;
    std::unique_ptr<LinearAlgebra::DistributedLinearSystem> linear_;
    std::vector<double> pending_;
    bool assembled_=false,solved_=false,bound_=false;
    std::array<int,3> index(int cell)const{int i,j,k;mesh_.getIJK(cell,i,j,k);return {i,j,k};}
    std::shared_ptr<const FDM::ScalarEquationData> port(std::size_t slot)const{auto p=ports_.at(slot).lock();if(!p)throw std::runtime_error("Block resource owner expired: "+contract_.targets.at(slot));return p;}
    double known(const FDM::ScalarKnownValue& f,int cell)const{if(!f)throw std::runtime_error("Missing block boundary value");auto at=index(cell);double v=f(mesh_.X(at[0],at[1],at[2]),mesh_.Y(at[0],at[1],at[2]),mesh_.Z(at[0],at[1],at[2]),state_.time);if(!std::isfinite(v))throw std::runtime_error("Nonfinite block boundary");return v;}
    std::optional<double> fixed(std::size_t slot,int cell)const{
        auto data=port(slot);auto at=index(cell);std::optional<double> result;
        for(int axis=0;axis<3;++axis)if(spacing_[axis])for(int side=0;side<2;++side)if(at[axis]==mesh_.NG()+(side?shape_[axis]-1:0) && data->boundary[2*axis+side].kind==FDM::ScalarBoundaryKind::FixedValue){double next=known(data->boundary[2*axis+side].value,cell);if(result && std::abs(*result-next)>1e-12*std::max({1.,std::abs(*result),std::abs(next)}))throw std::runtime_error("Conflicting block fixedValue corner");result=next;}
        return result;
    }
public:
    BlockOperations(const System::CompiledEquationCall& call,State::StateBundle& state,System::StateRealization& realized,const FDM::SolverServices& services)
        :call_(call),contract_(std::any_cast<const System::CompiledLinearBlock&>(call.providerContract)),state_(state),realized_(realized),mesh_(state.singlePatch()),shape_{mesh_.NX(),mesh_.NY(),mesh_.NZ()} {
        if(state.patches.size()!=1 || (services.executionRuntime && services.executionRuntime->distributed()))throw std::runtime_error("Unsupported linear block backend: serial single patch required");
        int g=mesh_.NG();local_.assign(mesh_.TotalSize(),-1);
        for(int k=g;k<g+shape_[2];++k)for(int j=g;j<g+shape_[1];++j)for(int i=g;i<g+shape_[0];++i){int cell=mesh_.getIdx(i,j,k);local_[cell]=cells_.size();cells_.push_back(cell);}
        const auto coordinate=[&](int axis,int cell){auto at=index(cell);return axis==0?mesh_.X(at[0],at[1],at[2]):axis==1?mesh_.Y(at[0],at[1],at[2]):mesh_.Z(at[0],at[1],at[2]);};
        int origin=cells_.front();auto start=index(origin);
        for(int axis=0;axis<3;++axis)if(shape_[axis]>1){if(shape_[axis]<3)throw std::runtime_error("Block Central2 requires at least three nodes per active direction");auto next=start;++next[axis];double h=coordinate(axis,mesh_.getIdx(next[0],next[1],next[2]))-coordinate(axis,origin);if(!std::isfinite(h) || h<=0)throw std::runtime_error("Unsupported block Cartesian spacing");spacing_[axis]=h;for(int cell:cells_){double expected=coordinate(axis,origin)+(index(cell)[axis]-g)*h;if(std::abs(coordinate(axis,cell)-expected)>1e-11*std::max(1.,std::abs(expected)))throw std::runtime_error("Unsupported nonuniform/nonorthogonal block geometry");}}
        for(std::size_t n=0;n<contract_.targets.size();++n){const auto& target=contract_.targets[n];auto& field=realized_.at(target);if(field.fields.size()!=1)throw std::runtime_error("Unbound block target: "+target);auto* view=field.fields[0];if(view->geometry!=&mesh_ || view->components!=1 || !view->read || !view->write || (field.descriptor->storageBinding==System::StorageBinding::ProviderDistributed && !view->requireReadable))throw std::runtime_error("Block target layout/access/lifetime capability missing: "+target);physical_.push_back(view);const auto& id=call_.physicalResources.at(n).id;ports_.push_back(equationData(services,id).data);auto data=port(n);if(data->target!=target)throw std::runtime_error("Block boundary port target mismatch");for(int axis=0;axis<3;++axis)if(spacing_[axis])for(int side=0;side<2;++side)if(data->boundary[2*axis+side].kind!=FDM::ScalarBoundaryKind::FixedValue && data->boundary[2*axis+side].kind!=FDM::ScalarBoundaryKind::ZeroGradient)throw std::runtime_error("Unsupported block boundary: existing fixedValue/zeroGradient required");}
        values_.spacing=[this](int axis){return spacing_.at(axis);};
        values_.neighborCell=[this](int cell,int axis,int sign){auto at=index(cell);at[axis]+=sign;int lo=mesh_.NG(),hi=lo+shape_.at(axis)-1;if(at[axis]<lo)at[axis]=2*lo-at[axis];else if(at[axis]>hi)at[axis]=2*hi-at[axis];int next=mesh_.getIdx(at[0],at[1],at[2]);if(local_.at(next)<0)throw std::runtime_error("Block stencil escaped unhandled boundary");return next;};
        values_.dof=[this](const std::string& target,int cell,int component){auto n=std::find(contract_.targets.begin(),contract_.targets.end(),target);if(n==contract_.targets.end() || component!=0 || local_.at(cell)<0)throw std::runtime_error("Missing block column unknown/layout");return LinearAlgebra::GlobalDofId::make(LinearAlgebra::GlobalDofSpace::ScalarTransport,(n-contract_.targets.begin())*cells_.size()+local_[cell]);};
        std::vector<std::pair<LinearAlgebra::GlobalDofId,std::int64_t>> entries;for(const auto& target:contract_.targets)for(int cell:cells_){auto dof=values_.dof(target,cell,0);entries.push_back({dof,static_cast<std::int64_t>(entries.size())});}
        numbering_=std::make_unique<LinearAlgebra::StaticDistributedNumbering>(0,entries.size()-1,entries.size(),entries);linear_=std::make_unique<LinearAlgebra::DistributedLinearSystem>(contract_.linear,*numbering_);
    }
    void bindReads(){if(bound_)throw std::runtime_error("Block input readers already bound");for(const auto& read:contract_.valueReads){const auto& input=realized_.at(read.symbol);if(input.fields.size()!=1)throw std::runtime_error("Missing Current block input resource: "+read.symbol);auto view=*input.fields[0];if(view.geometry!=&mesh_ || view.components!=1 || !view.read || (input.descriptor->storageBinding==System::StorageBinding::ProviderDistributed && !view.requireReadable))throw std::runtime_error("Block input layout/lifetime capability missing: "+read.symbol);values_.boundReads.push_back([view](int cell,int component){if(view.requireReadable)view.requireReadable();double v=view.read(cell,component);if(!std::isfinite(v))throw std::runtime_error("Nonfinite block STATE read");return v;});}bound_=true;}
    void assemble(){
        assembled_=solved_=false;matrix_.rows.clear();pending_.clear();if(!bound_)throw std::runtime_error("Unbound block inputs");for(const auto& view:physical_)if(view->requireReadable)view->requireReadable();
        for(std::size_t target=0;target<contract_.targets.size();++target){auto row=std::find(contract_.rowTargets.begin(),contract_.rowTargets.end(),contract_.targets[target]);if(row==contract_.rowTargets.end())throw std::runtime_error("Missing block equation row");std::size_t eq=row-contract_.rowTargets.begin();
            // Principal diffusion identifies the physical boundary row; HOW list order only numbers columns.
            for(int cell:cells_){auto dof=values_.dof(contract_.targets[target],cell,0);LinearAlgebra::GlobalDofRow output(dof);if(auto prescribed=fixed(target,cell)){output.add(dof,1);output.setRightHandSide(*prescribed);}else{auto term=contract_.rows.at(eq)(values_,cell,0);if(!std::isfinite(term.constant))throw std::runtime_error("Nonfinite block RHS");for(const auto& a:term.coefficients)output.add(a.column,a.value);output.setRightHandSide(-term.constant);}double initial=physical_[target]->read(cell,0);if(!std::isfinite(initial))throw std::runtime_error("Nonfinite block initial target");output.setInitialGuess(initial);matrix_.rows.push_back(std::move(output));}
        }
        if(std::getenv("SF_BLOCK_TRACE"))for(const auto& row:matrix_.rows){std::cout<<std::setprecision(17)<<"[SF BLOCK ROW] "<<numbering_->row(row.row())<<" rhs="<<row.rightHandSide();for(const auto& a:row.coefficients())std::cout<<" "<<numbering_->row(a.column)<<":"<<a.value;std::cout<<'\n';}
        assembled_=true;
    }
    void solve(){
        solved_=false;if(!assembled_)throw std::runtime_error("Block solve before assembly");auto result=linear_->solve(matrix_);if(!result.converged || result.solution.size()!=matrix_.rows.size())throw std::runtime_error("Linear block solve failed/nonconverged; physical targets were not published");double squared=0,rhs=0;
        for(std::size_t n=0;n<matrix_.rows.size();++n){const auto& row=matrix_.rows[n];double r=-row.rightHandSide();for(const auto& a:row.coefficients())r+=a.value*result.solution.at(numbering_->row(a.column));squared+=r*r;rhs+=row.rightHandSide()*row.rightHandSide();}
        if(!std::isfinite(squared) || !std::isfinite(rhs))throw std::runtime_error("Nonfinite block residual norm; no publication");double residual=std::sqrt(squared),limit=std::max(contract_.linear.absoluteTolerance,contract_.linear.relativeTolerance*std::sqrt(rhs));if(!std::isfinite(residual) || residual>limit || std::any_of(result.solution.begin(),result.solution.end(),[](double v){return !std::isfinite(v);}))throw std::runtime_error("Linear block residual acceptance failed; physical targets were not published");
        std::cout<<std::setprecision(17)<<"[SF BLOCK] occurrence="<<call_.source.occurrence<<" rows="<<matrix_.rows.size()<<" iterations="<<result.iterations<<" residual="<<residual<<" limit="<<limit<<'\n';pending_=std::move(result.solution);solved_=true;
    }
    void publish(){if(!solved_)throw std::runtime_error("Block publication before accepted whole solution");for(std::size_t n=0;n<physical_.size();++n){port(n);if(physical_[n]->requireReadable)physical_[n]->requireReadable();}for(std::size_t n=0;n<physical_.size();++n){for(std::size_t cell=0;cell<cells_.size();++cell)physical_[n]->write(cells_[cell],0,pending_.at(n*cells_.size()+cell));state_.distributed.markModified(physical_[n]->name,physical_[n]->blockId);}assembled_=solved_=false;}
};
} // namespace

BoundEquation bindBlock(const EquationBindingInput& input) {
    const auto& call=input.call;
    auto owner=std::make_shared<BlockOperations>(call,input.state,input.views,input.services);
    std::string label="Block occurrence="+call.source.occurrence+" provider="+call.equationMethod+" equations/targets=[";
    for(const auto& relation:call.calls)label+=" "+relation.equation+"->"+relation.target;
    label+=" ]: ";
    const auto checked=[owner,label](auto operation) {
        return [owner,label,operation]{try{((*owner).*operation)();}catch(const std::exception& e){throw std::runtime_error(label+e.what());}};
    };
    BoundEquation bound;
    bound.connect=[owner](const FluxReaders&){owner->bindReads();};
    bound.install=[checked,step=&call](Run::OpRegistry& ops) {
        ops.bind(step->operations.at(0).operation,step->backendProvider,checked(&BlockOperations::assemble));
        ops.bind(step->operations.at(1).operation,step->backendProvider,checked(&BlockOperations::solve));
        ops.bind(step->operations.at(2).operation,step->backendProvider,checked(&BlockOperations::publish));
    };
    return bound;
}

} // namespace SF::SolverAlgorithm
