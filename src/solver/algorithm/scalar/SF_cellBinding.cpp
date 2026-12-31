/// @file SF_cellBinding.cpp
/// @brief 按一次 cell 方程调用绑定输入、边界、阶段工作区及输出发布。

#include "SF_cellBinding.h"
#include "solver/algorithm/SF_iteration.h"
#include "core/system/SF_operationIds.h"
#include <algorithm>
#include <cmath>
namespace SF::SolverAlgorithm {

CellEquationExecution::CellEquationExecution(const System::CompiledEquationCall& call,const System::CompiledNumericalSystem& numerical,
        State::StateBundle& state,const FDM::SolverServices& services,System::StateRealization& realized,bool responseRequired,
        const std::vector<System::BoundaryClosureContract>& boundaries)
    :call_(call),contract_(std::any_cast<const System::CompiledCellEquation&>(call.providerContract)),numerical_(numerical),state_(state),realized_(realized),runtime_(services.executionRuntime),mesh_(state.singlePatch()) {
    evaluationTime_=state_.time;
    if(call.temporalResidual && responseRequired)throw std::runtime_error("Recipe participant cannot provide a Step Euler face response: "+call.source.occurrence);
    if(call.temporalResidual && runtime_ && runtime_->distributed())throw std::runtime_error("Cell recipe boundary backing currently requires one serial patch: "+call.source.occurrence);
    if(state.patches.size()!=1)throw std::runtime_error("Cell equation needs one local patch: "+call.source.occurrence);
    std::set<int> edges;
    auto* stencil=services.immersed.boundary ? services.immersed.boundary->stencilBoundary() : nullptr;
    Boundary::PlaneWall::Visibility visible;
    if(stencil) visible=[stencil](int from,int to){return stencil->visible(from,to);};
    const System::ViscousWallLaw* immersed=nullptr;
    for(const auto& boundary:boundaries) if(boundary.usesVelocityPressureWall()
            && boundary.viscousWall->response==call.source.occurrence) {
        if(!responseRequired || call.temporalResidual || (runtime_ && runtime_->distributed()))
            throw std::runtime_error(boundary.id+": missing serial step velocity response");
        if(boundary.publishesSamples()) {
            using Step=System::BoundaryStep;
            if(immersed || !stencil || boundary.order!=std::vector<Step>{Step::Physical,Step::Halo,Step::Reconstruct})
                throw std::runtime_error(boundary.id+": expected one bound velocity-pressure stencil after physical BC and halo");
            immersed=&*boundary.viscousWall;
        } else walls_.emplace_back(boundary,mesh_,visible,nullptr,edges);
    }
    const bool distributed=runtime_ && runtime_->distributed();
    std::shared_ptr<const FDM::ScalarEquationData> pressure;
    for(const auto& need:call.physicalResources) {
        if(!need.fields || !need.fields->cellVolumeBoundary)throw std::runtime_error("Cell equation lacks its boundary resource contract");
        const auto& instance=equationData(services,need.id);auto data=instance.data.lock();
        if(!data || data->target!=need.fields->target)throw std::runtime_error("Missing cell field resource: "+need.id);
        auto& backing=equationField(realized,{data->target},mesh_,true,true);
        FieldPort port{&backing,data,std::vector<unsigned char>(mesh_.TotalSize(),0)};
        for(const auto& bc:data->cellBoundary)for(int cell:bc.cells) {
            if(cell<0 || cell>=mesh_.TotalSize())throw std::runtime_error("Cell boundary outside geometry");
            port.boundary[cell]=1;
        }
        for(auto kind:{FDM::ScalarBoundaryKind::ZeroGradient,FDM::ScalarBoundaryKind::FixedValue})
            for(std::size_t i=0;i<data->cellBoundary.size();++i) {
                const auto& bc=data->cellBoundary[i];
                if(bc.kind!=kind) continue;
                if(data->target==call.target.symbol && std::any_of(walls_.begin(),walls_.end(),
                    [&](const auto& wall){return wall.projectsVelocity(bc.patch);})) continue;
                port.ordinary.push_back(i);
            }
        std::array<bool,6> projected{};
        if(responseRequired && data->target==contract_.potential) {
            const auto velocity=fields_.at(0).data.lock();
            if(!velocity) throw std::runtime_error("Missing pressure response velocity boundary port");
            pressure=data;
            bool consistent=true;
            for(int d=0;d<3;++d)
                consistent=consistent && velocity->activeDimensions[d]==Math::isDirectionActiveIndex(d)
                           && pressure->activeDimensions[d]==velocity->activeDimensions[d];
            for(const auto& wall:walls_) {
                if(wall.pressureOpening()) {
                    const int side=wall.bindOpening(mesh_,*velocity,*data,port.projectedHalo);
                    fields_.front().sides.at(side)=false;
                } else projected.at(wall.bindPressure(mesh_,velocity->cellBoundary,port.boundary))=true;
            }
            {
                const int g=mesh_.NG(),n[]={mesh_.NX(),mesh_.NY(),mesh_.NZ()};
                for(int k=g;k<g+mesh_.NZ();++k) for(int j=g;j<g+mesh_.NY();++j) for(int i=g;i<g+mesh_.NX();++i) {
                    const auto cell=mesh_.getIdx(i,j,k);
                    consistent=consistent && port.boundary[cell]==fields_.front().boundary[cell];
                    if(!walls_.empty() && port.boundary[cell]) {
                        const int pos[]={i,j,k};
                        bool outside=false;
                        for(int d=0;d<3;++d) if(data->activeDimensions[d])
                            outside=outside || pos[d]==g || pos[d]==g+n[d]-1;
                        if(!outside) throw std::invalid_argument("Interior cell sets cannot supply a plane compatibility boundary");
                    }
                }
            }
            if(distributed?runtime_->globalMinimum(consistent?1.:0.)<.5:!consistent)
                throw std::invalid_argument(call.source.occurrence+": pressure response needs matching U and p exterior nodes and active mesh directions");
        }
        const int g=mesh_.NG(),n[3]={mesh_.NX(),mesh_.NY(),mesh_.NZ()};
        for(int axis=0;axis<3;++axis)if(data->activeDimensions[axis] && n[axis]>1)for(int side=0;side<2;++side) {
            bool physical=true;
            const int a=(axis+1)%3,b=(axis+2)%3;
            int point[3]={g,g,g};
            point[axis]+=side*(n[axis]-1);
            for(point[b]=g;physical && point[b]<g+n[b];++point[b])
                for(point[a]=g;physical && point[a]<g+n[a];++point[a])
                    physical=port.boundary[mesh_.getIdx(point[0],point[1],point[2])]!=0;
            // 相容端点参与覆盖检查。交线上横向零梯度从已发布的壁压取值，不沿相容面法向取样。
            port.sides[2*axis+side]=physical && !projected[2*axis+side];
            if(need.fields->boundaryRequired && !distributed && !physical)throw std::runtime_error("Missing complete cell boundary: "+data->target);
        }
        fields_.push_back(std::move(port));
    }
    physical_=fields_.front().view;
    if(physical_->components!=3)throw std::runtime_error("CellExplicit requires actual three-component backing");
    const auto targetData=fields_.front().data.lock();
    if(!targetData)throw std::runtime_error(call.source.occurrence+": expired target boundary data");
    std::vector<int> candidates;
    bool valid=true;
    const int g=mesh_.NG();
    for(int k=g;k<g+mesh_.NZ();++k)for(int j=g;j<g+mesh_.NY();++j)for(int i=g;i<g+mesh_.NX();++i) {
        const int cell=mesh_.getIdx(i,j,k);
        if(boundary()[cell] || mesh_.CellFlag(i,j,k)!=FLUID_CELL)continue;
        if(distributed)valid=valid && mesh_.globalDofId(i,j,k)>=0;
        if(!distributed || mesh_.isGlobalDofOwner(i,j,k))cells_.push_back(cell);
        if(distributed && (responseRequired || contract_.advectionWeight>0))candidates.push_back(cell);
    }
    const double ready=valid && !cells_.empty()?1.:0.;
    if((distributed?runtime_->globalMinimum(ready):ready)<.5)
        throw std::runtime_error(call.source.occurrence+": cell equation requires valid GlobalDof identities and owned interior rows on every partition");
    bool orthogonal=true;
    for(int cell:cells_)for(int axis=0;axis<3;++axis)if(call.physicalResources.front().fields->boundaryRequired && targetData->activeDimensions[axis] && (axis==0?mesh_.NX():axis==1?mesh_.NY():mesh_.NZ())>1)for(int sign:{-1,1}) {
        const int lower=sign>0?cell:Discretization::CellEquation::detail::adjacent(mesh_,cell,axis,-1);
        const int upper=Discretization::CellEquation::detail::adjacent(mesh_,lower,axis,1);
        const auto area=Discretization::CellEquation::detail::faceArea(mesh_,axis,lower);
        int i,j,k,ni,nj,nk;mesh_.getIJK(lower,i,j,k);mesh_.getIJK(upper,ni,nj,nk);
        const double d[3]={mesh_.X(ni,nj,nk)-mesh_.X(i,j,k),mesh_.Y(ni,nj,nk)-mesh_.Y(i,j,k),mesh_.Z(ni,nj,nk)-mesh_.Z(i,j,k)};
        double dot=0,a2=0,d2=0;for(int c=0;c<3;++c){dot+=area[c]*d[c];a2+=area[c]*area[c];d2+=d[c]*d[c];}
        orthogonal=orthogonal && a2>0 && d2>0 && std::abs(dot)/std::sqrt(a2*d2)>=1.0-1.0e-8;
    }
    if(distributed?runtime_->globalMinimum(orthogonal?1.:0.)<.5:!orthogonal)
        throw std::runtime_error(call.source.occurrence+": cell stencil requires an orthogonal structured grid");
    if(immersed) links_.emplace(mesh_,cells_,boundary(),*stencil,immersed->mu,immersed->method.momentum,immersed->forceDensity);
    if(responseRequired) {
        if(!pressure || contract_.potential.empty())throw std::runtime_error("This cell equation has no scalar gradient response: "+call.source.occurrence);
        candidate_.resize(std::size_t(mesh_.TotalSize())*3);
    }
    if(responseRequired || contract_.advectionWeight>0)
        bindFaces(*targetData,pressure.get(),distributed?candidates:cells_);
    for(const auto index:contract_.terms) {
        const auto& term=numerical.operators.at(index);
        terms_.push_back({&term,term.primitiveSource.bind()});
    }
    if(runtime_ && runtime_->distributed() && std::any_of(terms_.begin(),terms_.end(),[](const auto& term){return term.compiled->viscousForm==FDM::ViscousForm::DeviatoricStress;}))
        throw std::runtime_error("Cell stress arithmetic-face publication currently needs one serial patch; canonical MPI traction exchange is not implemented: "+call.source.occurrence);
    retainWorking_=realized.requestsView(call.target.symbol,System::StateViewKind::Working);
    if(retainWorking_) {
        working_.resize((size_t)mesh_.TotalSize()*3);
        const auto storage=call.target.kind==System::TargetKind::Working?call.target.workspace:call.viewOutputs.at(0).storage;
        workingView_=State::workspaceView(storage,physical_->blockId,mesh_,working_,3,physical_->haloDepth,physical_->stages);
        workingView_.requireReadable=[this]{interval_.require(state_,call_.source.occurrence);if(!ready_)throw std::runtime_error("Unpublished/expired Working view: "+call_.source.occurrence);};
        workingView_.revision=[this]{return revision_;};
        workingView_.write=[this](int cell,int component,double value){working_.at((size_t)component*mesh_.TotalSize()+cell)=value;++revision_;};
        workingView_.prepareSpatial=[this](double time){workingView_.requireReadable();if(time!=state_.time)throw std::runtime_error("Working cell input has a different interval");prepareOutput(workingView_);};
        realized.bindView(call.target.symbol,System::StateViewKind::Working,workingView_);
    }
    if(!call.temporalResidual)for(std::size_t n=0;n<fields_.size();++n)fields_[n].view->prepareSpatial=[this,n](double time){
        if(time!=state_.time)throw std::runtime_error("Cell boundary preparation time differs from current interval");prepareField(fields_[n],*fields_[n].view);
    };
    if(call.temporalResidual || (responseRequired && numerical.projectedStages())) {
        increments_.resize(numerical.time.recipe.historyCount());
        for(auto& rate:increments_)rate.resize(std::size_t(mesh_.TotalSize())*3);
    }
    if(call.temporalResidual) {
        old_.resize((size_t)mesh_.TotalSize()*3);stage_.resize(old_.size());
        oldView_=State::workspaceView(call.oldTimeWorkspace,physical_->blockId,mesh_,old_,3);
        stageView_=State::workspaceView(call.stageWorkspace,physical_->blockId,mesh_,stage_,3);
        stageView_.requireReadable=[this]{realized_.requireStageRead(nextStage_,evaluationTime_);};
        stageView_.revision=[this]{return revision_;};
        stageView_.prepareSpatial=[this](double time){stageView_.requireReadable();if(time!=evaluationTime_)throw std::runtime_error("Cell Stage boundary time mismatch");prepareField(fields_.front(),stageView_);};
        if(realized.requestsView(call.target.symbol,System::StateViewKind::OldTime))realized.bindView(call.target.symbol,System::StateViewKind::OldTime,oldView_);
        for(int n=0;n<numerical.time.recipe.stageCount();++n)realized.bindView(call.target.symbol,System::StateViewKind::Stage,stageView_,n);
    }

}
void CellEquationExecution::prepareField(FieldPort& port,State::DistributedFieldView& view,
        const State::DistributedFieldView* velocity) {
    const auto data=port.data.lock();if(!data)throw std::runtime_error("Expired cell boundary resource");
    const bool working=&view==&workingView_ || &view==&stageView_;
    const auto revision=working?revision_:realized_.revision(data->target);
    if(working && preparedRevision_==revision && preparedTime_==evaluationTime_)return;
    const bool project=hasCoupledBoundary() && data->target==contract_.potential;
    if(project && !velocity)velocity=physical_;
    const auto velocityRevision=project?(velocity==&workingView_?revision_:realized_.revision(call_.target.symbol)):0;
    if(!working && port.prepared==revision && port.time==evaluationTime_
        && (!project || (wallVelocity_==velocity && wallRevision_==velocityRevision)))return;
    if(project) {
        if(velocity->requireReadable) velocity->requireReadable();
        for(const auto& wall:walls_) wall.apply(*velocity,view);
    } else if(data->target==call_.target.symbol) {
        for(const auto& wall:walls_) if(wall.pressureOpening()) wall.applyVelocity(view);
    }
    for(auto index:port.ordinary) {
        const auto& bc=data->cellBoundary[index];
        for(int cell:bc.cells) {
            if(!port.projectedHalo.empty() && port.projectedHalo[cell]) continue;
            const int donor=Discretization::CellEquation::detail::inwardCell(mesh_,cell,port.sides);
            for(int c=0;c<view.components;++c)view.write(cell,c,bc.kind==FDM::ScalarBoundaryKind::FixedValue?bc.value.at(c):view.read(donor,c));
        }
    }
    const int g=mesh_.NG();for(int k=0;k<mesh_.MZ();++k)for(int j=0;j<mesh_.MY();++j)for(int i=0;i<mesh_.MX();++i) {
        int ci=std::clamp(i,g,g+mesh_.NX()-1),cj=std::clamp(j,g,g+mesh_.NY()-1),ck=std::clamp(k,g,g+mesh_.NZ()-1);
        if((i==ci && j==cj && k==ck) || mesh_.isCommunicationHalo(i,j,k))continue;
        const int to=mesh_.getIdx(i,j,k);
        if(!port.projectedHalo.empty() && port.projectedHalo[to])continue;
        for(int c=0;c<view.components;++c)view.write(to,c,view.read(mesh_.getIdx(ci,cj,ck),c));
    }
    bool finite=true;for(int cell=0;cell<mesh_.TotalSize();++cell)for(int c=0;c<view.components;++c)finite=std::isfinite(view.read(cell,c)) && finite;
    if(runtime_)finite=runtime_->globalMinimum(finite?1.0:0.0)>.5;
    if(!finite)throw std::runtime_error("Nonfinite cell field before canonical COPY");
    if(runtime_)runtime_->synchronizeTransient({view});
    if(project) {
        if(links_) links_->publish(*velocity,view);
        wallVelocity_=velocity;
        wallRevision_=velocityRevision;
    }
    if(working){preparedRevision_=revision_;preparedTime_=evaluationTime_;}
    else {port.prepared=realized_.revision(data->target);port.time=evaluationTime_;}
}
void CellEquationExecution::prepareOutput(State::DistributedFieldView& view,bool force) {
    if(force){if(&view==&workingView_)preparedRevision_=~0ULL;else fields_.front().prepared=~0ULL;}prepareField(fields_.front(),view);
}
void CellEquationExecution::prepareResponseBoundary(State::DistributedFieldView& velocity,BoundaryUpdate update) {
    // 独立边界保留原来的同步点。相容端口只在串行绑定，可复用 Rhie–Chow 已读的同一对版本。
    if(update==BoundaryUpdate::VelocityChanged && !hasCoupledBoundary()) return;
    if(update==BoundaryUpdate::Read) prepareOutput(velocity,!hasCoupledBoundary());
    // 松弛就地改变两个内点场。相容壁先发布 U，再用同一轮 U,p 更新壁压和分侧样本。
    if(update==BoundaryUpdate::PairChanged && hasCoupledBoundary()) prepareOutput(velocity,true);
    for(auto& field:fields_) if(auto data=field.data.lock();data && data->target==contract_.potential) {
        if(update!=BoundaryUpdate::Read || !hasCoupledBoundary()) field.prepared=~0ULL;
        prepareField(field,*field.view,&velocity);
        if(update==BoundaryUpdate::PairChanged && !hasCoupledBoundary()) prepareOutput(velocity,true);
        return;
    }
    throw std::runtime_error("Missing bound cell boundary input: "+contract_.potential);
}
void CellEquationExecution::bindInputs(const FluxReaders& readers) {
    if(inputsBound_)throw std::runtime_error("Cell inputs already bound: "+call_.source.occurrence);
    const auto useOf=[&](std::string_view symbol)->const System::StateUse& {
        const auto found=std::find_if(call_.stateUses.begin(),call_.stateUses.end(),[&](const auto& input){return input.symbol==symbol;});
        if(found==call_.stateUses.end())throw std::runtime_error("Missing cell STATE input: "+std::string(symbol));
        return *found;
    };
    for(auto& bound:terms_) {
        const auto& term=*bound.compiled;
        if(term.fieldSource.bind) {
            std::vector<System::FieldSource::Reader> reads;
            for(const auto& use:term.fieldSource.inputs)reads.push_back(realized_.reader(use,numerical_.time.recipe.stageCount()));
            bound.source=[value=term.fieldSource.bind(std::move(reads))](const Field& field,int i,int j,int k,const Vector3&) {
                const int cell=field.getIdx(i,j,k);
                return Vector3(value(cell,0),value(cell,1),value(cell,2));
            };
        }
        if(!term.coefficientState.empty()) {
            const auto& use=useOf(term.coefficientState);
            bound.coefficient=realized_.spatialReader(use,mesh_,numerical_.time.recipe.stageCount());
            const auto estimate=readers.coefficientBounds.find(use.symbol);
            if(estimate!=readers.coefficientBounds.end())
                stressBounds_.push_back([maximum=estimate->second,weight=std::abs(term.coefficient)] {
                    return (4./3.)*weight*maximum();
                });
            const auto& symbol=*realized_.at(use.symbol).descriptor;
            bound.prepareCoefficient=symbol.storageBinding!=System::StorageBinding::TransientWorkspace
                && (use.version==System::StateVersion::Stage || use.kind==System::TargetKind::Working
                    || (call_.temporalResidual && use.version==System::StateVersion::Current));
        }
    }
    for(const auto& gradient:contract_.gradients)
        gradients_.push_back(realized_.spatialReader(useOf(gradient.input),mesh_,numerical_.time.recipe.stageCount()));
    inputsBound_=true;
}
void CellEquationExecution::begin() {if(preparedStep_==state_.step)throw std::runtime_error("Repeated physical interval preparation: "+call_.source.occurrence);preparedStep_=state_.step;evaluationTime_=state_.time;for(auto& field:fields_)field.prepared=~0ULL;interval_={};updated_=-1;ready_=assembled_=false;base_=nullptr;}
void CellEquationExecution::bindFaces(const FDM::ScalarEquationData& velocity,const FDM::ScalarEquationData* pressure,
        const std::vector<int>& candidates) {
    namespace Cell=Discretization::CellEquation;
    const int total=mesh_.TotalSize();
    const bool distributed=runtime_ && runtime_->distributed();
    // 标记跟随全局点 COPY。本地遍历掩码保持本地，不能把远端活动 halo 当作已遍历的行。
    enum : std::int64_t { Active=1, Exterior=2, FixedVelocity=4, FixedPressure=8 };
    std::vector<std::int64_t> role(total,0);
    std::vector<unsigned char> local(total,0);
    for(int cell:candidates) {role[cell]=Active;local[cell]=1;}
    for(const auto& bc:velocity.cellBoundary)for(int cell:bc.cells) {
        role[cell]|=Exterior;
        if(bc.kind==FDM::ScalarBoundaryKind::FixedValue)role[cell]|=FixedVelocity;
    }
    if(pressure) {
        for(const auto& bc:pressure->cellBoundary)if(bc.kind==FDM::ScalarBoundaryKind::FixedValue)
            for(int cell:bc.cells)role.at(cell)|=FixedPressure;
    }
    if(distributed)runtime_->synchronizeIdentifiers(mesh_,physical_->blockId,role);
    if(pressure) {
        pressureDirichlet_.resize(total);
        for(int i=0;i<total;++i)pressureDirichlet_[i]=(role[i]&FixedPressure)!=0;
    }
    if(contract_.advectionWeight>0)advectiveFlux_.resize(std::size_t(total)*3);
    const auto& active=velocity.activeDimensions;
    const int shape[]={mesh_.NX(),mesh_.NY(),mesh_.NZ()};
    std::size_t capacity=0;
    for(int d=0;d<3;++d)if(active[d])
        capacity+=candidates.size()+std::size_t(shape[(d+1)%3])*shape[(d+2)%3];
    faces_.reserve(capacity);
    bool missing=false,conflicting=false;
    const auto localRow=[&](int i,int j,int k){return local[mesh_.getIdx(i,j,k)]!=0;};
    for(int cell:candidates) {
        int i,j,k;mesh_.getIJK(cell,i,j,k);
        missing=missing || !(role[cell]&Active);
        Discretization::forEachOwnedFaceAt(mesh_,i,j,k,active,distributed,localRow,
            [&](int axis,int x,int y,int z) {
                const int lower=mesh_.getIdx(x,y,z);
                const int upper=mesh_.getIdx(x+(axis==0),y+(axis==1),z+(axis==2));
                const bool blocked=links_ && links_->blocked(axis,lower);
                const int other=cell==lower?upper:lower;
                const int boundary=(role[other]&Active) || blocked ? -1 : other;
                const bool fixed=boundary>=0 && (role[boundary]&FixedVelocity);
                const bool open=boundary>=0 && (role[boundary]&FixedPressure);
                missing=missing || (boundary>=0 && !(role[boundary]&Exterior));
                conflicting=conflicting || (fixed && open);
                faces_.push_back({lower,upper,boundary,static_cast<unsigned char>(axis),fixed,open,blocked});
            });
    }
    // 所有分区在进入下一次通信前对绑定失败达成一致。
    const double issue=missing?2.:(conflicting?1.:0.);
    const double invalid=distributed?runtime_->globalMaximum(issue):issue;
    if(invalid>0.)throw std::invalid_argument(call_.source.occurrence+(invalid>1.?
        ": a cell face lacks an active neighbour, bound velocity boundary or immersed closure":
        ": a prescribed velocity face cannot also carry the current pressure-opening correction"));
    if(pressure) {
        faceMetrics_.reserve(faces_.size());
        for(const auto& f:faces_) {
            int i,j,k;mesh_.getIJK(f.lower,i,j,k);
            const auto metric=Numerics::CanonicalFace::geometry(mesh_,f.axis,i,j,k);
            faceMetrics_.push_back({metric.cofactor,metric.area,
                f.hasPressureResponse()?Cell::detail::spacing(mesh_,f.axis,f.lower):0.});
        }
    }
}

void CellEquationExecution::synchronizeFaces(std::vector<double>& values,State::ExchangeKind kind) const {
    const bool finite=std::all_of(values.begin(),values.end(),[](double value){return std::isfinite(value);});
    if(runtime_?runtime_->globalMinimum(finite?1.:0.)<.5:!finite)
        throw std::runtime_error(call_.source.occurrence+": nonfinite face resource before canonical COPY");
    if(runtime_ && runtime_->distributed()) {
        auto view=State::workspaceView("face."+call_.source.occurrence,physical_->blockId,mesh_,values,3,kind,State::FieldLocation::Face);
        runtime_->synchronizeTransient({view});
    }
}

void CellEquationExecution::prepareAdvection(const State::DistributedFieldView& input) {
    if(advectiveFlux_.empty())return;
    Discretization::CellEquation::candidateFlux(input,faces_,candidate_.empty()?nullptr:&faceMetrics_,advectiveFlux_);
    if(runtime_ && runtime_->distributed())synchronizeFaces(advectiveFlux_,State::ExchangeKind::CanonicalFaceFlux);
}
double CellEquationExecution::stepSize() {
    evaluationTime_=state_.time;
    prepareOutput(*physical_);

    prepareAdvection(*physical_);
    double stressBound=0;
    for(const auto& estimate:stressBounds_)stressBound+=estimate();
    return transportLimit(advectiveFlux_,{},stressBound);
}
double CellEquationExecution::transportLimit(const std::vector<double>& flux,
        const std::vector<Discretization::CellEquation::Contribution>& published,double stressBound) const {
    namespace Cell=Discretization::CellEquation;
    double limit=numerical_.dt.maxDeltaT;
    const auto data=fields_.front().data.lock();
    if(!data)throw std::runtime_error("Expired cell CFL field port");
    for(int cell:cells_) {
        // Sum the outgoing upwind and diffusive diagonal rates over the same
        // oriented faces used by the RHS. Jac is the inverse cell volume.
        double rate=0;
        for(int axis=0;axis<3;++axis) if(data->activeDimensions[axis]) {
            for(int sign:{-1,1}) {
                const int lower=sign>0?cell:Cell::detail::adjacent(mesh_,cell,axis,-1);
                if(!flux.empty()) {
                    const double q=sign*flux[Discretization::cellFaceIndex(mesh_,axis,lower)];
                    if(!std::isfinite(q))throw std::runtime_error("Invalid cell CFL face flux");
                    rate+=contract_.advectionWeight*std::max(0.0,q);
                }
                double diffusivity=contract_.diffusivity+stressBound;
                for(const auto& term:published)if(term.coefficient) {
                    const int upper=Cell::detail::adjacent(mesh_,lower,axis,1);
                    const double a=term.coefficient->read(lower,0),b=term.coefficient->read(upper,0);
                    if(!(a>=0 && b>=0) || !std::isfinite(a+b))
                        throw std::runtime_error("Invalid published stress viscosity in cell CFL");
                    diffusivity+=(4./3.)*std::abs(term.weight)*(.5*(a+b));
                }
                if(diffusivity>0) {
                    const auto area=Cell::detail::faceArea(mesh_,axis,lower);
                    rate+=diffusivity*std::hypot(area[0],area[1],area[2])
                        /Cell::detail::spacing(mesh_,axis,lower);
                }
            }
        }
        int i,j,k;mesh_.getIJK(cell,i,j,k);
        rate*=mesh_.Jac(i,j,k);
        if(!std::isfinite(rate) || rate<0)throw std::runtime_error("Invalid cell CFL rate");
        if(rate>0)limit=std::min(limit,numerical_.dt.cfl/rate);
    }
    if(runtime_)limit=runtime_->globalMinimum(limit);
    if(!std::isfinite(limit) || limit<=0)throw std::runtime_error("Invalid cell time-step bound");return limit;
}
double CellEquationExecution::momentumResponse() const {
    // 该编译契约只接受常数除数。空间变化的动量对角需要独立的插值与通信声明。
    const double response=responseInterval()/contract_.capacityValue;
    if(candidate_.empty() || !(response>0.) || !std::isfinite(response))
        throw std::runtime_error("Invalid pressure response interval/capacity: "+call_.source.occurrence);
    return response;
}
void CellEquationExecution::assemble() {
    if(!inputsBound_ || preparedStep_!=state_.step || !(state_.dt>0))throw std::runtime_error("Cell RHS without prepared physical interval");
    if(interval_.step<0)interval_.open(state_,call_.source.occurrence);
    interval_.require(state_,call_.source.occurrence);
    if(numerical_.projectedStages()) {
        assembleProjection();
        assembled_=true;
        return;
    }
    evaluate(*physical_);
    if(!candidate_.empty())for(int cell:cells_)for(int c=0;c<3;++c){const auto at=(size_t)c*mesh_.TotalSize()+cell;candidate_[at]=fixedTimeCandidate(base_?base_->at(at):physical_->read(cell,c),state_.dt*withoutGradient_[at]);}
    assembled_=true;
}
void CellEquationExecution::evaluate(State::DistributedFieldView& input) {
    if(!inputsBound_)throw std::runtime_error("Cell input readers not bound: "+call_.source.occurrence);
    if(input.requireReadable)input.requireReadable();
    if(!call_.temporalResidual)for(auto& field:fields_)prepareField(field,*field.view);
    const auto data=fields_.front().data.lock();if(!data)throw std::runtime_error("Expired cell field port");
    prepareAdvection(input);
    Discretization::CellEquation::Stencil stencil{input,mesh_,advectiveFlux_,data->activeDimensions};
    stencil.links=links();
    std::vector<Discretization::CellEquation::Contribution> terms;
    for(const auto& bound:terms_) {
        const auto& term=*bound.compiled;
        State::DistributedFieldView* coefficient=nullptr;
        if(bound.coefficient) {
            coefficient=&bound.coefficient();
            if(coefficient->geometry!=&mesh_ || coefficient->components!=1)
                throw std::runtime_error("Stress coefficient view differs from the target geometry or scalar shape: "+term.coefficientState);
            if(bound.prepareCoefficient) {
                if(!coefficient->prepareSpatial)throw std::runtime_error("Stress coefficient lacks actual-version boundary preparation: "+term.coefficientState);
                coefficient->prepareSpatial(evaluationTime_);
            }
        }
        terms.push_back({term.primitiveSpatial,bound.source,term.coefficient,coefficient,term.constantCoefficient,term.viscousForm});
    }
    if(numerical_.projectedStages() || std::any_of(terms.begin(),terms.end(),[](const auto& t){return t.coefficient!=nullptr;})) {
        const double limit=transportLimit(advectiveFlux_,terms);
        if(state_.dt>limit*(1+64*std::numeric_limits<double>::epsilon()))
            throw std::runtime_error("Published cell transport CFL exceeded at "+call_.source.occurrence+
                " dt="+std::to_string(state_.dt)+" limit="+std::to_string(limit));
    }
    if(numerical_.projectedStages()) {
        // 压力梯度属于阶段约束的迭代未知量。当前速度的显式贡献只取一次。
        Discretization::CellEquation::evaluate(stencil,cells_,terms,{},rhs_);
        return;
    }
    std::vector<Discretization::CellEquation::GradientContribution> gradients;
    for(std::size_t index=0;index<contract_.gradients.size();++index) {
        const auto& term=contract_.gradients[index];
        auto& view=gradients_[index]();
        // Current Physical Step ports have been prepared above. Other views
        // must prepare their own backing, at this call's evaluation time.
        if(call_.temporalResidual || std::none_of(fields_.begin(),fields_.end(),[&](const auto& port){return port.view==&view;})) {
            if(!view.prepareSpatial)throw std::runtime_error("Missing selected gradient boundary: "+call_.source.occurrence+" / "+term.input);
            view.prepareSpatial(evaluationTime_);
        }
        gradients.push_back({&view,term.kernel,term.weight,term.divisor});
    }
    Discretization::CellEquation::evaluate(stencil,cells_,terms,gradients,rhs_,candidate_.empty()?nullptr:&withoutGradient_);
}
void CellEquationExecution::advance() {
    interval_.require(state_,call_.source.occurrence);
    if(!assembled_)throw std::runtime_error("Cell advance before RHS: "+call_.source.occurrence);
    auto* output=physical_;
    if(retainWorking_) {
        for(int cell=0;cell<mesh_.TotalSize();++cell)for(int c=0;c<3;++c)working_[(size_t)c*mesh_.TotalSize()+cell]=physical_->read(cell,c);
        output=&workingView_;
    }
    const auto* base=stageCandidateReady_?&candidate_:base_;
    const double interval=responseInterval();
    for(int cell:cells_) for(int c=0;c<3;++c) {
        const auto at=(size_t)c*mesh_.TotalSize()+cell;
        const auto value=base?base->at(at):physical_->read(cell,c);
        output->write(cell,c,fixedTimeCandidate(value,interval*rhs_[at]));
    }
    if(output==physical_)fields_.front().prepared=~0ULL;
    prepareOutput(*output);
    if(retainWorking_){++revision_;preparedRevision_=revision_;}
    ready_=retainWorking_;updated_=state_.step;assembled_=false;
    // Rhie–Chow 下一步读取预测速度与压力梯度。记录响应代次前先完成该版本的物理壁压。
    prepareResponseBoundary(*output,BoundaryUpdate::VelocityChanged);
    if(call_.target.kind==System::TargetKind::Physical){copyToPhysical();state_.distributed.markModified(physical_->name,physical_->blockId);}
    predictionRevision_=retainWorking_?revision_:realized_.revision(call_.target.symbol);
    ++generation_;
    if(!contract_.potential.empty())potentialRevision_=realized_.revision(contract_.potential);
}
void CellEquationExecution::copyToPhysical() {
    if(retainWorking_)for(int cell=0;cell<mesh_.TotalSize();++cell)for(int c=0;c<3;++c)physical_->write(cell,c,workingView_.read(cell,c));
}
void CellEquationExecution::requireResponse() const {
    interval_.require(state_,call_.source.occurrence);
    if(candidate_.empty() || updated_!=state_.step || predictionRevision_!=(retainWorking_?revision_:realized_.revision(call_.target.symbol))
        || (!contract_.potential.empty() && potentialRevision_!=realized_.revision(contract_.potential)))
        throw std::runtime_error("Expired/unpublished response occurrence: "+call_.source.occurrence);
}
void CellEquationExecution::accept() const {
    interval_.require(state_,call_.source.occurrence);
    if(updated_!=state_.step || (numerical_.projectedStages() &&
       (nextStage_!=numerical_.time.recipe.stageCount() || projectionDt_!=0.)))
        throw std::runtime_error("Incomplete cell result in this physical step: "+call_.source.occurrence);
}
void CellEquationExecution::freezeBase() {
    if(call_.temporalResidual || frozenStep_==state_.step || preparedStep_!=state_.step)
        throw std::runtime_error("Invalid/repeated fixed-time snapshot: "+call_.source.occurrence);
    if(interval_.step<0)interval_.open(state_,call_.source.occurrence);
    snapshotValues(*physical_,old_);frozenStep_=state_.step;fixedIteration_=0;
    if(numerical_.projectedStages()) {
        nextStage_=0;
        projectionDt_=0.;
        stageCandidateReady_=false;
    }
}
void CellEquationExecution::beginFixedIteration() {
    interval_.require(state_,call_.source.occurrence);
    if(frozenStep_!=state_.step)throw std::runtime_error("Missing fixed-time entry snapshot: "+call_.source.occurrence);
    snapshotValues(*physical_,previousIterate_);++fixedIteration_;
    base_=!numerical_.projectedStages() && fixedIteration_>1?&old_:nullptr;
}
void CellEquationExecution::beginProjectionStage(const Run::ExecutionContext& context) {
    interval_.require(state_,call_.source.occurrence);
    const auto& time=numerical_.time.recipe;
    time.requireProviderStages(context.stageCount);
    if(!numerical_.projectedStages() || !hasFrozenBase() || context.stageIndex!=nextStage_ ||
       projectionDt_!=0. || assembled_ || stageCandidateReady_)
        throw std::logic_error("Invalid pressure stage entry: "+call_.source.occurrence);
    projectionDt_=time.responseWeight(nextStage_)*state_.dt;
    if(!(projectionDt_>0.) || !std::isfinite(projectionDt_))
        throw std::runtime_error("Pressure projection requires a positive finite stage response");
    evaluationTime_=state_.time+time.stage(nextStage_).abscissa*state_.dt;
    fixedIteration_=0;
    ready_=false;
    updated_=-1;
    prepareResponseBoundary(*physical_,BoundaryUpdate::Read);
}

void CellEquationExecution::assembleProjection() {
    if(!(projectionDt_>0.) || assembled_) throw std::logic_error("Predictor outside an active projection stage");
    const auto& time=numerical_.time.recipe;
    const int total=mesh_.TotalSize();
    if(!stageCandidateReady_) {
        evaluate(*physical_);
        // H_i 保存当前阶段不含本次压力梯度的速度。RK4 的历史列来自已完成的约束求解。
        for(int cell:cells_) for(int c=0;c<3;++c) {
            const auto at=(size_t)c*total+cell;
            candidate_[at]=explicitValue(time,nextStage_,state_.dt,old_[at],physical_->read(cell,c),rhs_[at],
                [&](int n){return increments_[n][at];});
            if(!std::isfinite(candidate_[at])) throw std::runtime_error("Nonfinite pressure-free RK candidate");
        }
        stageCandidateReady_=true;
    } else prepareResponseBoundary(*physical_,BoundaryUpdate::Read);
    // 冻结 H_i 后每轮只更新约束项。与压力修正及 Rhie–Chow 使用同一 β_i Δt/ρ。
    const auto& gradient=contract_.gradients.at(0);
    auto& p=gradients_.at(0)();
    if(p.requireReadable) p.requireReadable();
    for(int cell:cells_) {
        const auto g=gradient.kernel(mesh_,p,cell,links());
        for(int c=0;c<3;++c) rhs_[(size_t)c*total+cell]=gradient.weight/gradient.divisor*g[c];
    }
}

void CellEquationExecution::endProjectionStage(const Run::ExecutionContext& context) {
    interval_.require(state_,call_.source.occurrence);
    const auto& time=numerical_.time.recipe;
    time.requireProviderStages(context.stageCount);
    if(context.stageIndex!=nextStage_ || !stageCandidateReady_ || !(projectionDt_>0.) ||
       updated_!=state_.step || assembled_)
        throw std::logic_error("Incomplete pressure projection stage: "+call_.source.occurrence);
    // RK4 的前三个输出均为 U^n + β_i Δt K_i。只保留已校正的 K_i，末次组合不再被读取。
    if(nextStage_<time.historyCount()) {
        for(int cell:cells_) for(int c=0;c<3;++c) {
            const auto at=(size_t)c*mesh_.TotalSize()+cell;
            const double rate=(physical_->read(cell,c)-old_[at])/projectionDt_;
            if(!std::isfinite(rate)) throw std::runtime_error("Nonfinite projected velocity rate");
            increments_[nextStage_][at]=rate;
        }
    }
    ++nextStage_;
    projectionDt_=0.;
    stageCandidateReady_=false;
    evaluationTime_=state_.time+time.outputAbscissa(context.stageIndex)*state_.dt;
    prepareResponseBoundary(*physical_,BoundaryUpdate::Read);
}

void CellEquationExecution::snapshot() {
    begin();interval_.open(state_,call_.source.occurrence);nextStage_=0;
    snapshotValues(*physical_,old_);
    stage_=old_;++revision_;preparedRevision_=~0ULL;
}
void CellEquationExecution::prepareStage(const Run::ExecutionContext& context) {
    numerical_.time.recipe.requireProviderStages(context.stageCount);
    if(context.stageIndex!=nextStage_)throw std::runtime_error("Cell stage order mismatch: "+call_.source.occurrence);
    evaluationTime_=state_.time+numerical_.time.recipe.stage(nextStage_).abscissa*state_.dt;
    prepareField(fields_.front(),stageView_);
}
void CellEquationExecution::evaluateStage(const Run::ExecutionContext& context) {
    interval_.require(state_,call_.source.occurrence);realized_.requireStageRead(context.stageIndex,evaluationTime_);
    evaluate(stageView_);
}
void CellEquationExecution::advanceStage(const Run::ExecutionContext& context) {
    realized_.requireStageAdvance(context.stageIndex,evaluationTime_);
    const auto& time=numerical_.time.recipe;
    const int n=context.stageIndex;
    for(int cell:cells_)for(int c=0;c<3;++c) {
        const auto at=std::size_t(c)*mesh_.TotalSize()+cell;
        stage_[at]=explicitValue(time,n,state_.dt,old_[at],stage_[at],rhs_[at],
            [&](int previous){return increments_[previous][at];});
    }
    // 当前 RHS 为本调用私有。所有参与者完成求值后移交存储，下次求值重写整列。
    if(n<time.historyCount())increments_.at(n).swap(rhs_);
    ++revision_;++nextStage_;
}
void CellEquationExecution::validatePublish() {
    if(nextStage_!=numerical_.time.recipe.stageCount())throw std::runtime_error("Incomplete cell recipe: "+call_.source.occurrence);
    evaluationTime_=state_.time+state_.dt;prepareField(fields_.front(),stageView_);
    for(double value:stage_)if(!std::isfinite(value))throw std::runtime_error("Nonfinite cell final state");
}
void CellEquationExecution::publish() {
    for(int cell=0;cell<mesh_.TotalSize();++cell)for(int c=0;c<3;++c)physical_->write(cell,c,stage_[(size_t)c*mesh_.TotalSize()+cell]);
    state_.distributed.markModified(physical_->name,physical_->blockId);nextStage_=-1;
}
BoundEquation bindCell(const EquationBindingInput& input) {
    const auto& call=input.call;
    const bool responseRequired=input.numerical.facePrediction
        && input.numerical.facePrediction->response==call.source.occurrence;
    const auto owner=std::make_shared<CellEquationExecution>(call,input.numerical,input.state,input.services,input.views,responseRequired,input.boundaries);
    if(responseRequired && !input.ports.momentumResponses.emplace(call.source.occurrence,owner).second)
        throw std::runtime_error("Repeated momentum response owner: "+call.source.occurrence);
    BoundEquation bound;
    bound.connect=[owner](const FluxReaders& readers){owner->bindInputs(readers);};
    if(call.temporalResidual) {
        auto& cb=bound.stage;
        cb.identity=call.source.occurrence;
        cb.stepSize=[owner]{return owner->stepSize();};
        cb.snapshot=[owner]{owner->snapshot();};
        cb.prepare=[owner](const auto& c){owner->prepareStage(c);};
        cb.rhs=[owner](const auto& c){owner->evaluateStage(c);};
        cb.advance=[owner](const auto& c){owner->advanceStage(c);};
        cb.validatePublish=[owner]{owner->validatePublish();};
        cb.publish=[owner]{owner->publish();};
        return bound;
    }
    bound.interval.prepare=[owner]{owner->begin();};
    bound.interval.stepSize=[owner]{return owner->stepSize();};
    bound.interval.accept=[owner]{owner->accept();};
    if(responseRequired && (input.numerical.projectedStages() || System::requiresOperation(input.requirements,System::OpIds::PressureStepBegin)))
        bound.interval.snapshot=[owner]{owner->freezeBase();};
    bound.install=[owner,step=&call](Run::OpRegistry& ops) {
        const auto& assemble=step->fragment.children.at(0);
        const auto& advance=step->fragment.children.at(1);
        ops.bind(assemble.operation,assemble.provider,[owner]{owner->assemble();});
        ops.bind(advance.operation,advance.provider,[owner]{owner->advance();});
    };
    return bound;
}
}
