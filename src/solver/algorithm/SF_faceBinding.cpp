/// @file SF_faceBinding.cpp
/// @brief 将预测速度及动量响应接入面通量构造，并管理预测与校正通量的发布。

#include "SF_faceBinding.h"
#include "core/system/SF_operationIds.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
namespace SF::SolverAlgorithm {
BoundEquation bindFaceFlux(const EquationBindingInput& input) {
    const auto* call=&input.call;
    const auto& contract=call->faceFlux;
    if(!contract || contract->corrected)
        throw std::runtime_error("Face prediction binder requires a compiled prediction: "+call->source.occurrence);
    auto& ports=input.ports;
    BoundEquation bound;
    bound.attach=[call,&ports,&state=input.state,&views=input.views,runtime=input.services.executionRuntime] {
        const auto& face=*call->faceFlux;
        if(ports.faces)
            throw std::runtime_error("Multiple independent face layouts/owners are not implemented: "+call->source.occurrence);
        const auto predictor=ports.momentumResponses.find(face.response);
        if(predictor==ports.momentumResponses.end() || !runtime)
            throw std::runtime_error("Missing face response occurrence/runtime: "+face.response);
        ports.faces=std::make_shared<FaceFluxExecution>(*call,predictor->second,state,*runtime,views);
        ports.momentumResponses.erase(predictor);
    };
    bound.install=[call,&ports](Run::OpRegistry& ops) {
        if(!ports.faces)throw std::runtime_error("Face prediction was not attached: "+call->source.occurrence);
        ops.bind(call->faceFlux->publication,call->backendProvider,[owner=ports.faces]{owner->predict();});
    };
    return bound;
}

FaceFluxExecution::FaceFluxExecution(const System::CompiledEquationCall& call,std::shared_ptr<CellEquationExecution> predictor,
        State::StateBundle& state,FDM::IExecutionRuntime& runtime,System::StateRealization& realized)
    :call_(call),contract_(*call.faceFlux),predictor_(std::move(predictor)),state_(state),runtime_(runtime) {
    const auto& contract=contract_;
    auto& u=realized.at(contract.velocity);auto& p=realized.at(contract.numericalInputs.at(1));
    if(u.fields.size()!=1 || p.fields.size()!=1 || !u.fields[0] || !p.fields[0] || u.fields[0]->components!=3 || p.fields[0]->components!=1
        || !p.fields[0]->read || u.fields[0]->geometry!=p.fields[0]->geometry || u.fields[0]->blockId!=p.fields[0]->blockId
        || predictor_->physical().name!=u.fields[0]->name || predictor_->call().source.occurrence!=contract.response)
        throw std::runtime_error("RhieChow input shape/geometry/response backing mismatch: "+contract.response);
    physical_=u.fields[0];pressure_=p.fields[0];auto& geometry=*physical_->geometry;const int total=geometry.TotalSize();
    predicted_.assign((size_t)total*3,0);response_.assign((size_t)total*3,0);
    if(realized.requestsView(contract.symbol,System::StateViewKind::Physical))corrected_.assign((size_t)total*3,0);
    const auto& faces=predictor_->faces();
    const auto* equation=System::cellEquation(predictor_->call());
    if(predictor_->faceMetrics().size()!=faces.size() || !equation || equation->potential!=contract.numericalInputs.at(1))
        throw std::runtime_error("Rhie-Chow face geometry or pressure port differs from momentum response: "+contract.response);
    gradientNeeded_.assign(total,0);
    pressureGradient_.resize(total);
    for(std::size_t i=0;i<faces.size();++i) {
        const auto& f=faces[i];
        if(f.boundary>=0)exteriorFaces_.push_back(i);
        if(f.hasPressureResponse())gradientNeeded_[f.lower]=gradientNeeded_[f.upper]=1;
    }
    predictedView_.name=contract.storage;predictedView_.blockId=physical_->blockId;predictedView_.geometry=&geometry;
    predictedView_.location=State::FieldLocation::Face;predictedView_.exchange=State::ExchangeKind::CanonicalFaceFlux;predictedView_.components=1;
    predictedView_.write=[](int,int,double){throw std::runtime_error("Face output is writable only by its selected numerical operation");};
    predictedView_.requireReadable=[this]{requirePrediction();};
    predictedView_.revision=[this]{return predictionGeneration_;};
    predictedView_.read=[this](int face,int){requirePrediction();return predicted_.at(face);};
    realized.bindView(contract.symbol,System::StateViewKind::Working,predictedView_);
    if(realized.requestsView(contract.symbol,System::StateViewKind::Physical)) {
        correctedView_=predictedView_;correctedView_.name=realized.at(contract.symbol).descriptor->storageKey;
        correctedView_.requireReadable=[this]{requireCorrected();};
        correctedView_.revision=[this]{return generation_;};
        correctedView_.read=[this](int face,int){correctedView_.requireReadable();return corrected_.at(face);};
        realized.bindView(contract.symbol,System::StateViewKind::Physical,correctedView_);
    }
}
void FaceFluxExecution::requireInterval() const {
    interval_.require(state_,"step="+call_.source.occurrence+" equation="+call_.source.equation+" target="+contract_.symbol);
}
void FaceFluxExecution::beginEpoch() {
    interval_.open(state_,contract_.symbol);
    invalidateFaces();
}
void FaceFluxExecution::invalidateFaces() {
    requireInterval();
    predictedReady_=correctedReady_=false;
    epochGeneration_=generation_;
}
void FaceFluxExecution::requireCorrected() const {
    requireInterval();
    if(!correctedReady_ || generation_<=epochGeneration_)
        throw std::runtime_error("Unpublished corrected face flux: "+contract_.symbol);
}
void FaceFluxExecution::reconstruct(std::vector<double>& destination,const State::DistributedFieldView& velocity) {
    // 同一固定支撑下，速度和压力改变只影响通量。阶段系数或步长改变才可能更新矩阵。
    const double r=predictor_->momentumResponse();
    bool changed=momentumResponse_!=r;
    if(runtime_.distributed())changed=runtime_.globalMaximum(changed?1.:0.)>.5;
    // 梯度属于本次压力和边界样本版本。只在本轮相邻面之间复用，不跨越校正或松弛。
    const auto& geometry=*physical_->geometry;
    for(int cell=0;cell<geometry.TotalSize();++cell)if(gradientNeeded_[cell])
        pressureGradient_[cell]=Discretization::CellEquation::centralGradient(
            geometry,*pressure_,cell,predictor_->links());
    Pressure::RhieChow::construct(velocity,*pressure_,r,predictor_->faces(),predictor_->faceMetrics(),
        pressureGradient_,destination,changed?&response_:nullptr);
    if(changed) {
        predictor_->synchronizeFaces(response_,State::ExchangeKind::CanonicalFaceCoefficient);
        momentumResponse_=r;
        ++responseRevision_;
    }
    predictor_->synchronizeFaces(destination,State::ExchangeKind::CanonicalFaceFlux);
}
void FaceFluxExecution::predict() {
    if(interval_.step!=state_.step)beginEpoch();
    requireInterval();predictor_->requireResponse();
    if(consumed_==predictor_->generation())throw std::runtime_error("RhieChow response already consumed: "+contract_.response);
    auto& input=contract_.velocityView==System::TargetKind::Working?predictor_->working():predictor_->physical();
    if(input.requireReadable)input.requireReadable();
    // Cell completion has already prepared these exact inputs; do not refresh mathematics here.
    reconstruct(predicted_,input);
    if(!corrected_.empty())corrected_=predicted_;
    consumed_=predictor_->generation();++predictionGeneration_;predictedReady_=true;correctedReady_=false;
}
void FaceFluxExecution::requirePrediction() const {requireInterval();if(!predictedReady_)throw std::runtime_error("Unpublished predicted face flux: "+contract_.symbol);}
bool FaceFluxExecution::hasPressureOpening() const {
    return std::any_of(exteriorFaces_.begin(),exteriorFaces_.end(),
        [&](std::size_t index){return predictor_->faces()[index].pressureOpen;});
}
void FaceFluxExecution::requireBalancedBoundaryFlux() const {
    // 内部有向面在连续性方程求和时严格相消。补偿求和避免长边界的累加误差冒充净流量。
    double net=0.,roundoff=0.,magnitude=0.;
    for(auto index:exteriorFaces_) {
        const auto& face=predictor_->faces()[index];
        const auto slot=Discretization::cellFaceIndex(*physical_->geometry,face.axis,face.lower);
        const double outward=(face.boundary==face.lower?-1.:1.)*corrected_.at(slot);
        const double increment=outward-roundoff;
        const double updated=net+increment;
        roundoff=(updated-net)-increment;
        net=updated;
        magnitude+=std::abs(outward);
    }
    if(runtime_.distributed()) {
        // 只有真实外面的规范持有者贡献一次，分区缝两端均为活动行。
        std::vector<double> sums{net,magnitude};
        runtime_.globalSum(sums);
        net=sums[0];
        magnitude=sums[1];
    }
    if(!std::isfinite(net) || !std::isfinite(magnitude) ||
       std::abs(net)>128.*std::numeric_limits<double>::epsilon()*magnitude) {
        std::ostringstream error;
        error<<"All-Neumann pressure correction requires balanced boundary volume flux before fixing the reference row. "
             <<"Net outward flux="<<net<<" m^3/s, sum of absolute fluxes="<<magnitude<<" m^3/s.";
        throw std::runtime_error(error.str());
    }
}
void FaceFluxExecution::publishCorrected() {requireInterval();if(corrected_.empty())throw std::runtime_error("No corrected face output requested: "+contract_.symbol);if(!correctedReady_)++generation_;correctedReady_=true;}
double FaceFluxExecution::published(std::string_view symbol,int axis,int lower) const {
    if(symbol!=contract_.symbol || axis<0 || axis>2)throw std::runtime_error("Missing published face resource: "+std::string(symbol));
    if(!correctedView_.requireReadable)throw std::runtime_error("No corrected publication is declared for face resource: "+contract_.symbol);
    correctedView_.requireReadable();const auto value=corrected_.at(Discretization::cellFaceIndex(*physical_->geometry,axis,lower));
    if(!std::isfinite(value))throw std::runtime_error("Nonfinite published face flux");return value;
}
}
