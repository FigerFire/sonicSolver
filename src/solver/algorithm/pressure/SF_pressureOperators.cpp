/// @file SF_pressureOperators.cpp
/// @brief Structured constant-density pressure operations.

#include "solver/algorithm/pressure/SF_pressureOperators.h"
#include "solver/algorithm/SF_iteration.h"
#include "solver/linearAlgebra/SF_distributedRowMap.h"

#include "methods/numerics/structured/SF_vectorCalculus.h"
#include "solver/discretization/pressure/SF_rhieChow.h"
#include "core/mesh/SF_dimension.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <unordered_map>
#include <stdexcept>

namespace SF::Pressure {

PressureOperators::PressureOperators(
        PressureOperatorConfig config,
        SolverAlgorithm::FaceFluxExecution& faces)
    : config_(std::move(config)), faces_(faces),predictor_(faces.predictor()),
      hByA_(predictor_.candidate()),physicalSides_(predictor_.sides()),cells_(predictor_.cells()),boundaryCell_(predictor_.boundary()),
      pressureDirichlet_(predictor_.pressureDirichlet()),iterationVelocity_(predictor_.previousIterate()),predictedFlux_(faces.predicted()),
      faceResponse_(faces.response()),correctedFlux_(faces.corrected()) {}

void PressureOperators::bind(System::StateRealization& state,FDM::IExecutionRuntime& runtime) {
    runtime_=&runtime;
    velocity_=physicalVelocity_=&predictor_.physical();pressure_=&faces_.pressure();geometry_=velocity_->geometry;
    const auto& rho=state.at("rho");
    if(!rho.descriptor || !rho.descriptor->constantValue || !std::isfinite(*rho.descriptor->constantValue)
        || *rho.descriptor->constantValue<=0)throw std::runtime_error("Pressure correction needs positive declared rhoConst");
    correction_.assign(geometry_->TotalSize(),0);
    correctionView_=State::workspaceView("pressureCorrection",pressure_->blockId,*geometry_,correction_,1,pressure_->haloDepth,pressure_->stages);
    state.bindView("deltaP",System::StateViewKind::Correction,correctionView_);
    initializeNumbering();
}

void PressureOperators::requireCollectively(bool valid,const char* reason) const {
    if (!runtime_ || runtime_->globalMinimum(valid?1.0:0.0)<0.5)
        throw std::runtime_error(reason);
}

void PressureOperators::synchronize(State::DistributedFieldView& view) {
    bool valid=true;
    for (int cell=0;cell<view.geometry->TotalSize();++cell)
        for (int component=0;component<view.components;++component)
            valid=std::isfinite(view.read(cell,component)) && valid;
    requireCollectively(valid,"Non-finite pressure state/workspace before halo or canonical COPY.");
    runtime_->synchronizeTransient({view});
}

void PressureOperators::synchronize(std::vector<double>& values,int count,
                                     State::ExchangeKind kind) {
    auto view=State::workspaceView("pressureWorkspace",velocity_->blockId,
        *geometry_,values,count,kind);
    synchronize(view);
}

LinearAlgebra::GlobalDofId PressureOperators::dof(int cell) const {
    return LinearAlgebra::GlobalDofId::make(LinearAlgebra::GlobalDofSpace::Pressure,
        entityOfCell_.at((size_t)cell));
}

void PressureOperators::initializeNumbering() {
    const int total=geometry_->TotalSize();
    entityOfCell_.assign((size_t)total,-1);
    for (int cell:cells_) {
        int i=0,j=0,k=0;
        geometry_->getIJK(cell,i,j,k);
        entityOfCell_[cell]=runtime_->distributed()?geometry_->globalDofId(i,j,k):cell;
    }
    runtime_->synchronizeIdentifiers(*geometry_,velocity_->blockId,entityOfCell_);
    const auto range=LinearAlgebra::numberOwnedCells(*geometry_,velocity_->blockId,*runtime_,cells_,backendRow_);
    std::vector<std::pair<LinearAlgebra::GlobalDofId,std::int64_t>> entries;
    for (int cell=0;cell<total;++cell)
        if (backendRow_[(size_t)cell]>=0)
            entries.push_back({dof(cell),backendRow_[(size_t)cell]});
    numbering_=std::make_unique<LinearAlgebra::StaticDistributedNumbering>(
        range.first,range.last,range.total,entries);
    pressureSolver_=std::make_unique<LinearAlgebra::DistributedLinearSystem>(
        config_.pressureLinear,*numbering_);
    // 只有与方程行相连的定压面才向矩阵贡献对角项。单独的角点不能消除压力零空间。
    hasDirichlet_=runtime_->globalMaximum(faces_.hasPressureOpening()?1.0:0.0)>0.5;
    if(predictor_.links()) checkPressureComponents();
    bindPressureRows(LinearAlgebra::referenceEntity(*geometry_,*runtime_,cells_,range.total,config_.reference.referenceCell));
}

void PressureOperators::bindPressureRows(std::int64_t referenceEntity) {
    // 列取决于连通性和规范编号。此处尚未预测，不能用未发布的响应是否为零猜测拓扑。
    rhsReady_ = false;
    matrixRevision_.reset();
    pressureMatrix_.rows.clear();
    pressureMatrix_.rows.reserve(cells_.size());
    pressureColumns_.assign(cells_.size(), PressureColumns{});
    blockedFaces_.clear();
    for (const auto& face : predictor_.faces())
        if (face.blocked) blockedFaces_.push_back(faceIndex(face.axis,face.lower));
    localReferenceCell_=-1;
    const auto isReference = [&](int cell) {
        return !hasDirichlet_ && entityOfCell_[cell] == referenceEntity;
    };
    for (std::size_t index = 0; index < cells_.size(); ++index) {
        const int cell = cells_[index];
        auto& row = pressureMatrix_.rows.emplace_back(dof(cell));
        auto& slots = pressureColumns_[index];
        slots.reference = isReference(cell);
        if (slots.reference) {
            localReferenceCell_=cell;
            row.add(row.row(), 1.0);
            continue;
        }
        for (int axis = 0; axis < 3; ++axis) {
            if (!Math::isDirectionActiveIndex(axis)) continue;
            for (int sign : {-1, 1}) {
                const int neighbour = adjacent(cell, axis, sign);
                const int lower = sign > 0 ? cell : neighbour;
                auto& column = slots.neighbour[2 * axis + (sign > 0)];
                if (const auto* links = predictor_.links(); links && links->blocked(axis, lower)) {
                    column = PressureColumns::fixedFlux;
                } else if (!solved(neighbour)) {
                    column = pressureDirichlet_[neighbour] ? PressureColumns::diagonalOnly
                                                          : PressureColumns::fixedFlux;
                } else if (isReference(neighbour)) {
                    column = PressureColumns::diagonalOnly;
                } else {
                    column = static_cast<std::int8_t>(row.add(dof(neighbour), 0.0));
                }
            }
        }
        slots.diagonal = static_cast<std::int8_t>(row.add(row.row(), 0.0));
    }
}

// 截断连接可能把流体分成数个独立区域。现有压力系统只有一个全局参考行，
// 或在每个连通区域都有定压开口时无需参考行。不能靠求解器容忍奇异性。
void PressureOperators::checkPressureComponents() const {
    const auto& links=*predictor_.links();
    std::vector<unsigned char> seen(geometry_->TotalSize(),0);
    std::vector<int> work;
    int components=0;
    for(int seed:cells_) {
        if(seen[seed]) continue;
        ++components;
        bool open=false;
        seen[seed]=1;
        work.push_back(seed);
        while(!work.empty()) {
            const int cell=work.back();
            work.pop_back();
            bool connected=false;
            for(int d=0;d<3;++d) if(Math::isDirectionActiveIndex(d)) for(int sign:{-1,1}) {
                const int to=adjacent(cell,d,sign);
                if(links.blocked(d,sign>0?cell:to)) continue;
                if(!solved(to)) {
                    if(pressureDirichlet_.at(to)) open=connected=true;
                    continue;
                }
                connected=true;
                if(!seen[to]) {
                    seen[to]=1;
                    work.push_back(to);
                }
            }
            if(!connected) throw std::invalid_argument("Immersed pressure node has no open pressure link: "+std::to_string(cell));
        }
        if(!open && (hasDirichlet_ || components>1))
            throw std::invalid_argument("Immersed geometry creates a pressure component without its own reference: node "+std::to_string(seed));
    }
}

void PressureOperators::restoreGauge() {
    if (hasDirichlet_) return;
    const double reference=localReferenceCell_>=0?pressure_->read(localReferenceCell_,0):0.;
    const double shift=config_.reference.referencePressure-runtime_->globalSum(reference);
    for (int cell:cells_)
        pressure_->write(cell,0,pressure_->read(cell,0)+shift);
}

int PressureOperators::adjacent(int cell,int axis,int sign) const {
    return Discretization::CellEquation::detail::adjacent(*geometry_,cell,axis,sign);
}

bool PressureOperators::solved(int cell) const {
    return cell>=0 && cell<geometry_->TotalSize() && backendRow_[(size_t)cell]>=0;
}

std::size_t PressureOperators::faceIndex(int axis,int lowerCell) const {
    return Discretization::cellFaceIndex(*geometry_,axis,lowerCell);
}

void PressureOperators::applyVelocityBoundary() {predictor_.prepareOutput(*velocity_,true);}

void PressureOperators::applyPressureBoundary() {
    predictor_.prepareResponseBoundary(*velocity_,SolverAlgorithm::CellEquationExecution::BoundaryUpdate::PotentialChanged);
}

std::array<double,3> PressureOperators::gradient(
        const std::vector<double>& values,int cell) const {
    int i=0,j=0,k=0;
    geometry_->getIJK(cell,i,j,k);
    const auto g=CENTRAL2::gradSampled(*geometry_,[&](int ii,int jj,int kk) {
        const int to=geometry_->getIdx(ii,jj,kk);
        // 封闭连线上的 δp 采用本侧零法向差。薄板对面的流体压力不属于本侧校正。
        if(const auto* links=predictor_.links();links && links->blocked(ii!=i?0:jj!=j?1:2,std::min(cell,to)))
            return values.at(cell);
        return values.at(to);
    },i,j,k);
    return {g.x,g.y,g.z};
}

double PressureOperators::maxDivergence(
        const std::vector<double>& flux, LinearAlgebra::GlobalDofSystem* balance) const {
    double maximum=0.0;
    bool valid=true;
    for (std::size_t index = 0; index < cells_.size(); ++index) {
        const int cell = cells_[index];
        double net = 0.0;
        for (int axis = 0; axis < 3; ++axis) {
            if (!Math::isDirectionActiveIndex(axis)) continue;
            net += flux.at(faceIndex(axis, cell)) - flux.at(faceIndex(axis, adjacent(cell, axis, -1)));
        }
        // 参考行约束 δp=0，仍须统计该点的实际散度。
        if (balance) balance->rows[index].setRightHandSide(pressureColumns_[index].reference ? 0.0 : -net);
        int i, j, k;
        geometry_->getIJK(cell, i, j, k);
        const double value = net * geometry_->Jac(i, j, k);
        valid=std::isfinite(value) && valid;
        maximum=std::max(maximum,std::abs(value));
    }
    requireCollectively(valid,"Non-finite pressure divergence before globalMaximum.");
    return runtime_->globalMaximum(maximum);
}

double PressureOperators::prepare(double maximumTimeStep) {
    faces_.invalidateCorrected();
    requireCollectively(velocity_ && pressure_ && std::isfinite(maximumTimeStep)
        && maximumTimeStep>0.0,"Pressure prepare requires bound state and positive dt limit.");
    applyPressureBoundary();
    dt_=maximumTimeStep;
    faces_.beginEpoch();
    summary_={};
    fixedTimeActive_=false;
    iterationActive_=false;
    convergenceReady_=false;
    return dt_;
}

void PressureOperators::beginProjectionStage(const Run::ExecutionContext& context) {
    if(iterationActive_ || velocity_!=physicalVelocity_)
        throw std::logic_error("Cannot begin a pressure stage with an incomplete iterate");
    faces_.invalidateFaces();
    velocityUpdated_=pressureUpdated_=false;
    convergenceReady_=false;
    fixedTimeActive_=false;
    summary_={};
    predictor_.beginProjectionStage(context);
}

void PressureOperators::endProjectionStage(const Run::ExecutionContext& context) {
    if(iterationActive_ || velocity_!=physicalVelocity_ || correctedPredictor_!=predictor_.generation()
       || !velocityUpdated_ || !pressureUpdated_)
        throw std::logic_error("Projection did not publish both velocity and pressure from the current correction");
    faces_.requireCorrected();
    predictor_.endProjectionStage(context);
}

void PressureOperators::beginFixedTimeStep() {
    if (!(dt_>0.0) || !velocity_ || !pressure_)
        throw std::runtime_error("Fixed-time pressure step requires prepared state.");
    const int total=geometry_->TotalSize();
    iterationPressure_.resize((size_t)total);
    iterationFlux_.resize(correctedFlux_.size());
    // 首轮面通量来自本次输入场和实际响应区间。前一阶段的响应系数可能不同。
    faces_.reconstruct(correctedFlux_,*velocity_);
    if(!predictor_.hasFrozenBase())throw std::runtime_error("Pressure fixed-time relation requires the ordinary entry snapshot");
    fixedTimeActive_=true;
    candidateContinuityDefect_=0.0;
}

void PressureOperators::beginIteration() {
    if (!fixedTimeActive_ || iterationActive_)
        throw std::runtime_error("Pressure iteration requires one fixed-time step.");
    const int total=geometry_->TotalSize();
    for (int cell=0;cell<total;++cell) {
        iterationPressure_[(size_t)cell]=pressure_->read(cell,0);
    }
    iterationFlux_=correctedFlux_;
    iterationActive_=true;
    predictor_.beginFixedIteration();
}

void PressureOperators::publishVelocity() {
    if(velocity_!=physicalVelocity_) {
        predictor_.copyToPhysical();velocity_=physicalVelocity_;
    }
}

void PressureOperators::preparePressureBoundary() {
    faces_.requirePrediction();
    // 一次预测可以有多次校正。首次读取预测目标，写回后转为同一代次的物理解。
    velocity_=correctedPredictor_==predictor_.generation()?physicalVelocity_:&predictor_.output();
    if(velocity_->requireReadable)velocity_->requireReadable();
    predictor_.prepareResponseBoundary(*velocity_,SolverAlgorithm::CellEquationExecution::BoundaryUpdate::Read);
}

void PressureOperators::assemblePressure() {
    rhsReady_ = false;
    faces_.requirePrediction();
    if (!hasDirichlet_) faces_.requireBalancedBoundaryFlux();
    for (const auto face : blockedFaces_) {
        if (faceResponse_[face] != 0.0 || correctedFlux_[face] != 0.0)
            throw std::runtime_error("Blocked immersed link acquired a pressure response or volume flux");
    }
    summary_.maxDivergenceBefore = maxDivergence(correctedFlux_, &pressureMatrix_);
    const auto revision = faces_.responseRevision();
    if (matrixRevision_ != revision) {
        matrixRevision_.reset();
        updatePressureCoefficients();
        matrixRevision_ = revision;
    }
    traceAssembly();
    rhsReady_ = true;
}

void PressureOperators::updatePressureCoefficients() {
    // 与原装配保持相同的逐轴、先负后正顺序。一个规范列可能收到多个面的贡献。
    for (std::size_t index = 0; index < cells_.size(); ++index) {
        const auto& slots = pressureColumns_[index];
        if (slots.reference) continue;
        const int cell = cells_[index];
        auto& row = pressureMatrix_.rows[index];
        row.clearValues();
        double diagonal = 0.0;
        for (int axis = 0; axis < 3; ++axis) {
            if (!Math::isDirectionActiveIndex(axis)) continue;
            for (int sign : {-1, 1}) {
                const auto column = slots.neighbour[2 * axis + (sign > 0)];
                const int lower = sign > 0 ? cell : adjacent(cell, axis, -1);
                const double coefficient = faceResponse_[faceIndex(axis, lower)];
                if (column == PressureColumns::fixedFlux) {
                    if (coefficient != 0.0)
                        throw std::runtime_error("Fixed-flux face acquired a pressure response.");
                    continue;
                }
                if (!std::isfinite(coefficient) || coefficient <= 0.0)
                    throw std::runtime_error("Pressure face response is invalid.");
                diagonal += coefficient;
                if (column != PressureColumns::diagonalOnly) row.accumulate(column, -coefficient);
            }
        }
        if (!(diagonal > 0.0))
            throw std::runtime_error("Pressure row has no connected faces.");
        row.accumulate(slots.diagonal, diagonal);
    }
}

void PressureOperators::traceAssembly() const {
    const char* directory=std::getenv("SF_PRESSURE_TRACE_DIR");
    if (!directory || !*directory || traceAssemblyIndex_++!=0) return;
    std::filesystem::create_directories(directory);
    std::ofstream output(std::filesystem::path(directory)/(
        "matrix-0-patch-"
        +std::to_string(velocity_->blockId)+".txt"));
    output << std::setprecision(17);
    std::unordered_map<std::int64_t,int> cells;
    for (int cell=0;cell<geometry_->TotalSize();++cell)
        if (solved(cell)) cells.emplace(dof(cell).value(),cell);
    const auto position=[&](LinearAlgebra::GlobalDofId id) {
        int i=0,j=0,k=0;
        geometry_->getIJK(cells.at(id.value()),i,j,k);
        output << geometry_->X(i,j,k) << ' ' << geometry_->Y(i,j,k)
               << ' ' << geometry_->Z(i,j,k);
    };
    for (const auto& row:pressureMatrix_.rows) {
        output << "row "; position(row.row());
        output << ' ' << row.rightHandSide() << '\n';
        for (const auto& entry:row.coefficients()) {
            output << "entry "; position(entry.column);
            output << ' ' << entry.value << '\n';
        }
    }
    if (!output) throw std::runtime_error("Pressure assembly trace write failed.");
}

void PressureOperators::traceState(const char* phase,int step,double time,int stageIndex) const {
    const char* directory=std::getenv("SF_PRESSURE_TRACE_DIR");
    const char* selected=std::getenv("SF_PRESSURE_TRACE_STEP");
    if(!directory || !*directory || !selected || !*selected)return;
    std::size_t parsed=0;const int wanted=std::stoi(selected,&parsed);
    if(selected[parsed]!='\0' || wanted<0)throw std::runtime_error("Invalid pressure trace step");
    if(step!=0 && step!=wanted)return;
    if(runtime_->distributed())throw std::runtime_error("Pressure verification snapshots require serial execution; distributed snapshot ownership is not implemented");
    std::filesystem::create_directories(directory);
    const auto prefix=std::filesystem::path(directory)/("state-"+std::to_string(step)+"-"+std::to_string(traceStateIndex_++)+"-"+phase);
    std::ofstream cells(prefix.string()+".csv");
    cells<<std::setprecision(17)<<"cell,i,j,k,x,y,z,solved,inverseVolume,dt,U0,U1,U2,p,H0,H1,H2,rAU,deltaP";
    if(stageIndex>=0) cells<<",stage,outputTime,responseInterval";
    cells<<'\n';
    for(int cell=0;cell<geometry_->TotalSize();++cell) {
        int i,j,k;geometry_->getIJK(cell,i,j,k);
        cells<<cell<<','<<i<<','<<j<<','<<k<<','<<geometry_->X(i,j,k)<<','<<geometry_->Y(i,j,k)<<','<<geometry_->Z(i,j,k)<<','<<solved(cell)<<','<<geometry_->Jac(i,j,k)<<','<<dt_;
        for(int c=0;c<3;++c)cells<<','<<velocity_->read(cell,c);
        cells<<','<<pressure_->read(cell,0);
        for(int c=0;c<3;++c)cells<<','<<hByA_[(size_t)c*geometry_->TotalSize()+cell];
        cells<<','<<(solved(cell)?faces_.momentumResponse():0.)<<','<<correction_[cell];
        if(stageIndex>=0) cells<<','<<stageIndex+1<<','<<time<<','<<predictor_.responseInterval();
        cells<<'\n';
    }
    std::ofstream faces(prefix.string()+"-faces.csv");
    faces<<std::setprecision(17)<<"axis,lower,upper,Ax,Ay,Az,response,flux,predicted,deltaL,deltaR\n";
    for(std::size_t n=0;n<predictor_.faces().size();++n) {
        const auto& f=predictor_.faces()[n];
        const int axis=f.axis,lower=f.lower,upper=f.upper;
        const auto index=faceIndex(axis,lower);
        const auto& area=predictor_.faceMetrics()[n].area;
        faces<<axis<<','<<lower<<','<<upper<<','<<area[0]<<','<<area[1]<<','<<area[2]<<','<<faceResponse_[index]<<','<<correctedFlux_[index]<<','<<predictedFlux_[index]<<','<<correction_[lower]<<','<<correction_[upper]<<'\n';
    }
    if(std::string_view(phase)=="accepted") {
        std::ofstream matrix(prefix.string()+"-matrix.csv");matrix<<std::setprecision(17)<<"row,column,coefficient,rhs,solution\n";
        for(size_t n=0;n<pressureMatrix_.rows.size();++n) {
            const auto& row=pressureMatrix_.rows[n];
            for(const auto& entry:row.coefficients())matrix<<row.row().value()<<','<<entry.column.value()<<','<<entry.value<<','<<row.rightHandSide()<<','<<pressureResult_.solution.at(n)<<'\n';
        }
        if(!matrix)throw std::runtime_error("Pressure trace matrix write failed");
    }
    if(!cells || !faces)throw std::runtime_error("Pressure trace state write failed");
}

void PressureOperators::solvePressure() {
    velocityUpdated_=pressureUpdated_=false;
    if (!rhsReady_ || !matrixRevision_ || matrixRevision_ != faces_.responseRevision())
        throw std::logic_error("Pressure solve needs a fresh RHS and rows assembled with the current face response.");
    rhsReady_ = false;
    pressureResult_=pressureSolver_->solve(pressureMatrix_, matrixRevision_);
    if (!pressureResult_.converged
        || pressureResult_.solution.size()!=cells_.size())
        throw std::runtime_error("Constant-density pressure solve did not converge.");
    std::fill(correction_.begin(),correction_.end(),0.0);
    for (size_t row=0;row<cells_.size();++row)
        correction_[(size_t)cells_[row]]=pressureResult_.solution[row];
    synchronize(correction_,1);
    // Zero-gradient correction at velocity boundaries preserves the
    // pressure-null-space condition while supplying a centered cell gradient.
    for (size_t cell=0;cell<boundaryCell_.size();++cell) {
        if (!boundaryCell_[cell]) continue;
        correction_[cell]=pressureDirichlet_[cell]
            ? 0.0 : correction_[(size_t)Discretization::CellEquation::detail::inwardCell(*geometry_,(int)cell,physicalSides_)];
    }
    synchronize(correction_,1);
    summary_.iterations=pressureResult_.iterations;
    summary_.relativeResidual=pressureResult_.relativeResidual;
}

void PressureOperators::preparePressureUpdate() {
    for (int cell:cells_) {
        const double updated=pressure_->read(cell,0)+correction_[(size_t)cell];
        if (!std::isfinite(updated))
            throw std::runtime_error("Pressure correction produced non-finite p.");
        pressure_->write(cell,0,updated);
    }
    restoreGauge();
    applyPressureBoundary();
    pressureUpdated_=true;
}

void PressureOperators::correctVelocity() {
    const double response=faces_.momentumResponse();
    for (int cell:cells_) {
        const auto grad=gradient(correction_,cell);
        for (int c=0;c<3;++c) {
            const double corrected=velocity_->read(cell,c)
                -response*grad[(size_t)c];
            if (!std::isfinite(corrected))
                throw std::runtime_error("Velocity correction produced non-finite U.");
            velocity_->write(cell,c,corrected);
        }
    }
    applyVelocityBoundary();
    publishVelocity();
    predictor_.prepareResponseBoundary(*velocity_,SolverAlgorithm::CellEquationExecution::BoundaryUpdate::VelocityChanged);
    predictor_.invalidateWorking();
    correctedPredictor_=predictor_.generation();
    velocityUpdated_=true;
}

void PressureOperators::correctFlux() {
    faces_.invalidateCorrected();
    for(const auto& f:predictor_.faces()) {
        if(!f.hasPressureResponse())continue;
        const auto index=faceIndex(f.axis,f.lower);
        correctedFlux_[index]=RhieChow::correct(correctedFlux_[index],faceResponse_[index],
                                                 correction_[f.lower],correction_[f.upper]);
    }
    predictor_.synchronizeFaces(correctedFlux_,State::ExchangeKind::CanonicalFaceFlux);
    summary_.maxDivergenceAfter=maxDivergence(correctedFlux_);
}

PressureOperationSummary PressureOperators::commitCorrection() {
    if (!std::isfinite(summary_.maxDivergenceAfter))
        throw std::runtime_error("Corrected continuity defect is non-finite.");
    faces_.publishCorrected();
    return summary_;
}

void PressureOperators::applyRelaxation() {
    if (!iterationActive_)
        throw std::runtime_error("Pressure relaxation requires active iteration.");
    faces_.requireCorrected();
    // 已发布的校正通量到此处还没有写入者，直接保留其真实散度作为未松弛候选量。
    candidateContinuityDefect_=summary_.maxDivergenceAfter;
    predictor_.invalidateWorking();
    faces_.invalidateCorrected();
    const int total=geometry_->TotalSize();
    for (int cell:cells_) {
        const double oldPressure=iterationPressure_[(size_t)cell];
        const double relaxedPressure=SolverAlgorithm::relaxSolution(oldPressure,
            pressure_->read(cell,0),config_.pressureRelaxation);
        if (!std::isfinite(relaxedPressure))
            throw std::runtime_error("Pressure relaxation produced non-finite p.");
        pressure_->write(cell,0,relaxedPressure);
        for (int c=0;c<3;++c) {
            const double oldVelocity=
                iterationVelocity_[(size_t)c*(size_t)total+(size_t)cell];
            const double relaxedVelocity=SolverAlgorithm::relaxSolution(oldVelocity,
                velocity_->read(cell,c),config_.velocityRelaxation);
            if (!std::isfinite(relaxedVelocity))
                throw std::runtime_error("Velocity relaxation produced non-finite U.");
            velocity_->write(cell,c,relaxedVelocity);
        }
    }
    restoreGauge();
    predictor_.prepareResponseBoundary(*velocity_,SolverAlgorithm::CellEquationExecution::BoundaryUpdate::PairChanged);
}

void PressureOperators::restoreFluxConsistency() {
    if (!iterationActive_)
        throw std::runtime_error("Flux consistency requires active iteration.");
    if (config_.velocityRelaxation!=1.0
        || config_.pressureRelaxation!=1.0) {
        // A relaxed U/p iterate needs its own Rhie-Chow face state; the
        // unrelaxed candidate flux cannot remain authoritative.
        faces_.reconstruct(correctedFlux_,*velocity_);
        summary_.maxDivergenceAfter=maxDivergence(correctedFlux_);
    }
    faces_.publishCorrected();
}

void PressureOperators::evaluateConvergence() {
    if (!iterationActive_)
        throw std::runtime_error("Pressure convergence requires active iteration.");
    faces_.requireCorrected();
    const int total=geometry_->TotalSize();
    bool valid=true;
    velocityDelta_=pressureDelta_=fluxDelta_=0.0;
    double velocityScale=1.0,pressureScale=1.0;
    const auto observe=[&](double value,double previous,double& maximum) {
        const double difference=std::abs(value-previous);
        valid=std::isfinite(difference) && valid;
        maximum=std::max(maximum,difference);
    };
    for (int cell:cells_) {
        pressureScale=std::max(pressureScale,std::abs(iterationPressure_[cell]));
        observe(pressure_->read(cell,0),iterationPressure_[cell],pressureDelta_);
        for (int c=0;c<3;++c) {
            const double previous=iterationVelocity_[std::size_t(c)*total+cell];
            velocityScale=std::max(velocityScale,std::abs(previous));
            observe(velocity_->read(cell,c),previous,velocityDelta_);
        }
    }
    for (std::size_t n=0;n<correctedFlux_.size();++n)
        observe(correctedFlux_[n],iterationFlux_[n],fluxDelta_);
    requireCollectively(valid,"Non-finite fixed-point difference before globalMaximum.");
    velocityDelta_=runtime_->globalMaximum(velocityDelta_);
    pressureDelta_=runtime_->globalMaximum(pressureDelta_);
    velocityScale=runtime_->globalMaximum(velocityScale);
    pressureScale=runtime_->globalMaximum(pressureScale);
    iterationDelta_=std::max(
        velocityDelta_/velocityScale,pressureDelta_/pressureScale);
    fluxDelta_=runtime_->globalMaximum(fluxDelta_);
    if (!std::isfinite(iterationDelta_)
        || !std::isfinite(fluxDelta_)
        || !std::isfinite(summary_.maxDivergenceAfter))
        throw std::runtime_error("Pressure fixed-point residual is non-finite.");
    convergenceReady_=true;
}

void PressureOperators::endIteration() {
    if (!iterationActive_)
        throw std::runtime_error("Pressure iteration end has no active iteration.");
    iterationActive_=false;
}

void PressureOperators::commitStep() {
    predictor_.invalidateWorking();
    if (iterationActive_)
        throw std::runtime_error("Cannot commit an incomplete pressure iteration.");
    applyVelocityBoundary();
    applyPressureBoundary();
    fixedTimeActive_=false;
}

} // namespace SF::Pressure
