/// @file SF_faceProjection.cpp
/// @brief 由有向面量、势差响应和边界通量装配标量约束行，用同一响应校正规范面。

#include "SF_faceProjection.h"
#include "SF_cartesianRegions.h"

#include "methods/math/discrete/SF_compensatedDot.h"
#include "solver/discretization/SF_cellFace.h"
#include "solver/linearAlgebra/SF_distributedRowMap.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace SF::Pressure {
namespace {

int neighbour(const Field& mesh, int cell, int side) {
    const int stride = side < 2 ? 1 : side < 4 ? mesh.MX() : mesh.MX()*mesh.MY();
    return side % 2 ? cell + stride : cell - stride;
}

double netFlux(const std::vector<double>& u, const std::array<std::size_t,6>& f) {
    return (u[f[1]] - u[f[0]]) + (u[f[3]] - u[f[2]]);
}

} // namespace

void FaceProjection::writeEquationTransfers(std::ostream& out) const {
    if(spacing_ && runtime_.distributed() && copy_==State::ExchangeKind::BoxState)
        out<<" potentialBoxDepth="<<(potentialSharedOnly_?0:1)<<" potentialBatch="<<(potentialLow_.empty()?1:2);
    const auto& stats=solver_->statistics();
    if(stats.equationPackets)
        out<<" equationPackets="<<stats.equationPackets<<" repeatedRowPackets="<<stats.repeatedRowPackets
           <<" symmetricPackets="<<stats.symmetricPackets
           <<" rawEquationScalars="<<stats.rawEquationScalars<<" sentEquationScalars="<<stats.sentEquationScalars;
}

[[noreturn]] void FaceProjection::fail(const char* reason) const {
    const char* name = space_ == LinearAlgebra::GlobalDofSpace::ElectricPotential
        ? "Electric potential and current density"
        : space_ == LinearAlgebra::GlobalDofSpace::MagneticPotentialZ ? "Axial vector potential and Ampere balance"
        : space_ == LinearAlgebra::GlobalDofSpace::MagneticProjection ? "Three-dimensional magnetic vector potential"
        : space_ == LinearAlgebra::GlobalDofSpace::Temperature ? "Temperature and Fourier heat flux"
        : space_ == LinearAlgebra::GlobalDofSpace::Pressure ? "Pressure and face velocity" : "Scalar face";
    throw std::runtime_error(std::string(name) + " projection: " + reason);
}

void FaceProjection::requireAll(bool valid, const char* reason) const {
    if (runtime_.globalMinimum(valid ? 1. : 0.) < .5) fail(reason);
}

FaceProjection::FaceProjection(Field& mesh, int blockId, FDM::IExecutionRuntime& runtime,
                               const std::vector<int>& ownedCells, const FDM::LinearSolverConfig& linear,
                               const FDM::PressureReference& reference)
    : FaceProjection(mesh,blockId,runtime,ownedCells,linear,LinearAlgebra::GlobalDofSpace::Pressure,
                     reference.referenceCell,reference.referencePressure) {}

FaceProjection::FaceProjection(Field& mesh, int blockId, FDM::IExecutionRuntime& runtime,
                               const std::vector<int>& ownedCells, const FDM::LinearSolverConfig& linear,
                               LinearAlgebra::GlobalDofSpace space, int referenceCell, double referenceValue)
    : FaceProjection(mesh,blockId,runtime,ownedCells,linear,std::nullopt,space,referenceCell,referenceValue,0,State::ExchangeKind::BoxState,nullptr) {}

FaceProjection::FaceProjection(Field& mesh, int blockId, FDM::IExecutionRuntime& runtime,
                               const std::vector<int>& ownedCells, const FDM::LinearSolverConfig& linear,
                               LinearAlgebra::GlobalDofSpace space, int referenceCell, double referenceValue,
                               std::array<double,3> relativeSpacing,int component,State::ExchangeKind copy,
                               const std::vector<unsigned char>* active)
    : FaceProjection(mesh,blockId,runtime,ownedCells,linear,relativeSpacing,space,referenceCell,referenceValue,component,copy,active) {}

FaceProjection::FaceProjection(Field& mesh, int blockId, FDM::IExecutionRuntime& runtime,
                               const std::vector<int>& ownedCells, const FDM::LinearSolverConfig& linear,
                               std::optional<std::array<double,3>> relativeSpacing,
                               LinearAlgebra::GlobalDofSpace space, int referenceCell, double referenceValue,int component,
                               State::ExchangeKind copy,const std::vector<unsigned char>* active)
    : mesh_(mesh), blockId_(blockId), runtime_(runtime), cells_(ownedCells), space_(space), component_(component),
      referenceCell_(referenceCell), referenceValue_(referenceValue), spacing_(relativeSpacing),copy_(copy),
      stencils_(cells_.size()) {
    // 布局与通信视图共用定义。单区输入错误也要参加下方已有的全域合法性检查，不能先行退出。
    std::optional<State::WorkspaceLayout> layout;
    try {layout.emplace(mesh,xyPlane());}
    catch(const std::runtime_error&) {layout.reset();}
    const int g = mesh.NG();
    // 本地数组以 x 为最快方向。保持这一顺序，使串行参考行与分区前的源实体序一致。
    if (!std::is_sorted(cells_.begin(),cells_.end())) std::sort(cells_.begin(),cells_.end());
    const bool distributed = runtime.distributed();
    const bool scalar = space_ == LinearAlgebra::GlobalDofSpace::Pressure ||
                        (spacing_ && space_ == LinearAlgebra::GlobalDofSpace::Temperature) ||
                        space_ == LinearAlgebra::GlobalDofSpace::MagneticPotentialZ ||
                        space_ == LinearAlgebra::GlobalDofSpace::ElectricPotential;
    const bool magnetic3d=space_==LinearAlgebra::GlobalDofSpace::MagneticProjection;
    bool valid = layout && (magnetic3d ? spacing_ && component_>=0 && component_<=3 : scalar && component_==0)
                 && g >= 1 && mesh.periodic.axis < 0 && (!active || (spacing_ && active->size()==layout->stride));
    if(copy_!=State::ExchangeKind::State && copy_!=State::ExchangeKind::BoxState)
        fail("scalar potential COPY requires State or BoxState.");
    if (spacing_) {
        const auto& width=*spacing_;
        valid = valid && space_!=LinearAlgebra::GlobalDofSpace::MagneticPotentialZ &&
                std::all_of(width.begin(),width.end(),[](double h){return std::isfinite(h) && h>=1.;}) &&
                *std::min_element(width.begin(),width.end())==1.;
        for(int d=0;d<3;++d) {
            faceArea_[d]=width[(d+1)%3]*width[(d+2)%3];
            valid=valid && std::isfinite(faceArea_[d]);
        }
    } else valid=valid && (mesh.NZ()==1 || mesh.NZ()==2);
    const int endK=g+(spacing_?mesh.NZ():1);
    if(layout) {
        entity_.assign(layout->stride,-1);
        for (int cell : cells_) {
            if (cell < 0 || cell >= layout->stride) { valid = false; continue; }
            // 平面工作槽去掉 z 向前缀。原网格格号、持有权与串行实体身份仍含物理 k 层。
            const int physical=cell+layout->firstCell();
            int i,j,k;
            mesh.getIJK(physical,i,j,k);
            valid = valid && i >= g && i < g + mesh.NX() && j >= g && j < g + mesh.NY()
                 && k >= g && k < endK && entity_[cell] < 0 && (!distributed || mesh.isGlobalDofOwner(i,j,k));
            entity_[cell] = distributed ? mesh.globalDofId(i,j,k) : physical;
            valid = valid && entity_[cell] >= 0;
        }
    }
    requireAll(valid,spacing_ ?
        "3D requires Pressure, ElectricPotential, Temperature or MagneticProjection (families 0 to 3), nonperiodic owned cells, at least one halo layer and finite "
        "spacing ratios to the minimum width with representable face areas." :
        "requires Pressure, ElectricPotential or MagneticPotentialZ, unique owned xy rows, one halo layer, "
        "a valid MX*MY layout on the first physical plane and nonperiodic topology.");
    const int offset=layout->firstCell();
    if (linear.solutionPrecision == FDM::SolutionPrecision::Compensated)
        potentialLow_.resize(entity_.size());
    if(spacing_ && distributed) {
        // 面两侧分别组装自己的行。已验证所有格宽有限，一次归约同时获得三轴的上界与负下界。
        const auto& h=*spacing_;
        std::vector<double> limits{-h[0],-h[1],-h[2],h[0],h[1],h[2]};
        runtime.globalMaximum(limits);
        for(int d=0;d<3;++d)if(-limits[d]!=limits[d+3])
            fail("3D requires identical global spacing ratios on every partition.");
    }

    // 整数身份和后端行号分别 COPY。外层中仅通信副本有活动行身份，实体号 -1 表示域外。
    runtime.synchronizeIdentifiers(mesh,blockId,entity_,xyPlane());
    std::vector<std::int64_t> backend;
    const auto range = LinearAlgebra::numberOwnedCells(mesh,blockId,runtime,cells_,backend,xyPlane());
    std::vector<std::pair<LinearAlgebra::GlobalDofId,std::int64_t>> entries;
    entries.reserve(cells_.size());
    for (int cell = 0; cell < layout->stride; ++cell) {
        valid = valid && ((entity_[cell] >= 0) == (backend[cell] >= 0));
        if (entity_[cell] >= 0)
            entries.emplace_back(LinearAlgebra::GlobalDofId::make(space_,entity_[cell],component_),backend[cell]);
    }
    if(spacing_)for(int k=g;k<endK;++k)for(int j=g;j<g+mesh.NY();++j)
        for(int i=g;i<g+mesh.NX();++i) {
            const int c=mesh.getIdx(i,j,k);
            valid=valid && ((entity_[c]>=0)==(!active || (*active)[c]!=0));
            if(active && (*active)[c])for(int side=0;side<6;++side) {
                const int t=neighbour(mesh,c,side);
                valid=valid && ((entity_[t]>=0)==((*active)[t]!=0));
            }
        }
    requireAll(valid,"inconsistent entity and row identifiers, or a cell or face neighbour disagrees with the 3D active domain.");
    numbering_ = std::make_unique<LinearAlgebra::StaticDistributedNumbering>(
        range.first,range.last,range.total,entries);
    solver_ = std::make_unique<LinearAlgebra::DistributedLinearSystem>(linear,*numbering_);

    // 规范面持有者未必持有相邻的规范方程行。遍历本块所有活动点（含共享点，不含 halo）。
    const auto local = [&](int i,int j,int k) {
        return i >= g && j >= g && i < g + mesh.NX() && j < g + mesh.NY()
            && k >= g && k < endK && entity_[mesh.getIdx(i,j,k)-offset] >= 0;
    };
    const std::array<bool,3> axes{true,true,spacing_.has_value()};
    faces_.reserve(spacing_ ? 3*cells_.size() + std::size_t(mesh.NX())*mesh.NY()
                              + std::size_t(mesh.NZ())*(mesh.NX()+mesh.NY())
                            : 2*cells_.size() + mesh.NX() + mesh.NY());
    for (int k = g; k < endK; ++k)for (int j = g; j < g + mesh.NY(); ++j)
        for (int i = g; i < g + mesh.NX(); ++i) if (local(i,j,k)) {
            Discretization::forEachOwnedFaceAt(mesh,i,j,k,axes,distributed,local,
                [&](int axis,int x,int y,int z) {
                    const int lower = mesh.getIdx(x,y,z)-offset;
                    const int upper = mesh.getIdx(x+(axis==0),y+(axis==1),z+(axis==2))-offset;
                    const int exterior = entity_[lower]<0 ? -1 : entity_[upper]<0 ? 1 : 0;
                    if (distributed && exterior
                        && !Discretization::ownsOneSidedFace(mesh,axis,lower+offset,(exterior<0?upper:lower)+offset)) return;
                    faces_.push_back({Discretization::cellFaceIndex(entity_.size(),axis,lower),lower,upper,axis,exterior});
                });
        }
    if (distributed && copy_==State::ExchangeKind::BoxState) {
        const bool real = Discretization::physicalFaceEndpoints(mesh,faces_,[&](int c){return entity_[c]>=0;},offset,endK-g);
        potentialSharedOnly_ = runtime.globalMinimum(real ? 1. : 0.) > 0.;
    }
    for (std::size_t i = 0; i < cells_.size(); ++i)
        for (int side = 0; side < sides(); ++side) {
            const int lower = side % 2 ? cells_[i] : neighbour(mesh,cells_[i],side);
            stencils_[i].face[side] = Discretization::cellFaceIndex(entity_.size(),side/2,lower);
        }
}

double FaceProjection::faceCoefficient(double response,int side,const std::array<double,2>* widths) const {
    return spacing_?response*faceArea_[side/2]:widths?response*(*widths)[1-side/2]:response;
}

void FaceProjection::anchorConductors(const std::vector<double>& conductivity,const std::vector<double>& response,
                                      ElectricalRegions& regions,bool weighted,
                                      const std::vector<std::array<double,2>>& relativeWidths,
                                      const std::vector<double>* prescribed) const {
    const auto count=entity_.size();
    requireAll(space_==LinearAlgebra::GlobalDofSpace::ElectricPotential && referenceValue_==0. &&
               (revision_==0 || variableReferences_) && conductivity.size()==count && response.size()==3*count &&
               (relativeWidths.empty() || (!spacing_ && relativeWidths.size()==cells_.size())) &&
               (!prescribed || prescribed->size()==3*count) && (!regions.builds || regions.rows.size()==count),
               "dynamic conductors need one relative electric system, cell conductivity and three face response columns.");
    if(!regions.builds) {
        regions.rows.assign(count,-1);
        // 用户指定的是活动行序号。只在首次定位相应实体，不能把带孔平面的行号当作几何格号。
        if(referenceCell_>=0)
            regions.reference=LinearAlgebra::referenceEntity(mesh_,runtime_,cells_,numbering_->globalSize(),
                                                            referenceCell_,xyPlane());
    }

    // 单区绝对格号与分区前网格实体均沿 x 快顺序递增。只比较次序，不借用随分区重排的后端行号。
    const auto conducting=[&](int c){return entity_[c]>=0 && conductivity[c]>0.;};
    SolverAlgorithm::CartesianRegions graph(mesh_,blockId_,runtime_,cells_,xyPlane(),
        [&](int c){return entity_[c];},conducting,[&](int,int t,int,int){return conducting(t);});
    // 1 专属电极或显式参考格。无强制定标时先跨片选最大对角，再按实体号消除并列。
    // IEEE 非负有限 binary64 的位序就是数值序。反向整数键使两次传播共用精确的正整数 MIN。
    using Key=std::int64_t;
    static_assert(sizeof(Key)==sizeof(double) && std::numeric_limits<double>::is_iec559);
    constexpr Key last=std::numeric_limits<Key>::max();
    std::vector<Key> rank(weighted?cells_.size():0);
    for(int c:cells_)if(graph.parent[c]==c)
        graph.labels[c]=weighted?last:entity_[c]+2;
    bool valid=true;
    for(std::size_t i=0;i<cells_.size();++i) {
        const int c=cells_[i],root=graph.parent[c];
        if(root<0)continue;
        bool anchored=entity_[c]==regions.reference;
        double diagonal=0.;
        const auto* widths=relativeWidths.empty()?nullptr:&relativeWidths[i];
        for(int d=0;d<sides();++d) {
            const double a=response[stencils_[i].face[d]];
            if(entity_[neighbour(mesh_,c,d)]<0 && a>0.)anchored=true;
            if(weighted)diagonal+=faceCoefficient(a,d,widths);
        }
        if(anchored)graph.labels[root]=1;
        if(!weighted)continue;
        if(!std::isfinite(diagonal) || std::signbit(diagonal)){valid=false;continue;}
        Key bits;
        std::memcpy(&bits,&diagonal,sizeof(bits));
        rank[i]=last-bits;
        graph.labels[root]=std::min(graph.labels[root],rank[i]);
    }
    if(weighted)requireAll(valid,"the unconstrained electrical diagonal must be finite and nonnegative.");
    graph.propagate();

    regions.tracksWeights=false;
    if(weighted) {
        bool automatic=false;
        // 不能边读边覆盖根的最优权重，否则同一根下面另一候选的比较会用到实体号。
        for(std::size_t i=0;i<cells_.size();++i) {
            const int c=cells_[i];
            if(graph.parent[c]<0)continue;
            const Key best=graph.labels[c];
            if(best>1)automatic=true;
            rank[i]=best==1?1:rank[i]==best?entity_[c]+2:last;
        }
        regions.tracksWeights=runtime_.globalMaximum(automatic?1.:0.)>0.;
        if(regions.tracksWeights) {
            for(int c:cells_)if(graph.parent[c]==c)graph.labels[c]=last;
            for(std::size_t i=0;i<cells_.size();++i) {
                const int root=graph.parent[cells_[i]];
                if(root>=0)graph.labels[root]=std::min(graph.labels[root],rank[i]);
            }
            graph.propagate();
        }
    }

    if(prescribed) {
        // 浮置导电片的参考格只固定零位，不能吸收净电流。标签 1 仅在有定势端时才代表电源，
        // 全 Neumann 时它代表显式给出的参考格所在片，仍须接受电荷检查。
        std::map<Key,std::array<double,3>> groups;
        for(std::size_t i=0;i<cells_.size();++i) {
            const int c=cells_[i];
            if(graph.parent[c]<0 || (graph.labels[c]==1 && referenceCell_<0))continue;
            const auto* widths=relativeWidths.empty()?nullptr:&relativeWidths[i];
            for(int d=0;d<sides();++d) {
                const auto f=stencils_[i].face[d];
                if(entity_[neighbour(mesh_,c,d)]>=0 || response[f]!=0. || (*prescribed)[f]==0.)continue;
                const double outward=(d%2?1.:-1.)*faceCoefficient((*prescribed)[f],d,widths);
                auto& row=groups[graph.labels[c]];
                const double value=outward-row[1],sum=row[0]+value;
                row[1]=(sum-row[0])-value;
                row[0]=sum;
                row[2]+=std::abs(outward);
                valid=valid && std::isfinite(outward) && outward!=0.;
            }
        }
        std::vector<Key> keys;
        for(const auto& row:groups)keys.push_back(row.first);
        runtime_.globalIdentifierUnion(keys);
        std::vector<double> totals(2*keys.size());
        for(std::size_t i=0;i<keys.size();++i)if(const auto iter=groups.find(keys[i]);iter!=groups.end()) {
            totals[2*i]=iter->second[0];
            totals[2*i+1]=iter->second[2];
        }
        if(!keys.empty())runtime_.globalSum(totals);
        for(std::size_t i=0;i<keys.size();++i) {
            const double net=totals[2*i],magnitude=totals[2*i+1];
            valid=valid && std::isfinite(net) && std::isfinite(magnitude) &&
                  std::abs(net)<=128.*std::numeric_limits<double>::epsilon()*magnitude;
        }
        requireAll(valid,"each floating conductor needs zero net prescribed current. A reference cell cannot supply a return path.");
    }
    regions.inactive=regions.floating=0;
    for(int c:cells_) {
        if(graph.parent[c]<0) {
            regions.rows[c]=Insulating;
            ++regions.inactive;
        } else if(entity_[c]==regions.reference || graph.labels[c]==entity_[c]+2) {
            regions.rows[c]=Datum;
            ++regions.floating;
        } else regions.rows[c]=Conducting;
    }
    if(runtime_.distributed()) {
        runtime_.synchronizeIdentifiers(mesh_,blockId_,regions.rows,xyPlane());
        regions.inactive=runtime_.globalSum(regions.inactive);
        regions.floating=runtime_.globalSum(regions.floating);
    }
    ++regions.builds;
}

void FaceProjection::bindColumns(const std::vector<double>& response) {
    // 正的外面响应把未知量接到已知值。含串联膜阻的温度边界也能定标，给定通量面响应为零。
    bool fixedValue = false;
    for (std::size_t i = 0; i < cells_.size(); ++i)
        for (int side = 0; side < sides(); ++side)
            if (entity_[neighbour(mesh_,cells_[i],side)] < 0 && response[stencils_[i].face[side]] > 0.)
                fixedValue = true;
    hasDirichlet_ = !variableReferences_ && runtime_.globalMaximum(fixedValue ? 1. : 0.) > .5;
    if(!hasDirichlet_ && space_==LinearAlgebra::GlobalDofSpace::MagneticProjection)
        fail("magnetic vector projection needs at least one fixed tangential or half-difference trace");
    if(!hasDirichlet_ && space_==LinearAlgebra::GlobalDofSpace::Temperature)
        fail("steady heat conduction requires positive response to a fixed or ambient boundary temperature");
    if(!hasDirichlet_ && space_==LinearAlgebra::GlobalDofSpace::MagneticPotentialZ)
        fail("fixedValue magneticPotentialZ must reach at least one active boundary face in every connected component");
    std::int64_t anchor = -1;
    if (!variableReferences_ && !hasDirichlet_) {
        requireAll(referenceCell_ >= 0 && referenceCell_ < numbering_->globalSize() && std::isfinite(referenceValue_),
                   "a pure Neumann system requires a valid global reference row and finite reference value.");
        anchor = LinearAlgebra::referenceEntity(mesh_,runtime_,cells_,numbering_->globalSize(),referenceCell_,xyPlane());
    }

    // 纯 Neumann 解相对参考值，参考行和对应的非对角列同时消去，保留矩阵对称性。
    matrix_.rows.clear();
    matrix_.rows.reserve(cells_.size());
    for (std::size_t i = 0; i < cells_.size(); ++i) {
        const int cell = cells_[i];
        auto& stencil = stencils_[i];
        stencil.reference = entity_[cell] == anchor;
        auto& row = matrix_.rows.emplace_back(LinearAlgebra::GlobalDofId::make(space_,entity_[cell],component_));
        row.add(row.row(),stencil.reference ? 1. : 0.);
        for (int side = 0; side < sides(); ++side) {
            auto& slot = stencil.column[side];
            const auto id = entity_[neighbour(mesh_,cell,side)];
            if (id < 0) slot = response[stencil.face[side]] > 0. ? Stencil::fixedValue : Stencil::fixedFlux;
            else if (stencil.reference || id == anchor) slot = Stencil::eliminated;
            else slot = static_cast<std::int8_t>(row.add(LinearAlgebra::GlobalDofId::make(space_,id,component_),0.));
        }
    }
    // 电流绝缘区可随相组成改变。其零势行由每次连通片划分给出，保持全格邻接图。
    if (!variableReferences_) verifyReferences();
    // 非零参考值在实际解的 COPY 范围内恢复。平面矩形角区也有副本，
    // 三维七点模板仅需要轴向邻区。标记和解采用完全相同的发布协议。
    gaugeCells_.clear();
    if (!variableReferences_ && !hasDirichlet_ && referenceValue_ != 0.) {
        if (runtime_.distributed()) {
            std::vector<double> active(entity_.size(),0.);
            for (int cell : cells_) active[cell] = 1.;
            const char* name = space_ == LinearAlgebra::GlobalDofSpace::ElectricPotential
                ? "projection.electricActive" : "projection.active";
            auto mask = potentialView(name,active);
            runtime_.synchronizeTransient({mask});
            for (int cell = 0; cell < static_cast<int>(active.size()); ++cell)
                if (active[cell] == 1.) gaugeCells_.push_back(cell);
        } else {
            gaugeCells_ = cells_;
        }
    }
}

void FaceProjection::verifyReferences() const {
    // 从定值边界或唯一参考点标记连通域。每轮先遍历整个本地连通分量，再跨邻区交换一次。
    std::vector<std::int64_t> reached(entity_.size(),0);
    std::vector<unsigned char> owned(entity_.size(),0);
    std::vector<int> queue;
    for (std::size_t i = 0; i < cells_.size(); ++i) {
        const auto& s = stencils_[i];
        owned[cells_[i]] = 1;
        if (s.reference || std::find(s.column.begin(),s.column.end(),Stencil::fixedValue) != s.column.end()) {
            reached[cells_[i]] = 1;
            queue.push_back(cells_[i]);
        }
    }
    std::int64_t count = 0;
    std::size_t head = 0;
    while (true) {
        while (head < queue.size()) {
            const int cell = queue[head++];
            for (int d = 0; d < sides(); ++d) {
                const int other = neighbour(mesh_,cell,d);
                if (owned[other] && !reached[other]) {
                    reached[other] = 1;
                    queue.push_back(other);
                }
            }
        }
        const auto total = runtime_.globalSum(static_cast<std::int64_t>(queue.size()));
        if (total == numbering_->globalSize()) return;
        if (total == count)
            fail("an active component has neither a prescribed value nor a reference.");
        count = total;
        runtime_.synchronizeIdentifiers(mesh_,blockId_,reached,xyPlane());
        for (int cell : cells_) if (!reached[cell])
            for (int d = 0; d < sides(); ++d) if (reached[neighbour(mesh_,cell,d)]) {
                reached[cell] = 1;
                queue.push_back(cell);
                break;
            }
    }
}

State::DistributedFieldView FaceProjection::potentialView(const char* name, std::vector<double>& values) const {
    auto view=spacing_?State::workspaceView(name,blockId_,mesh_,values,1,copy_):
                       State::xyWorkspaceView(name,blockId_,mesh_,values,1);
    if(copy_==State::ExchangeKind::State)return view;
    view.sharedOnly=potentialSharedOnly_;
    view.boxDepth=potentialSharedOnly_?0:1;
    return view;
}

double FaceProjection::solve(const std::vector<double>& predicted, const std::vector<double>& response,
                             std::vector<double>& potential, std::vector<double>& corrected,
                             const std::vector<std::array<double,2>>& relativeWidths,
                             std::optional<VolumeSource> source,
                             const std::vector<std::int64_t>& electricalRows,
                             const std::vector<double>& knownPressure) {
    const auto count = entity_.size();
    const bool electric = space_ == LinearAlgebra::GlobalDofSpace::ElectricPotential;
    const bool thermal = space_ == LinearAlgebra::GlobalDofSpace::Temperature;
    const bool vectorComponent=space_==LinearAlgebra::GlobalDofSpace::MagneticProjection;
    const bool magnetic = space_ == LinearAlgebra::GlobalDofSpace::MagneticPotentialZ || vectorComponent;
    const bool rectangular = !relativeWidths.empty();
    const bool variable = !electricalRows.empty();
    const bool shifted = !knownPressure.empty();
    const auto guessAt=[&](int c){return shifted?potential[c]-knownPressure[c]:potential[c];};
    const bool layout = (!rectangular || (!spacing_ && relativeWidths.size() == cells_.size()))
        && (!shifted || (space_==LinearAlgebra::GlobalDofSpace::Pressure && knownPressure.size()==count
                         && &knownPressure!=&potential && &knownPressure!=&corrected))
        && (!(magnetic || thermal) || source.has_value())
        && (revision_==0 || variable==variableReferences_)
        && (!variable || (electric && !source && referenceValue_==0. && electricalRows.size()==count))
        && (!source || (source->density.size()==count && source->referenceLength>0. &&
            std::isfinite(source->referenceLength) && &source->density!=&potential && &source->density!=&corrected))
        && predicted.size() == 3*count && response.size() == 3*count && potential.size() == count
        && &corrected != &predicted && &corrected != &response && &corrected != &potential;
    constexpr auto badLayout = "requires distinct output storage, N cell and 3*N face slots (N=MX*MY on the xy plane or TotalSize in 3D), "
                               "width pairs only for planar rectangular rows, and a distinct cell source with finite positive h0 when supplied. "
                               "Variable row types need N slots on a source-free relative electric system throughout its lifetime. "
                               "A known pressure component needs N distinct slots on a pressure projection.";
    if (revision_ == 0) {
        requireAll(layout,badLayout);
        variableReferences_=variable;
        bindColumns(response);
    }

    // 只有外侧面决定纯 Neumann 的总收支。按持有行计数，补偿求和保留进出口抵消精度。
    bool changed = revision_ == 0;
    bool valid = !source || hasDirichlet_;
    double net = 0., compensation = 0., magnitude = 0., oldAnchor = 0., shiftAnchor = 0.;
    for (std::size_t i = 0; layout && i < cells_.size(); ++i) {
        auto& s = stencils_[i];
        const int c=cells_[i];
        if(variable) {
            const auto code=electricalRows[c];
            valid=valid && (code==Conducting || code==Datum || code==Insulating);
            s.reference=code!=Conducting;
        }
        // 面密度乘相同的切向度量后进入两侧的行。行不再除以各自的控制体大小，以保留对称性。
        const auto* widths = rectangular ? &relativeWidths[i] : nullptr;
        if (widths && !((*widths)[0]>0. && (*widths)[1]>0. &&
                        std::isfinite((*widths)[0]) && std::isfinite((*widths)[1]))) {
            valid = false;
            break;
        }
        const auto& f = s.face;
        double rhs = spacing_ ? -((predicted[f[1]]-predicted[f[0]])*faceArea_[0] +
                                   (predicted[f[3]]-predicted[f[2]])*faceArea_[1] +
                                   (predicted[f[5]]-predicted[f[4]])*faceArea_[2])
            : widths ? -((predicted[f[1]]-predicted[f[0]])*(*widths)[1] +
                                      (predicted[f[3]]-predicted[f[2]])*(*widths)[0])
                                  : -netFlux(predicted,f);
        // 二维整行除以 h₀，三维除以 h₀²。相应体源为 S_c A_c/h₀ 或 S_c V_c/h₀²。
        if(source) {
            const double scaled=source->density[cells_[i]]*source->referenceLength;
            rhs+=spacing_?scaled*(*spacing_)[0]*faceArea_[0]:
                widths?scaled*(*widths)[0]*(*widths)[1]:scaled;
        }
        std::array<double,6> coefficient;
        double diagonal = 0.;
        for (int d = 0; d < sides(); ++d) {
            const auto slot = s.face[d];
            const double a=faceCoefficient(response[slot],d,widths);
            coefficient[d] = a;
            diagonal += a;
            if(variable) {
                const bool internal=s.column[d]>=0;
                const int t=neighbour(mesh_,c,d);
                if(internal)valid=valid && (electricalRows[t]==Conducting || electricalRows[t]==Datum ||
                                           electricalRows[t]==Insulating);
                const bool insulated=electricalRows[c]==Insulating || (internal && electricalRows[t]==Insulating);
                // 外侧定势面可以随导体离开而失去电流响应，内面仅在接触绝缘相时切断。
                // 导电格的外侧可以给定非零电流；绝缘格或与其相邻的内面仍必须严格断路。
                valid=valid && std::isfinite(a) && (insulated ? a==0. && predicted[slot]==0. :
                    internal ? a>0. : a>=0. && std::isfinite(predicted[slot]));
                // 对称消列保留相邻导体的原对角，基准相对势为零，无右端修正。
                if(s.reference || (internal && electricalRows[t]!=Conducting))coefficient[d]=0.;
            } else valid = valid && std::isfinite(a) && (s.column[d] == Stencil::fixedFlux ? a == 0. : a > 0.);
            if (!variable && !hasDirichlet_ && s.column[d] == Stencil::fixedFlux) {
                const double value = spacing_ ? predicted[slot]*faceArea_[d/2] :
                    widths ? predicted[slot]*(*widths)[1-d/2] : predicted[slot];
                const double outward = d % 2 ? value : -value;
                const double increment = outward - compensation;
                const double updated = net + increment;
                compensation = (updated - net) - increment;
                net = updated;
                magnitude += std::abs(outward);
            }
        }
        valid = valid && std::isfinite(rhs) && std::isfinite(guessAt(c)) &&
                std::isfinite(diagonal) && (s.reference || diagonal > 0.);
        if (!valid) break; // 本 rank 出错后仍参与同一集体判定，不提交局部矩阵。
        if (s.reference && !variable) {
            oldAnchor = guessAt(c);
            if(shifted)shiftAnchor=knownPressure[c];
        } else {
            auto& row = matrix_.rows[i];
            if (s.reference) {diagonal=1.;rhs=0.;}
            // 固定步长下，远离界面的纯相行通常不变。相等性逐系数判断，不对小变化设容差。
            const auto& previous = row.coefficients();
            bool update = previous[0].value != diagonal;
            for (int d = 0; d < sides() && !update; ++d) if (s.column[d] >= 0)
                update = previous[s.column[d]].value != -coefficient[d];
            if (update) {
                changed = true;
                row.clearValues();
                row.accumulate(0,diagonal);
                for (int d = 0; d < sides(); ++d)
                    if (s.column[d] >= 0) row.accumulate(s.column[d],-coefficient[d]);
            }
            row.setRightHandSide(rhs);
            if (variable || hasDirichlet_) row.setInitialGuess(s.reference?0.:guessAt(c));
        }
    }
    // 代次描述的是本地行的实际值，包含本轮已变更但尚未提交的行。后端统一判定是否上传。
    if (changed) ++revision_;
    // 合并各进程的调用契约和净流量检查。个别进程发现输入过期也要在进入求解前共同退出。
    std::vector<double> totals{net,magnitude,oldAnchor,valid ? 0. : 1.,layout ? 0. : 1.};
    // 仅压力参考格的持有行贡献 P_ref。利用同一轮归约，外压已知时此项恒为零。
    if(shifted)totals.push_back(shiftAnchor);
    runtime_.globalSum(totals);
    if (totals[4] != 0.) fail(badLayout);
    if (totals[3] != 0. || !std::isfinite(totals[2]) || (shifted && !std::isfinite(totals.back())))
        fail(variable?"check conducting rows, relative gauges, positive widths and finite positive responses between conductors, and exact zero current and response on insulating faces.":
             "check finite faces, cells and sources, fixed-value support for a volume source, positive widths and interior response, "
             "and an unchanged set of fixed-value faces.");
    if (!std::isfinite(totals[0]) || !std::isfinite(totals[1]) ||
        std::abs(totals[0]) > 128.*std::numeric_limits<double>::epsilon()*totals[1])
        fail("a pure Neumann system requires zero net prescribed exterior flux.");

    // 只去掉旧解的常数，不改变作为初猜的势差。
    if (!variable && !hasDirichlet_) {
        for (std::size_t i = 0; i < cells_.size(); ++i) {
            const double guess = guessAt(cells_[i]) - totals[2];
            valid = valid && std::isfinite(guess);
            matrix_.rows[i].setInitialGuess(guess);
        }
        requireAll(valid,"nonfinite initial guess relative to its reference.");
    }
    const auto result = solver_->solve(matrix_,revision_);
    const bool paired = !potentialLow_.empty();
    const auto finite = [](double x){return std::isfinite(x);};
    requireAll(result.converged && result.solution.size() == cells_.size() &&
               result.solutionLow.size() == (paired ? cells_.size() : 0) &&
               std::all_of(result.solution.begin(),result.solution.end(),finite) &&
               std::all_of(result.solutionLow.begin(),result.solutionLow.end(),finite),
               "the linear solver did not return all finite parts of a converged solution on every active row.");
    // 给定边界的已知项已经计入 predicted。清掉标定行与所有可能被读到的域外端，
    // 避免把上步未知量再计入压差。三维的最低、最高面也各有一个域外端。
    std::fill(potential.begin(),potential.end(),0.);
    if (paired) std::fill(potentialLow_.begin(),potentialLow_.end(),0.);
    for (std::size_t i = 0; i < cells_.size(); ++i) if (!stencils_[i].reference) {
        potential[cells_[i]] = result.solution[i];
        if (paired) potentialLow_[cells_[i]] = result.solutionLow[i];
    }
    if (runtime_.distributed()) {
        const auto high=potentialView(vectorComponent?"projection.magneticComponent":magnetic ? "projection.magneticPotentialZ" :
            electric ? "projection.electricPotential" : thermal ? "projection.temperature" : "projection.pressure",potential);
        if (paired) {
            const auto low=potentialView(vectorComponent?"projection.magneticComponentLow":magnetic ? "projection.magneticPotentialZLow" :
                electric ? "projection.electricPotentialLow" : thermal ? "projection.temperatureLow" : "projection.pressureLow",potentialLow_);
            // 普通 State 的一组视图表示同一场的不同块。平面和三维 BoxState 都可同批复制高、低位。
            if(copy_==State::ExchangeKind::State) {
                runtime_.synchronizeTransient({high});
                runtime_.synchronizeTransient({low});
            } else runtime_.synchronizeTransient({high,low});
        } else runtime_.synchronizeTransient({high});
    }

    // 域外定值的已知项在 predicted 中，故只对内端或两活动端作未知量修正。
    // 先用相对解计算面势差，再恢复标定值，防止大常数相减损失有效位。
    corrected.resize(3*count);
    std::fill_n(corrected.begin(),(sides()/2)*count,0.);
    for (const auto& f : faces_) {
        double jump = potential[f.upper]-potential[f.lower];
        if (paired) {
            const double lost = Math::twoSumError(potential[f.upper],-potential[f.lower],jump);
            jump += lost + (potentialLow_[f.upper]-potentialLow_[f.lower]);
        }
        const double flux = predicted[f.slot] - response[f.slot]*jump;
        valid = valid && std::isfinite(flux);
        corrected[f.slot] = flux;
    }
    const auto restore=[&](std::size_t cell,double offset) {
        const double relative = potential[cell];
        potential[cell] += offset;
        if (paired)
            potential[cell] += Math::twoSumError(relative,offset,potential[cell]) + potentialLow_[cell];
        valid = valid && std::isfinite(potential[cell]);
    };
    if(shifted) {
        // 无外压时解的是 (p-P)-(p_ref-P_ref)。定压开口直接返回 (p-P)+P。
        const double gauge=hasDirichlet_?0.:referenceValue_;
        for(std::size_t c=0;c<count;++c)if(entity_[c]>=0)
            restore(c,(knownPressure[c]-totals.back())+gauge);
    } else for(int cell:gaugeCells_)restore(cell,referenceValue_);
    requireAll(valid,"nonfinite corrected face flux or restored scalar before publication.");
    if (runtime_.distributed()) {
        const char* name = magnetic ? "projection.ampereFlux" : electric ? "projection.currentDensity" :
            thermal ? "projection.heatFlux" : "projection.velocity";
        const auto flux = spacing_
            ? State::workspaceView(name,blockId_,mesh_,corrected,3,State::ExchangeKind::CanonicalFaceFlux,State::FieldLocation::Face)
            : State::xyWorkspaceView(name,blockId_,mesh_,corrected,3,State::ExchangeKind::CanonicalFaceFlux,State::FieldLocation::Face);
        runtime_.synchronizeTransient({flux});
    }
    double maximum = 0.;
    for (std::size_t i = 0; i < stencils_.size(); ++i) {
        const auto& f = stencils_[i].face;
        // 物理散度使用面速差除以格宽。乘统一参考长度后返回，保留一次全局最大值归约。
        double value = spacing_ ?
            (corrected[f[1]]-corrected[f[0]])/(*spacing_)[0] +
            (corrected[f[3]]-corrected[f[2]])/(*spacing_)[1] +
            (corrected[f[5]]-corrected[f[4]])/(*spacing_)[2]
            : rectangular ?
            (corrected[f[1]]-corrected[f[0]])/relativeWidths[i][0] +
            (corrected[f[3]]-corrected[f[2]])/relativeWidths[i][1] : netFlux(corrected,f);
        if(source)value-=source->density[cells_[i]]*source->referenceLength;
        if (!std::isfinite(value)) { maximum = std::numeric_limits<double>::infinity(); break; }
        maximum = std::max(maximum,std::abs(value));
    }
    maximum = runtime_.globalMaximum(maximum);
    if (!std::isfinite(maximum)) fail("nonfinite net face flux after projection.");
    iterations_ = result.iterations;
    solverResidual_ = result.relativeResidual;
    roundedResidual_ = result.roundedResidual;
    return maximum;
}

} // namespace SF::Pressure
