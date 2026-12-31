/// @file SF_planarGrid.cpp
/// @brief 按真实单元与掩码交集建立固定平面拓扑，后续算子只按活动行及规范面遍历。
#include "SF_planarGrid.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace SF::SolverAlgorithm {
namespace {
double meshSpacing(const Field& mesh,FDM::IExecutionRuntime& runtime,
                   double& left,double& bottom,std::int64_t& width,const FDM::ImmiscibleInput& input) {
    const int g=mesh.NG();
    if(runtime.globalMinimum(g>=3 && mesh.NX()>=2 && mesh.NY()>=2 && mesh.NZ()==2?1.:0.)<.5)
        throw std::runtime_error("Planar projection needs >=2 by 2 cells, two empty planes and three halo layers");
    const double x0=mesh.X(g,g,g),y0=mesh.Y(g,g,g);
    left=runtime.globalMinimum(x0);
    bottom=runtime.globalMinimum(y0);
    const double right=runtime.globalMaximum(mesh.X(g+mesh.NX()-1,g,g));
    const double local=mesh.X(g+1,g,g)-x0;
    // 每块的两个相邻实体点足以核对间距。更远的域内样本由 BoxState 向实际持有者取齐，
    // 支撑跨过另一块时也不能把分块宽度当作域宽或物理边界。
    if(input.planarFaces) {
        const auto& axes=*input.planarFaces;
        width=std::int64_t(axes[0].size())-1;
        double minimum=std::numeric_limits<double>::max(),maximum=0.;
        for(const auto& axis:axes)for(std::size_t i=1;i<axis.size();++i) {
            const double w=axis[i]-axis[i-1];
            minimum=std::min(minimum,w);
            maximum=std::max(maximum,w);
        }
        if(!(minimum*minimum>0.) || !std::isfinite(maximum*maximum/(minimum*minimum)))
            throw std::invalid_argument("Planar reference area and relative rectangle areas must be representable");
        // 输入面确定全域尺度和原点。下方还会检查每个实体格心、层和全域自由度个数。
        left=axes[0][0]+.5*(axes[0][1]-axes[0][0]);
        bottom=axes[1][0]+.5*(axes[1][1]-axes[1][0]);
        return minimum;
    }
    // 全域只有左下角持有者提供源网格的列数。用全长除间隔数，避免各块相减的末位差异。
    const bool first=x0==left && y0==bottom;
    const double intervals=runtime.globalSum(first && local>0.?std::round((right-left)/local):0.);
    if(!(intervals>=1. && intervals<0x1p53) || !(right>left))
        throw std::runtime_error("Cannot determine canonical cell spacing of planar volume mesh");
    width=std::int64_t(intervals)+1;
    return (right-left)/intervals;
}
}

std::int64_t PlanarGrid::globalCell(int c) const {
    const int i=c%stride[1],j=c/stride[1];
    return offsetX+i-mesh.NG()+width*(offsetY+j-mesh.NG());
}

void PlanarGrid::require(bool localValid,const char* reason) const {
    if(runtime.distributed()?runtime.globalMinimum(localValid?1.:0.)<.5:!localValid)
        throw std::runtime_error(reason);
}

void PlanarGrid::copy(const char* name,std::vector<double>& data,int components,int depth) const {
    copy({{name,data,components}},depth);
}

void PlanarGrid::copyCells(std::initializer_list<CellField> fields,int depth,int xyPlane,bool sharedOnly) const {
    if(!runtime.distributed())return;
    std::vector<State::DistributedFieldView> views;
    views.reserve(fields.size());
    for(const auto& f:fields) {
        // 仅直接借用双层物理场时保留完整三维跨度，临时量仅有计算平面。
        views.push_back(xyPlane==-1
            ?State::workspaceView(f.name,block,mesh,f.values,f.components,State::ExchangeKind::BoxState)
            :State::xyWorkspaceView(f.name,block,mesh,f.values,f.components,State::ExchangeKind::BoxState,
                                    State::FieldLocation::Cell,xyPlane));
        views.back().boxDepth=depth;
        views.back().sharedOnly=sharedOnly;
    }
    runtime.synchronizeTransient(views);
}

void PlanarGrid::copyFaces(std::initializer_list<FaceField> fields,int axis) const {
    if(!runtime.distributed())return;
    std::vector<State::DistributedFieldView> views;
    views.reserve(fields.size());
    for(const auto& f:fields) {
        views.push_back(State::xyWorkspaceView(f.name,block,mesh,f.values,3,f.kind,State::FieldLocation::Face));
        views.back().faceAxis=axis;
    }
    runtime.synchronizeTransient(views);
}

const PlanarGrid::Patch* PlanarGrid::boundary(int c,int side) const {
    if(active(c+(side%2?1:-1)*stride[side/2]))return nullptr;
    if(exteriorSide(c,side))return &model.boundary[side];
    return &model.boundary[model.internalWall.value()];
}

PlanarGrid::PlanarGrid(Field& grid,int blockId,FDM::IExecutionRuntime& execution,
                       const FDM::ImmiscibleInput& input)
    :mesh(grid),block(blockId),total(mesh.MX()*mesh.MY()),runtime(execution),model(input),
     stride{1,mesh.MX()},fieldOffset(mesh.NG()*total),
     h(meshSpacing(mesh,execution,left,bottom,width,input)),
     x(total),y(total),label_(total) {
    const int g=mesh.NG();
    bool valid=g>=3 && mesh.NZ()==2 && mesh.NX()>=2 && mesh.NY()>=2 && h>0.
               && mesh.periodic.axis<0;
    const double tol=256.*std::numeric_limits<double>::epsilon();
    const double x0=mesh.X(g,g,g),y0=mesh.Y(g,g,g);
    // 读网格时面标签会延拓到物理外层。只有实体解点可产生压力行，
    // 其余标签必须来自真实邻区的持有者，不能把域外延拓误当成流体。
    // 定位、连通图、平面受力都从同一块偏移取得整数坐标。还要给每个格号留一位表示面方向。
    if(rectilinear()) {
        const auto& axes=*model.planarFaces;
        const auto locate=[](const std::vector<double>& faces,double point) {
            return std::int64_t(std::upper_bound(faces.begin(),faces.end(),point)-faces.begin())-1;
        };
        offsetX=locate(axes[0],x0);offsetY=locate(axes[1],y0);
        require(offsetX>=0 && offsetY>=0 && offsetX+mesh.NX()<=width &&
                offsetY+mesh.NY()<std::int64_t(axes[1].size()),
                "SFM planar block lies outside registered planarFaces");
        widths_.resize(std::size_t(2)*total);
        relativeArea_.resize(total);
    } else {
        const double col=(x0-left)/h,row=(y0-bottom)/h;
        require(col>=0. && row>=0. && col<0x1p53 && row<0x1p53,"Planar grid offset exceeds exact integer range");
        offsetX=std::llround(col);
        offsetY=std::llround(row);
    }
    const auto largest=std::numeric_limits<std::int64_t>::max()/2;
    require(offsetX+mesh.NX()<=width && offsetY+mesh.NY()-1<=(largest-width+1)/width,
            "Planar grid cannot represent a unique directed face number");
    // 两层分别按原绝对格号收集活动及外壁位。校验未通过时不能把第二层当作第一层的副本。
    std::vector<unsigned char> second(total);
    for(int c:mesh.getSet(model.cellSet)) {
        int i,j,k;mesh.getIJK(c,i,j,k);
        if(i>=g && i<g+mesh.NX() && j>=g && j<g+mesh.NY()) {
            if(k==g)label_[cell(i,j)]=1.;
            if(k==g+1)second[cell(i,j)]=1;
        }
    }
    constexpr const char* names[]={"left","right","bottom","top"};
    for(int side=0;side<4;++side) {
        const auto set=mesh.getAllSets().find(names[side]);
        if(set==mesh.getAllSets().end())continue;
        for(int field:set->second) {
            const int c=field-fieldOffset;
            if(c>=0 && c<total && active(c))label_[c]=int(label_[c])|(2<<side);
            if(c>=total && c<2*total && second[c-total])second[c-total]|=2<<side;
        }
    }
    double countOwned=0.;
    for(int j=g;j<g+mesh.NY();++j)for(int i=g;i<g+mesh.NX();++i) {
        const int c=cell(i,j);
        const bool owner=!runtime.distributed() || mesh.isGlobalDofOwner(i,j,g);
        if(rectilinear()) {
            if(owner)countOwned+=1.;
            for(int d=0;d<2;++d) {
                const auto& faces=(*model.planarFaces)[d];
                const auto k=d?offsetY+j-g:offsetX+i-g;
                const double span=faces[k+1]-faces[k],mid=faces[k]+.5*span;
                const double bound=tol*(std::abs(mid)+span);
                valid=valid && bound<.5*span;
                for(int layer:{g,g+1}) {
                    const double actual=d?mesh.Y(i,j,layer):mesh.X(i,j,layer);
                    valid=valid && std::abs(actual-mid)<=bound;
                }
                widths_[d*total+c]=span;
                (d?y:x)[c]=mid;
            }
            valid=valid && label_[c]==second[c];
        } else {
            x[c]=mesh.X(i,j,g);y[c]=mesh.Y(i,j,g);
            const double scale=h+std::abs(x0)+std::abs(y0)+(i+j)*h;
            valid=valid && std::llround((x[c]-left)/h)==offsetX+i-g
                && std::llround((y[c]-bottom)/h)==offsetY+j-g
                && std::abs(x[c]-(x0+(i-g)*h))<=tol*scale
                && std::abs(y[c]-(y0+(j-g)*h))<=tol*scale
                && std::abs(mesh.X(i,j,g+1)-x[c])<=tol*scale
                && std::abs(mesh.Y(i,j,g+1)-y[c])<=tol*scale
                && label_[c]==second[c];
        }
        if(!active(c))continue;
        local.push_back(c);
        if(owner)owned.push_back(c);
    }
    if(rectilinear()) {
        const double expected=double(width)*double((*model.planarFaces)[1].size()-1);
        const double actual=runtime.globalSum(countOwned);
        require(valid && !owned.empty() && expected<0x1p53 && actual==expected,
                "planarFaces needs exact SFM centre coverage, two equal empty-z masks and active rows on every rank");
        copy({{"volume.cellLabels",label_},{"volume.span",widths_,2},{"volume.x",x},{"volume.y",y}},3);
        for(int c=0;c<total;++c)relativeArea_[c]=area(c)/(h*h);
        // 面投影按本地格号升序持有行。张量积保证共享面的切向格宽逐值相同。
        require(std::is_sorted(owned.begin(),owned.end()),
                "Rectangular projection needs relative widths in ascending owned-cell order");
        relativeWidths_.reserve(owned.size());
        for(int c:owned)relativeWidths_.push_back({span(c,0)/h,span(c,1)/h});
    } else {
        // 在已有的网格合法性归约内区分非法、含缺格、全活动。边界标签不能证明无缺口。
        // 毛细上限还参与终点黏度包络，必须在局部选步前就使所有块看到同一拓扑。
        const auto all=std::size_t(mesh.NX())*mesh.NY();
        const double status=!valid || owned.empty() ? -1. : (local.size()==all ? 1. : 0.);
        const double coverage=runtime.distributed()?runtime.globalMinimum(status):status;
        if(coverage<0.)
            throw std::runtime_error("Planar projection needs uniform squares or registered planarFaces, two equivalent empty-z planes, >=3 halo layers and active rows on every rank");
        fullSquarePlane_=coverage>0.;
        copy("volume.cellLabels",label_);
    }
    for(int c:local)for(int side=0;side<4;++side) {
        const bool exterior=exteriorSide(c,side);
        const bool neighbour=active(c+(side%2?1:-1)*stride[side/2]);
        valid=valid && (exterior?!neighbour:(neighbour || model.internalWall.has_value()));
    }
    require(valid,"Active mask and outer patches disagree, or internalWall is missing on a cut-out");
    const auto localRow=[&](int i,int j,int k){
        return i>=g && i<g+mesh.NX() && j>=g && j<g+mesh.NY() && k==g && active(cell(i,j));
    };
    const auto visit=[&](int axis,int i,int j,int){
        const int l=cell(i,j),r=l+stride[axis],ext=!active(l)?-1:!active(r)?1:0;
        if(ext && runtime.distributed() && !Discretization::ownsOneSidedFace(mesh,axis,fieldCell(l),fieldCell(ext>0?l:r)))return;
        const Patch* bc=ext?boundary(ext>0?l:r,2*axis+(ext>0)):nullptr;
        faces.push_back({axis,l,r,int(Discretization::cellFaceIndex(total,axis,l)),ext,bc});
    };
    for(int c:local) {
        int i,j,k;mesh.getIJK(fieldCell(c),i,j,k);
        Discretization::forEachOwnedFaceAt(mesh,i,j,k,{true,true,false},runtime.distributed(),localRow,visit);
    }
    if(runtime.distributed()) {
        const bool real=Discretization::physicalFaceEndpoints(mesh,faces,[&](int c){return active(c);},fieldOffset);
        faceCellsSharedOnly_=runtime.globalMinimum(real?1.:0.)>0.;
    }

}
}
