/// @file SF_schurLDLT.cpp
/// @brief 把规范稀疏行按固定图重分发，分布式消去内部未知量，集中解分隔点并在原始行上求精。

#if defined(SF_WITH_SPARSE_LDLT)
#include "SF_schurLDLT.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include "methods/math/discrete/SF_graphSeparator.h"
#include "SF_orderedLDLT.h"

#include <cmath>
#include <numeric>
#include <sstream>
#include <tuple>

namespace SF::LinearAlgebra::LDLT {
namespace {

using Vector=Eigen::VectorXd;
using Matrix=OrderedLDLT::Matrix;
using Triplet=Eigen::Triplet<double,Eigen::Index>;
using Numbers=std::vector<double>;

int checked(std::int64_t n) {
    if(n<0 || n>countLimit)throw std::runtime_error("Schur transfer exceeds the MPI count range.");
    return static_cast<int>(n);
}

template<class T>
void exchange(const Distribution& dist,const Layout& send,const std::vector<T>& source,
              const Layout& receive,std::vector<T>& target) {
#if defined(SF_SPARSE_LDLT_MPI)
    if(dist.ranks>1) {
        static_assert(std::is_same_v<T,int> || std::is_same_v<T,double>);
        const auto type=std::is_same_v<T,int>?MPI_INT:MPI_DOUBLE;
        MPI_Alltoallv(source.data(),send.counts.data(),send.offsets.data(),type,
                      target.data(),receive.counts.data(),receive.offsets.data(),type,MPI_COMM_WORLD);
        return;
    }
#else
    (void)dist;(void)send;(void)receive;
#endif
    std::copy_n(source.begin(),send.size,target.begin());
}

// 每个物理行仍只有一个持有者。解算时按同一顺序把行和系数投递给消元块，逆序路由写回。
struct Route {
    Layout rows,workRows,values,workValues,pairs,workPairs;
    bool joined=false,dual=false;
    std::vector<int> order;
    Numbers rhs,coefficients,workRhs,workCoefficients;

    void plan(const Distribution& dist,const SparseSystem& system,const Math::GraphSeparator& graph,
              std::vector<int>& ids,std::vector<int>& lengths,std::vector<int>& columns,bool paired) {
        // 由全体采用同一计数协议。只有合包超出 MPI 位移范围时才分别传递原来的两列。
        joined=!dist.globalUpdate(dist.entries.size>countLimit-dist.rows.size);
        dual=paired && system.globalSize<=countLimit/2;
        Layout entries,workEntries;
        const int parts=static_cast<int>(graph.offset.size())-2;
        const auto destination=[&](int global) {
            const int b=static_cast<int>(std::upper_bound(graph.offset.begin(),graph.offset.end(),global)
                                         -graph.offset.begin())-1;
            return b==parts?0:b%dist.ranks;
        };
        std::vector<int> sizes,incoming,sendId,sendLength,sendColumn;
        dist.coordinated([&]{
            sizes.resize(2*static_cast<std::size_t>(dist.ranks));
            incoming.resize(sizes.size());
            for(const auto& row:system.rows) {
                const int rank=destination(graph.number[row.globalRow]);
                ++sizes[2*rank];
                sizes[2*rank+1]+=static_cast<int>(row.values.size());
            }
        });
#if defined(SF_SPARSE_LDLT_MPI)
        if(dist.ranks>1)MPI_Alltoall(sizes.data(),2,MPI_INT,incoming.data(),2,MPI_INT,MPI_COMM_WORLD);
        else
#endif
            std::copy(sizes.begin(),sizes.end(),incoming.begin());
        dist.coordinated([&]{
            for(int p=0;p<dist.ranks;++p) {
                rows.append(sizes[2*p]); entries.append(sizes[2*p+1]);
                workRows.append(incoming[2*p]); workEntries.append(incoming[2*p+1]);
                values.append(sizes[2*p+1]+(joined?sizes[2*p]:0));
                workValues.append(incoming[2*p+1]+(joined?incoming[2*p]:0));
                if(dual) {
                    pairs.append(2*sizes[2*p]);
                    workPairs.append(2*incoming[2*p]);
                }
            }
            order.resize(rows.size);
            rhs.resize(dual?pairs.size:rows.size); coefficients.resize(values.size);
            workRhs.resize(dual?workPairs.size:workRows.size); workCoefficients.resize(workValues.size);
            ids.resize(workRows.size); lengths.resize(workRows.size); columns.resize(workEntries.size);
            sendId.resize(rows.size); sendLength.resize(rows.size); sendColumn.resize(entries.size);
            auto index=rows.offsets;
            for(int i=0;i<rows.size;++i)order[index[destination(graph.number[system.rows[i].globalRow])]++]=i;
            int k=0;
            for(int j=0;j<rows.size;++j) {
                const auto& row=system.rows[order[j]];
                sendId[j]=graph.number[row.globalRow];
                sendLength[j]=static_cast<int>(row.columns.size());
                for(const auto col:row.columns)sendColumn[k++]=graph.number[col];
            }
        });
        exchange(dist,rows,sendId,workRows,ids);
        exchange(dist,rows,sendLength,workRows,lengths);
        exchange(dist,entries,sendColumn,workEntries,columns);
    }

    // 刷新系数时每行按 [b_i, A_i*] 连续装入。只换右端时使用单列，不传旧系数。
    void accept(const Distribution& dist,const SparseSystem& system,bool changed) {
        const bool together=joined && changed;
        int k=0;
        for(int j=0;j<rows.size;++j) {
            const int i=order[j];
            if(together)coefficients[k++]=system.rhs[i];
            else rhs[j]=system.rhs[i];
            if(changed)for(const double a:system.rows[i].values)coefficients[k++]=a;
        }
        if(changed)exchange(dist,values,coefficients,workValues,workCoefficients);
        if(!together)exchange(dist,rows,rhs,workRows,workRhs);
    }

    void publish(const Distribution& dist,Numbers& destination,Numbers& low) {
        if(dual) {
            exchange(dist,workPairs,workRhs,pairs,rhs);
            for(int j=0;j<rows.size;++j) {
                destination[order[j]]=rhs[2*j];
                low[order[j]]=rhs[2*j+1];
            }
        } else {
            exchange(dist,workRows,workRhs,rows,rhs);
            for(int j=0;j<rows.size;++j)destination[order[j]]=rhs[j];
        }
    }
};

// 一个子域对公共分隔点的稀疏连接。两侧从各自的原始行生成完全相同的 (分隔点,内部点) 顺序。
struct Link {
    int separator,interior,entry;
};
struct Border {
    std::vector<Link> links;
    std::vector<int> ports,probes;
    std::vector<Eigen::Index> schurSlots;

    int width() const {return static_cast<int>(ports.size());}
    int triangle() const {return checked((std::int64_t(width())+1)*width()/2);}
    int payload() const {return checked(std::int64_t(triangle())+links.size());}

    void compress() {
        std::sort(links.begin(),links.end(),[](const Link& a,const Link& b) {
            return std::tie(a.separator,a.interior)<std::tie(b.separator,b.interior);
        });
        for(const auto& link:links) {
            if(ports.empty() || ports.back()!=link.separator)ports.push_back(link.separator);
            probes.push_back(link.interior);
        }
        std::sort(probes.begin(),probes.end());
        probes.erase(std::unique(probes.begin(),probes.end()),probes.end());
        (void)payload();
    }
};

struct Entry {
    int column,input;
    int mirror=-1;
    Eigen::Index diagonalBlock=-1;
    double value=0.;
};
struct Equation {
    int input=-1,combined=-1,begin=0,end=0;
};

// 稀疏矩阵 A 的行仍完整保留。factor 使用的三角槽与重算 b-Ax 的原始双边槽严格分开。
struct Domain {
    int size=0,first=0;
    std::vector<Equation> rows;
    std::vector<Entry> entries;
    Vector rhs,step,high,low;
    Vector pivots; ///< Eigen 按值返回 D。每次系数分解通过校验后供同一次消元、求精及恢复只读。
    Matrix matrix;
    OrderedLDLT factor;

    void resize(int start,int finish) {
        first=start; size=finish-start;
        rows.resize(size);
    }

    void bind(int id,int rhsSlot,const std::vector<int>& columns,int from,int count,bool joined) {
        auto& row=rows.at(id-first);
        if(row.input>=0)throw std::runtime_error("Duplicate owner of a Schur row.");
        row.input=rhsSlot;
        // 每个先行的右端各占一个槽，当前行首为右端，随后仍按原列顺序。
        if(joined)row.combined=from+rhsSlot;
        row.begin=checked(entries.size());
        for(int k=from;k<from+count;++k)entries.push_back({columns[k],k+(joined?rhsSlot+1:0)});
        row.end=checked(entries.size());
        std::sort(entries.begin()+row.begin,entries.end(),[](const Entry& a,const Entry& b){return a.column<b.column;});
    }

    // 收发顺序可以依进程数变化。每行的算术顺序先按固定分块后的全局列号排列。
    template<class Callback>
    void border(Callback connect) {
        for(int i=0;i<size;++i) {
            const auto& row=rows[i];
            if(row.input<0)throw std::runtime_error("Missing Schur row after redistribution.");
            for(int k=row.begin;k<row.end;++k) {
                const int j=entries[k].column;
                if(j<first || j>=first+size)connect(i,j,k);
            }
        }
    }

    Eigen::Index slot(int row,int col) const {
        const auto* begin=matrix.innerIndexPtr();
        const auto* end=begin+matrix.outerIndexPtr()[col+1];
        const auto* pos=std::lower_bound(begin+matrix.outerIndexPtr()[col],end,row);
        if(pos==end || *pos!=row)throw std::runtime_error("Missing diagonal block or separator slot.");
        return pos-begin;
    }

    void analyze(int outside,bool paired,std::vector<Triplet> pattern) {
        const int extent=checked(std::int64_t(size)+outside);
        rhs.resize(size); step.resize(extent); high.resize(extent);
        if(paired)low.resize(extent);
        if(!size)return;
        // 外侧列已在两端连接整理中映到负数 -(副本号+1)，内部列仍为全局号。
        for(int i=0;i<size;++i)for(int k=rows[i].begin;k<rows[i].end;++k) {
            auto& e=entries[k];
            if(e.column<0) {
                e.column=size+(-1-e.column);
                if(e.column>=extent)throw std::runtime_error("Missing solution trace for a Schur edge.");
                continue;
            }
            e.column-=first;
            if(e.column<0 || e.column>=size)throw std::runtime_error("Unassigned cross-block Schur edge.");
            if(e.column<=i)pattern.emplace_back(i,e.column,0.);
        }
        matrix.resize(size,size);
        matrix.setFromTriplets(pattern.begin(),pattern.end());
        for(int i=0;i<size;++i)for(int k=rows[i].begin;k<rows[i].end;++k) {
            auto& e=entries[k];
            if(e.column>i)continue;
            e.diagonalBlock=slot(i,e.column);
            const auto& other=rows[e.column];
            const auto finish=entries.begin()+other.end;
            const auto j=std::find_if(entries.begin()+other.begin,finish,[&](const Entry& t){return t.column==i;});
            if(j==finish)throw std::runtime_error("Missing transpose in Schur diagonal block.");
            e.mirror=static_cast<int>(j-entries.begin());
        }
        factor.analyze(matrix);
    }

    void load(const Route& route,bool changed) {
        if(changed && route.joined)
            for(int i=0;i<size;++i)rhs[i]=route.workCoefficients[rows[i].combined];
        else for(int i=0;i<size;++i)rhs[i]=route.workRhs[rows[i].input];
        step.head(size)=rhs;
        if(!changed || !size)return;
        std::fill_n(matrix.valuePtr(),matrix.nonZeros(),0.);
        for(auto& e:entries)e.value=route.workCoefficients[e.input];
        for(const auto& e:entries)if(e.diagonalBlock>=0) {
            if(e.value!=entries[e.mirror].value)
                throw std::runtime_error("Asymmetric coefficients inside a Schur block.");
            matrix.valuePtr()[e.diagonalBlock]=e.value;
        }
    }

    void decompose() {
        if(!size)return;
        factor.factorize(matrix);
        const auto& numeric=factor.numeric();
        if(numeric.info()!=Eigen::Success)
            throw std::runtime_error("LDLT of a Schur block failed. Check the scalar gauge.");
        pivots=numeric.vectorD();
        if(!pivots.allFinite() || (pivots.array()<=0.).any())
            throw std::runtime_error("A Schur block has a nonpositive/nonfinite pivot. Check the scalar gauge.");
    }

    // 保留对称消元修正前后的高低位。内部块也按同一次序更新自己的分隔点副本。
    void update(bool initial) {
        if(initial) {
            high=step;
            if(low.size())low.setZero();
        } else if(!low.size())high+=step;
        else for(Eigen::Index i=0;i<high.size();++i) {
            const double sum=high[i]+step[i];
            const double rest=low[i]+Math::twoSumError(high[i],step[i],sum);
            high[i]=sum+rest;
            low[i]=Math::twoSumError(sum,rest,high[i]);
        }
        if(!high.allFinite() || !low.allFinite())throw std::runtime_error("Nonfinite Schur solution or correction.");
    }

    // 所有行都在未凝聚矩阵上重算残差。分块范数按固定块号二次合并，不按进程归约。
    std::array<double,3> defect(bool final) {
        std::array<double,3> norms{};
        for(int i=0;i<size;++i) {
            const auto row=rows[i];
            Math::CompensatedDot sum(rhs[i]);
            for(int k=row.begin;k<row.end;++k)sum.addProduct(-entries[k].value,high[entries[k].column]);
            if(low.size()) {
                if(final)norms[2]=std::hypot(norms[2],sum.value());
                for(int k=row.begin;k<row.end;++k)sum.addProduct(-entries[k].value,low[entries[k].column]);
            }
            step[i]=sum.value();
            if(final) {
                norms[0]=std::hypot(norms[0],step[i]);
                norms[1]=std::hypot(norms[1],rhs[i]);
            }
        }
        if(!step.head(size).allFinite())throw std::runtime_error("Nonfinite true defect in Schur solve.");
        return norms;
    }

    void write(Route& route,bool tail) const {
        if(route.dual) {
            for(int i=0;i<size;++i) {
                const int j=2*rows[i].input;
                route.workRhs[j]=high[i];
                route.workRhs[j+1]=low[i];
            }
        } else {
            const auto& x=tail?low:high;
            for(int i=0;i<size;++i)route.workRhs[rows[i].input]=x[i];
        }
    }
};

// B 是内部行对分隔点的耦合。只保留 W=L^{-1}PB 的结构可达项，逐行形成 WᵀD^{-1}W。
// 这样无需建立整个 n_internal × n_separator 稠密解，求精的每个右端也共用这些因子。
struct Interior {
    Domain domain;
    Border boundary;
    Vector z,workspace;
    struct Path { int first,finish; };
    struct Weight { int port; double value; };
    std::vector<Path> paths;
    std::vector<int> reached,rowOffset,cursor;
    std::vector<Weight> weights;
    bool analyzed=false;

    int permuted(int i) const {
        return static_cast<int>(domain.factor.order().indices()[i]);
    }

    void prepare(int separator,bool paired) {
        domain.border([&](int i,int col,int k){
            if(col<separator)throw std::runtime_error("Direct edge between two Schur interiors.");
            boundary.links.push_back({col-separator,i,k});
        });
        boundary.compress();
        for(const auto& link:boundary.links) {
            const auto index=std::lower_bound(boundary.ports.begin(),boundary.ports.end(),link.separator);
            domain.entries[link.entry].column=-1-static_cast<int>(index-boundary.ports.begin());
        }
        domain.analyze(boundary.width(),paired,{});
        z.resize(domain.size);
        workspace.setZero(domain.size);
    }

    // 符号可达集沿 L 每列的严格下三角弧展开，包含结构零。因子数值刷新不会改变路径。
    void symbolic(const Matrix& lower) {
        const int n=domain.size;
        std::vector<int> marked(n,-1);
        rowOffset.assign(n+1,0);
        paths.resize(boundary.width());
        std::size_t link=0;
        for(int p=0;p<boundary.width();++p) {
            auto& path=paths[p];
            path.first=checked(reached.size());
            const auto visit=[&](int i) {
                if(marked[i]==p)return;
                marked[i]=p;
                reached.push_back(i);
                ++rowOffset[i+1];
            };
            while(link<boundary.links.size() && boundary.links[link].separator==boundary.ports[p])
                visit(permuted(boundary.links[link++].interior));
            for(std::size_t k=path.first;k<reached.size();++k)
                for(Matrix::InnerIterator e(lower,reached[k]);e;++e)visit(static_cast<int>(e.row()));
            path.finish=checked(reached.size());
            std::sort(reached.begin()+path.first,reached.end());
        }
        std::partial_sum(rowOffset.begin(),rowOffset.end(),rowOffset.begin());
        weights.resize(reached.size());
        cursor.resize(n);
        analyzed=true;
    }

    // 返回当前子域的下三角凝聚矩阵及原始耦合值。后者在根与反向条目逐个比对。
    void eliminate(Numbers& packed) {
        domain.decompose();
        const auto view=domain.factor.numeric().matrixL();
        const auto& lower=view.nestedExpression();
        if(!analyzed)symbolic(lower);
        std::copy_n(rowOffset.begin(),domain.size,cursor.begin());
        std::size_t link=0;
        for(int p=0;p<boundary.width();++p) {
            while(link<boundary.links.size() && boundary.links[link].separator==boundary.ports[p]) {
                const auto& edge=boundary.links[link++];
                workspace[permuted(edge.interior)]=domain.entries[edge.entry].value;
            }
            for(int k=paths[p].first;k<paths[p].finish;++k) {
                const int i=reached[k];
                const double w=workspace[i];
                weights[cursor[i]++]={p,w};
                for(Matrix::InnerIterator e(lower,i);e;++e)workspace[e.row()]-=e.value()*w;
                workspace[i]=0.;
            }
        }
        const auto begin=packed.size();
        packed.resize(begin+boundary.triangle(),0.);
        const auto& d=domain.pivots;
        for(int i=0;i<domain.size;++i)for(int a=rowOffset[i];a<rowOffset[i+1];++a) {
            const auto& wa=weights[a];
            const std::size_t pos=begin+std::size_t(wa.port)*(wa.port+1)/2;
            const double scale=wa.value/d[i];
            for(int b=rowOffset[i];b<=a;++b)packed[pos+weights[b].port]+=scale*weights[b].value;
        }
        for(const auto& edge:boundary.links)packed.push_back(domain.entries[edge.entry].value);
    }

    void reduce(Numbers& packed) {
        const auto& factor=domain.factor.numeric();
        z=domain.factor.order()*domain.step.head(domain.size);
        factor.matrixL().solveInPlace(z);
        const auto begin=packed.size();
        packed.resize(begin+boundary.width(),0.);
        const auto& d=domain.pivots;
        for(int i=0;i<domain.size;++i) {
            const double scale=z[i]/d[i];
            for(int j=rowOffset[i];j<rowOffset[i+1];++j)
                packed[begin+weights[j].port]+=weights[j].value*scale;
        }
    }

    void recover(const Numbers& trace,int& offset,bool initial) {
        const auto& factor=domain.factor.numeric();
        const auto& d=domain.pivots;
        for(int i=0;i<domain.size;++i) {
            for(int j=rowOffset[i];j<rowOffset[i+1];++j)z[i]-=weights[j].value*trace[offset+weights[j].port];
            z[i]/=d[i];
        }
        factor.matrixU().solveInPlace(z);
        domain.step.head(domain.size)=domain.factor.inverse()*z;
        for(int p=0;p<boundary.width();++p)domain.step[domain.size+p]=trace[offset++];
        domain.update(initial);
    }

    void residual(Numbers& packed,bool final) {
        for(const int i:boundary.probes) {
            packed.push_back(domain.high[i]);
            if(domain.low.size())packed.push_back(domain.low[i]);
        }
        const auto norms=domain.defect(final);
        if(final)packed.insert(packed.end(),norms.begin(),norms.end());
    }
};

// 每条消息按进程分段，做浮点减法时回到固定块序。无本地子域的进程发送零项。
struct Messages {
    Layout layout;
    std::vector<int> start,rhsStart;
    Numbers global,local;
    bool joined=false;

    // 先算总位移，后分配。每块的可选右端总在本块矩阵或探针之后。
    template<class Length>
    void plan(const Distribution& dist,const std::vector<Border>& borders,Length length,bool withRight) {
        std::int64_t combined=0;
        for(const auto& block:borders)combined+=std::int64_t(length(block))+block.width();
        joined=withRight && combined<=countLimit;
        std::vector<int> counts(dist.ranks);
        start.resize(borders.size());
        if(joined)rhsStart.resize(borders.size());
        for(std::size_t i=0;i<borders.size();++i) {
            auto& count=counts[i%dist.ranks];
            start[i]=count;
            count=checked(std::int64_t(count)+length(borders[i]));
            if(joined) {
                rhsStart[i]=count;
                count=checked(std::int64_t(count)+borders[i].width());
            }
        }
        for(const int count:counts)layout.append(count);
        for(std::size_t i=0;i<borders.size();++i) {
            start[i]+=layout.offsets[i%dist.ranks];
            if(joined)rhsStart[i]+=layout.offsets[i%dist.ranks];
        }
    }

    // 矩阵刷新和非末轮残差均可附带紧接着要用的凝聚右端。超长时使用独立的右端布局。
    Numbers& open(Messages& right) {
        local.clear();
        if(!joined)right.local.clear();
        return joined?local:right.local;
    }
    void collect(const Distribution& dist,Messages& right) {
        dist.gather(local,global,layout);
        if(!joined)dist.gather(right.local,right.global,right.layout);
    }

    void verify() const {
        if(local.size()!=static_cast<std::size_t>(extent))
            throw std::runtime_error("Schur interface routing has inconsistent local counts.");
        for(const double value:local)if(!std::isfinite(value))throw std::runtime_error("Nonfinite Schur interface data.");
    }
    int extent=0;
};

// 只在根保存原始分隔行和实际相邻内部点的解。各块的 Schur 项只按块序加到分隔点矩阵。
struct Separator {
    Domain domain;
    std::vector<Border> blocks;
    std::vector<int> copyStart;

    void connect(const std::vector<int>& offsets) {
        const int parts=static_cast<int>(offsets.size())-2;
        blocks.resize(parts); copyStart.resize(parts);
        domain.border([&](int i,int col,int k){
            const int index=static_cast<int>(std::upper_bound(offsets.begin(),offsets.end(),col)-offsets.begin())-1;
            blocks.at(index).links.push_back({i,col-offsets[index],k});
        });
        for(auto& block:blocks)block.compress();
    }

    // 所有全局三角、探针和副本计数须在展开二次规模的非零模式前完成。
    void analyze(bool paired) {
        int count=0;
        std::size_t triangles=0;
        for(std::size_t b=0;b<blocks.size();++b) {
            copyStart[b]=count;
            count=checked(std::int64_t(count)+blocks[b].probes.size());
            triangles+=blocks[b].triangle();
        }
        (void)checked(std::int64_t(domain.size)+count);
        std::vector<Triplet> pattern;
        pattern.reserve(triangles+domain.entries.size());
        for(std::size_t b=0;b<blocks.size();++b) {
            auto& block=blocks[b];
            for(const auto& link:block.links) {
                const auto j=std::lower_bound(block.probes.begin(),block.probes.end(),link.interior);
                domain.entries[link.entry].column=-1-copyStart[b]-static_cast<int>(j-block.probes.begin());
            }
            for(int i=0;i<block.width();++i)for(int j=0;j<=i;++j)
                pattern.emplace_back(block.ports[i],block.ports[j],0.);
        }
        domain.analyze(count,paired,std::move(pattern));
        for(auto& block:blocks) {
            block.schurSlots.reserve(block.triangle());
            for(int i=0;i<block.width();++i)for(int j=0;j<=i;++j)
                block.schurSlots.push_back(domain.slot(block.ports[i],block.ports[j]));
        }
    }

    void assemble(const Messages& matrix) {
        for(std::size_t b=0;b<blocks.size();++b) {
            const auto& block=blocks[b];
            int offset=matrix.start[b];
            for(const auto j:block.schurSlots)domain.matrix.valuePtr()[j]-=matrix.global[offset++];
            for(const auto& edge:block.links)
                if(matrix.global[offset++]!=domain.entries[edge.entry].value)
                    throw std::runtime_error("Asymmetric coefficients across a Schur separator.");
        }
        domain.decompose();
    }

    void solve(const Messages& data,Messages& right,bool initial) {
        if(!domain.size)return;
        for(std::size_t b=0;b<blocks.size();++b) {
            int offset=data.rhsStart[b];
            for(const int s:blocks[b].ports)domain.step[s]-=data.global[offset++];
        }
        auto solution=domain.step.head(domain.size);
        domain.factor.solve(solution,solution);
        if(domain.factor.numeric().info()!=Eigen::Success || !solution.allFinite())throw std::runtime_error("Separator solve failed.");
        domain.step.tail(domain.step.size()-domain.size).setZero();
        domain.update(initial);
        for(std::size_t b=0;b<blocks.size();++b) {
            int offset=right.start[b];
            for(const int s:blocks[b].ports)right.global[offset++]=solution[s];
        }
    }

    void residual(const Messages& values,bool final,const FDM::LinearSolverConfig& config,SolveResult& result) {
        std::array<double,3> total{};
        const auto combine=[&](int i,double x){total[i]=std::hypot(total[i],x);};
        for(std::size_t b=0;b<blocks.size();++b) {
            int offset=values.start[b],copy=domain.size+copyStart[b];
            for(std::size_t k=0;k<blocks[b].probes.size();++k,++copy) {
                domain.high[copy]=values.global[offset++];
                if(domain.low.size())domain.low[copy]=values.global[offset++];
            }
            if(final)for(int i=0;i<3;++i)combine(i,values.global[offset++]);
        }
        const auto norms=domain.defect(final);
        if(!final)return;
        for(int i=0;i<3;++i)combine(i,norms[i]);
        const double limit=std::max(config.absoluteTolerance,config.relativeTolerance*total[1]);
        if(!std::isfinite(limit) || !std::isfinite(total[0]) || !std::isfinite(total[1]) || total[0]>limit) {
            std::ostringstream error;
            error.precision(17);
            error<<"Original Schur system ||Ax-b||_2="<<total[0]<<" exceeds limit "<<limit<<" for ||b||_2="<<total[1];
            throw std::runtime_error(error.str());
        }
        const double scale=total[1]==0.?1.:total[1];
        result.relativeResidual=total[0]/scale;
        if(result.roundedResidual)*result.roundedResidual=total[2]/scale;
        if(!std::isfinite(result.relativeResidual) || (result.roundedResidual && !std::isfinite(*result.roundedResidual)))
            throw std::runtime_error("Nonfinite relative residual after distributed Schur solve.");
    }
};
} // namespace

struct SchurFactorization::Data {
    Route route;
    std::vector<std::unique_ptr<Interior>> local;
    Separator root;
    Messages matrix,right,correction,residual;

    void bind(const Distribution& dist,const Math::GraphSeparator& graph,bool paired,bool refine,
              const std::vector<int>& ids,const std::vector<int>& lengths,const std::vector<int>& columns) {
        const int parts=static_cast<int>(graph.offset.size())-2;
        for(int b=dist.rank;b<parts;b+=dist.ranks) {
            auto& item=local.emplace_back(std::make_unique<Interior>());
            item->domain.resize(graph.offset[b],graph.offset[b+1]);
        }
        if(!dist.rank)root.domain.resize(graph.offset[parts],graph.offset.back());
        int start=0;
        for(int i=0;i<route.workRows.size;++i) {
            const int id=ids[i];
            const int b=static_cast<int>(std::upper_bound(graph.offset.begin(),graph.offset.end(),id)
                                         -graph.offset.begin())-1;
            if((b==parts?0:b%dist.ranks)!=dist.rank)throw std::runtime_error("Schur equation reached the wrong rank.");
            auto& block=b==parts?root.domain:local.at(b/dist.ranks)->domain;
            block.bind(id,i,columns,start,lengths[i],route.joined);
            start+=lengths[i];
        }
        for(auto& part:local)part->prepare(graph.offset[parts],paired);
        if(dist.rank)return;
        root.connect(graph.offset);
        const auto probes=[&](const Border& b){return checked(std::int64_t(b.probes.size())*(paired?2:1));};
        matrix.plan(dist,root.blocks,[](const Border& b){return b.payload();},true);
        right.plan(dist,root.blocks,[](const Border&){return 0;},true);
        if(!right.joined)throw std::runtime_error("Schur separator right-hand side exceeds the MPI count range.");
        if(refine)correction.plan(dist,root.blocks,probes,true);
        residual.plan(dist,root.blocks,[&](const Border& b){return checked(std::int64_t(probes(b))+3);},false);
        root.analyze(paired);
    }

    // 图只安装一次。长度与能否合包一起给所有进程，包括没有内部块的进程。
    void allocate(const Distribution& dist,bool refine) {
        const std::array<Messages*,4> packets{&right,&matrix,&residual,&correction};
        const int count=refine?4:3;
        std::vector<int> lengths;
        std::array<int,8> received{};
        dist.coordinated([&]{
            if(dist.rank)return;
            lengths.resize(std::size_t(2*count)*dist.ranks);
            for(int i=0;i<count;++i) {
                packets[i]->global.resize(packets[i]->layout.size);
                for(int p=0;p<dist.ranks;++p) {
                    const auto k=std::size_t(2*count)*p+2*i;
                    lengths[k]=packets[i]->layout.counts[p];
                    lengths[k+1]=int(packets[i]->joined);
                }
            }
        });
#if defined(SF_SPARSE_LDLT_MPI)
        if(dist.ranks>1)MPI_Scatter(lengths.data(),2*count,MPI_INT,received.data(),2*count,MPI_INT,0,MPI_COMM_WORLD);
        else
#endif
            std::copy_n(lengths.begin(),2*count,received.begin());
        dist.coordinated([&]{
            for(int i=0;i<count;++i) {
                auto& m=*packets[i];
                m.extent=received[2*i];
                m.joined=received[2*i+1]!=0;
                m.local.reserve(m.extent);
            }
            // 分隔点的解始终按独立右端的宽度发送，接收区须在第一次回代前就绪。
            right.local.resize(right.extent);
        });
    }

    void publish(const Distribution& dist,SolveResult& result) {
        const auto output=[&](bool low,Numbers& x){
            if(!dist.rank)root.domain.write(route,low);
            for(const auto& block:local)block->domain.write(route,low);
            route.publish(dist,x,result.solutionLow);
        };
#if defined(SF_SPARSE_LDLT_MPI)
        if(dist.ranks>1) {
            double norms[2]={result.relativeResidual,result.roundedResidual.value_or(0.)};
            MPI_Bcast(norms,2,MPI_DOUBLE,0,MPI_COMM_WORLD);
            result.relativeResidual=norms[0];
            if(result.roundedResidual)*result.roundedResidual=norms[1];
        }
#endif
        output(false,result.solution);
        if(result.roundedResidual && !route.dual)output(true,result.solutionLow);
    }
};

SchurFactorization::SchurFactorization():data_(std::make_unique<Data>()) {}
SchurFactorization::~SchurFactorization()=default;

void SchurFactorization::prepare(const Distribution& dist,const FDM::LinearSolverConfig& config,
                                 const SparseSystem& system,const std::vector<std::int64_t>& keys,
                                 const std::vector<int>& lengths,const std::vector<std::int64_t>& columns) {
    Math::GraphSeparator graph;
    dist.coordinated([&]{
        if(config.schurPartitions>countLimit-2 || config.schurPartitions>system.globalSize)
            throw std::runtime_error("schurPartitions exceeds the number of available interior rows or index range.");
        if(!dist.rank)graph=Math::GraphSeparator::cut(keys,lengths,columns,config.schurPartitions);
        else {
            graph.number.resize(system.globalSize);
            graph.offset.resize(config.schurPartitions+2);
        }
    });
#if defined(SF_SPARSE_LDLT_MPI)
    if(dist.ranks>1) {
        // 仅符号阶段临时复制整数置换。矩阵值、物理场和解都不按此布局广播。
        MPI_Bcast(graph.offset.data(),static_cast<int>(graph.offset.size()),MPI_INT,0,MPI_COMM_WORLD);
        MPI_Bcast(graph.number.data(),static_cast<int>(graph.number.size()),MPI_INT,0,MPI_COMM_WORLD);
    }
#endif
    std::vector<int> ids,sizes,targets;
    auto& d=*data_;
    const bool paired=config.solutionPrecision==FDM::SolutionPrecision::Compensated;
    const bool refine=config.refinementSteps>0;
    d.route.plan(dist,system,graph,ids,sizes,targets,paired);
    dist.coordinated([&]{d.bind(dist,graph,paired,refine,ids,sizes,targets);});
    d.allocate(dist,refine);
}

void SchurFactorization::solve(const Distribution& dist,const FDM::LinearSolverConfig& config,
                               const SparseSystem& system,bool changed,SolveResult& result) {
    auto& d=*data_;
    d.route.accept(dist,system,changed);
    // 内部因子就绪即可约化首个右端，不必等待其他内部块。按块封装，根仍按固定块号做减法。
    auto& first=changed?d.matrix:d.right;
    dist.coordinated([&]{
        if(!dist.rank)d.root.domain.load(d.route,changed);
        auto& rhs=first.open(d.right);
        for(auto& block:d.local) {
            block->domain.load(d.route,changed);
            if(changed)block->eliminate(first.local);
            block->reduce(rhs);
        }
        first.verify();
        if(!first.joined)d.right.verify();
    });
    first.collect(dist,d.right);
    for(int pass=0;;++pass) {
        const bool initial=pass==0,final=pass==config.refinementSteps;
        const auto& in=initial?first:d.correction;
        dist.coordinated([&]{
            if(dist.rank)return;
            if(initial) {
                if(changed)d.root.assemble(d.matrix);
            } else d.root.residual(in,false,config,result);
            d.root.solve(in.joined?in:d.right,d.right,initial);
        });
        dist.scatter(d.right.global,d.right.local,d.right.layout);
        auto& out=final?d.residual:d.correction;
        dist.coordinated([&]{
            int start=0;
            // 每个块都须先读取分隔点解。超长、不能合包时也不可提前清空该接收区。
            for(auto& block:d.local)block->recover(d.right.local,start,initial);
            if(start!=d.right.extent)throw std::runtime_error("Wrong number of separator values in Schur back substitution.");
            out.local.clear();
            if(!final && !out.joined)d.right.local.clear();
            for(auto& block:d.local) {
                block->residual(out.local,final);
                // 未凝聚的内部残差只依赖本块和刚收到的分隔点。它已经是下轮的右端。
                if(!final)block->reduce(out.joined?out.local:d.right.local);
            }
            out.verify();
            if(!final && !out.joined)d.right.verify();
        });
        if(final) {
            dist.gather(out.local,out.global,out.layout);
            dist.coordinated([&]{
                if(!dist.rank)d.root.residual(out,true,config,result);
            });
            break;
        }
        out.collect(dist,d.right);
    }
    d.publish(dist,result);
}
} // namespace SF::LinearAlgebra::LDLT
#endif
