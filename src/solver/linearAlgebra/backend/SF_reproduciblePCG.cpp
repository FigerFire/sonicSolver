/// @file SF_reproduciblePCG.cpp
/// @brief 分布式稀疏正定行的对称核验、邻区向量交换、可复现内积和 PCG 真残差检查。

#include "SF_reproduciblePCG.h"
#include "methods/math/discrete/SF_binary64Sum.h"
#include "methods/math/discrete/SF_compensatedDot.h"

#if defined(SF_NATIVE_PCG_MPI)
#include <mpi.h>
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace SF::LinearAlgebra {
namespace {

using Key=std::int64_t;
using Vector=std::vector<double>;
constexpr int maxCount=std::numeric_limits<int>::max();
enum Change {Same,Values,Graph};

[[noreturn]] void reject(const std::string& message) {
    throw std::runtime_error("native PCG: "+message);
}

// 每个有向跨区非零只向对端提供自己的持有行；两区对同一无向边使用相同的包内次序。
struct Edge {
    int peer,row,slot;
    Key low,high;
    bool operator<(const Edge& other) const {
        return std::tie(peer,low,high)<std::tie(other.peer,other.low,other.high);
    }
};

// 邻区通信与外层物理场交换隔离。全局归约只涉及短向量，不汇集整场或整张矩阵。
struct Exchange {
    int size=1,rank=0;
    std::vector<Edge> edges;
    std::vector<int> peers,offset;
    Vector send;
#if defined(SF_NATIVE_PCG_MPI)
    MPI_Comm comm=MPI_COMM_NULL;
    std::vector<MPI_Request> requests;
#endif

    Exchange() {
#if defined(SF_NATIVE_PCG_MPI)
        int initialized=0,finalized=0;
        MPI_Initialized(&initialized);
        if(initialized) {
            MPI_Finalized(&finalized);
            if(finalized)reject("cannot construct a session after MPI_Finalize");
            MPI_Comm_size(MPI_COMM_WORLD,&size);
            MPI_Comm_rank(MPI_COMM_WORLD,&rank);
            if(size>1)MPI_Comm_dup(MPI_COMM_WORLD,&comm);
        }
#endif
    }

    ~Exchange() {
#if defined(SF_NATIVE_PCG_MPI)
        if(comm!=MPI_COMM_NULL) {
            int done=0;
            MPI_Finalized(&done);
            if(!done)MPI_Comm_free(&comm);
        }
#endif
    }

    // 本段只可含本地操作。任何一区失败均在下一条通信前把首个出错区及原因交给所有进程。
    template<class Operation>
    void prepare(Operation local) const {
        int failure=size;
        std::array<char,768> message{};
        try {local();}
        catch(const std::exception& e) {
            failure=rank;
            std::snprintf(message.data(),message.size(),"%s",e.what());
        } catch(...) {
            failure=rank;
            std::snprintf(message.data(),message.size(),"unknown local preparation error");
        }
#if defined(SF_NATIVE_PCG_MPI)
        if(size>1) {
            MPI_Allreduce(MPI_IN_PLACE,&failure,1,MPI_INT,MPI_MIN,comm);
            if(failure<size)MPI_Bcast(message.data(),int(message.size()),MPI_CHAR,failure,comm);
        }
#endif
        if(failure<size)reject("rank "+std::to_string(failure)+": "+message.data());
    }

    int change(int request) const {
#if defined(SF_NATIVE_PCG_MPI)
        if(size>1)MPI_Allreduce(MPI_IN_PLACE,&request,1,MPI_INT,MPI_MAX,comm);
#endif
        return request;
    }

    void sum(Vector& data) const {
#if defined(SF_NATIVE_PCG_MPI)
        if(size>1)MPI_Allreduce(MPI_IN_PLACE,data.data(),int(data.size()),MPI_DOUBLE,MPI_SUM,comm);
#else
        (void)data;
#endif
    }

    // 这里只在结构变动时传输行段边界和迭代终止条件。Krylov 循环不能在不同进程上提前退出。
    std::vector<Key> partitions(const SparseSystem& system,const FDM::LinearSolverConfig& config) const {
        std::array<Key,3> range{system.firstRow,system.lastRow,system.globalSize};
        std::array<double,4> controls{double(config.maxIterations),config.relativeTolerance,config.absoluteTolerance,
                                      double(config.solutionPrecision==FDM::SolutionPrecision::Compensated)};
        auto expected=controls;
        std::vector<Key> rows,first;
        prepare([&] {rows.resize(3*std::size_t(size));first.resize(size);});
#if defined(SF_NATIVE_PCG_MPI)
        if(size>1) {
            MPI_Allgather(range.data(),3,MPI_INT64_T,rows.data(),3,MPI_INT64_T,comm);
            MPI_Bcast(expected.data(),int(expected.size()),MPI_DOUBLE,0,comm);
        } else
#endif
        std::copy(range.begin(),range.end(),rows.begin());
        prepare([&] {
            if(controls!=expected)reject("different stopping rules across partitions");
            Key next=0;
            for(int p=0;p<size;++p) {
                const auto* part=rows.data()+3*std::size_t(p);
                if(part[0]!=next || part[1]<next || part[1]>=part[2] || part[2]!=system.globalSize)
                    reject("owned rows must cover one contiguous interval per rank");
                first[p]=next;
                next=part[1]+1;
            }
            if(next!=system.globalSize)reject("incomplete distributed row coverage");
        });
        return first;
    }

    // 结构握手核对成对边的两个编号和稳定实体号，值更新时不再重复传输索引。
    void connect(const SparseSystem& system,const std::vector<Key>& first,std::vector<Key>& keys) {
        const int n=int(system.rows.size());
        std::vector<int> counts,received,displacements;
        std::vector<Key> local,remote;
        prepare([&] {
            edges.clear();peers.clear();offset.clear();
            for(int i=0;i<n;++i) {
                const auto& row=system.rows[i];
                for(int j=0;j<int(row.columns.size());++j) {
                    const Key col=row.columns[j];
                    if(col>=system.firstRow && col<=system.lastRow)continue;
                    const int owner=int(std::upper_bound(first.begin(),first.end(),col)-first.begin())-1;
                    edges.push_back({owner,i,j,std::min(row.globalRow,col),std::max(row.globalRow,col)});
                }
            }
            if(edges.size()>std::size_t(std::min(maxCount/3,maxCount-n)))reject("remote columns exceed local index range");
            std::sort(edges.begin(),edges.end());
            counts.assign(size,0);received.resize(size);displacements.resize(size);
            send.resize(edges.size());local.resize(3*edges.size());remote.resize(local.size());
            keys=system.rowKeys;keys.resize(n+edges.size());
            for(int j=0;j<int(edges.size());++j) {
                const auto& e=edges[j];
                if(!counts[e.peer]) {
                    peers.push_back(e.peer);offset.push_back(j);
                    displacements[e.peer]=3*j;
                } else if(!(edges[j-1]<e))reject("duplicate off-rank column");
                counts[e.peer]+=3;
                local[3*j]=e.low;local[3*j+1]=e.high;local[3*j+2]=keys[e.row];
            }
            offset.push_back(int(edges.size()));
#if defined(SF_NATIVE_PCG_MPI)
            requests.resize(2*peers.size());
#endif
        });
#if defined(SF_NATIVE_PCG_MPI)
        if(size>1) {
            MPI_Alltoall(counts.data(),1,MPI_INT,received.data(),1,MPI_INT,comm);
            prepare([&] {if(received!=counts)reject("off-rank adjacency is not symmetric");});
            MPI_Alltoallv(local.data(),counts.data(),displacements.data(),MPI_INT64_T,
                          remote.data(),counts.data(),displacements.data(),MPI_INT64_T,comm);
        }
#endif
        prepare([&] {
            for(int j=0;j<int(edges.size());++j) {
                if(remote[3*j]!=edges[j].low || remote[3*j+1]!=edges[j].high)
                    reject("missing transposed edge in neighbor graph");
                keys[n+j]=remote[3*j+2];
            }
        });
    }

    void begin(double* incoming) {
#if defined(SF_NATIVE_PCG_MPI)
        for(std::size_t p=0;p<peers.size();++p)
            MPI_Irecv(incoming+offset[p],offset[p+1]-offset[p],MPI_DOUBLE,peers[p],0,comm,&requests[p]);
        for(std::size_t p=0;p<peers.size();++p)
            MPI_Isend(send.data()+offset[p],offset[p+1]-offset[p],MPI_DOUBLE,peers[p],0,comm,&requests[p+peers.size()]);
#else
        (void)incoming;
#endif
    }

    void finish() {
#if defined(SF_NATIVE_PCG_MPI)
        if(!requests.empty())MPI_Waitall(int(requests.size()),requests.data(),MPI_STATUSES_IGNORE);
#endif
    }
};

} // namespace

struct ReproduciblePCG::Impl {
    explicit Impl(const FDM::LinearSolverConfig& settings) : config(settings) {}
    FDM::LinearSolverConfig config;
    Exchange exchange;
    ReuseStatistics stats;
    MatrixRevision current;
    int n=0;
    // position 给出原行内取值槽，column 给出工作向量上的局部下标（含跨区边的只读副本）。
    // transpose 和 source 只服务系数核验，不出现在矩阵向量积的内循环。
    std::vector<int> begin,column,position,transpose,source,inner,border;
    std::vector<Key> identity;
    Vector coefficient,diagonal,neighbor,x,low,r,z,p,ap,packed,segment;
    std::vector<Math::CompensatedDot> solution;

    void graph(const SparseSystem& system) {
        const auto first=exchange.partitions(system,config);
        n=int(system.rows.size());
        std::vector<Key> keys;
        exchange.connect(system,first,keys);
        exchange.prepare([&] {
            identity=system.rowKeys;
            begin.resize(n+1);begin[0]=0;
            for(int i=0;i<n;++i)begin[i+1]=begin[i]+int(system.rows[i].columns.size());
            const int nz=begin.back();
            column.resize(nz);position.resize(nz);transpose.assign(nz,-1);coefficient.resize(nz);
            diagonal.resize(n);
            neighbor.resize(exchange.edges.size());source.resize(exchange.edges.size());
            inner.clear();border.clear();
            std::vector<int> remote(nz,-1),order;
            for(int j=0;j<int(exchange.edges.size());++j) {
                const auto& edge=exchange.edges[j];
                remote[begin[edge.row]+edge.slot]=n+j;
            }
            // 以原始实体列号为唯一算术顺序；每行分区号或 rank 连续编号的排列都不参与。
            for(int i=0;i<n;++i) {
                const auto& row=system.rows[i];
                const int width=int(row.columns.size());
                order.resize(width);
                bool touches=false;
                const auto index=[&](int j) {
                    const int ghost=remote[begin[i]+j];
                    return ghost>=0?ghost:int(row.columns[j]-system.firstRow);
                };
                for(int j=0;j<width;++j)order[j]=j;
                std::sort(order.begin(),order.end(),[&](int a,int b){return keys[index(a)]<keys[index(b)];});
                bool self=false;
                for(int j=0;j<width;++j) {
                    const int k=begin[i]+j,c=index(order[j]);
                    if(keys[c]<0 || (j && keys[c]==keys[column[k-1]]))reject("missing or duplicate stable column identity");
                    column[k]=c;position[k]=order[j];
                    if(c==i)self=true;
                    if(c>=n){touches=true;source[c-n]=k;}
                }
                if(!self)reject("missing diagonal entry");
                (touches?border:inner).push_back(i);
            }
            for(int i=0;i<n;++i)for(int k=begin[i];k<begin[i+1];++k) {
                const int j=column[k];
                if(j>=n)continue;
                for(int t=begin[j];t<begin[j+1];++t)
                    if(column[t]==i){transpose[k]=t;break;}
                if(transpose[k]<0)reject("local adjacency is not symmetric");
            }
            x.resize(keys.size());p.resize(keys.size());r.resize(n);z.resize(n);ap.resize(n);
            solution.reserve(n);
            if(config.solutionPrecision==FDM::SolutionPrecision::Compensated)low.resize(keys.size());
            Math::Binary64Sum{}.encode(segment);
            packed.reserve(2*segment.size()+1);
        });
    }

    void update(const SparseSystem& system) {
        exchange.prepare([&] {
            for(int i=0;i<n;++i)for(int k=begin[i];k<begin[i+1];++k) {
                const double a=system.rows[i].values[position[k]];
                coefficient[k]=a;
                if(column[k]==i) {
                    if(!(a>0.))reject("Jacobi requires a positive diagonal at row "+std::to_string(identity[i]));
                    diagonal[i]=a;
                }
            }
            for(std::size_t k=0;k<source.size();++k)exchange.send[k]=coefficient[source[k]];
        });
        exchange.begin(neighbor.data());
        bool symmetric=true;
        for(std::size_t k=0;k<transpose.size();++k)if(transpose[k]>=0)
            symmetric=symmetric && coefficient[k]==coefficient[transpose[k]];
        exchange.finish();
        exchange.prepare([&] {
            if(!symmetric || exchange.send!=neighbor)reject("PCG needs the same coefficient on each transposed pair");
        });
        ++stats.coefficientUpdates;
        ++stats.preconditionerRefreshes;
    }

    // v 的前 n 项只读。通信期间算所有内区行，完成后再读边界行，逐行运算顺序不变。
    // 真残差用 b-Ax 的补偿短行；Krylov 乘积按相同列序使用显式 FMA。
    void multiply(Vector& v,Vector& out,const Vector* rhs=nullptr,bool paired=false) {
        // 两部分都来自同一持有者。低位只在真实残差核对时传输，搜索方向和 Jacobi 仍用 double。
        if(paired) {
            for(std::size_t j=0;j<exchange.edges.size();++j)exchange.send[j]=low[exchange.edges[j].row];
            exchange.begin(low.data()+n);
            exchange.finish();
        }
        for(std::size_t j=0;j<exchange.edges.size();++j)exchange.send[j]=v[exchange.edges[j].row];
        exchange.begin(v.data()+n);
        const auto apply=[&](const std::vector<int>& rows) {
            if(rhs) {
                for(int i:rows) {
                    Math::CompensatedDot residual((*rhs)[i]);
                    for(int j=begin[i];j<begin[i+1];++j)residual.addProduct(-coefficient[j],v[column[j]]);
                    if(paired)for(int j=begin[i];j<begin[i+1];++j)residual.addProduct(-coefficient[j],low[column[j]]);
                    out[i]=residual.value();
                }
            } else {
                for(int i:rows) {
                    double value=0.;
                    for(int j=begin[i];j<begin[i+1];++j)value=std::fma(coefficient[j],v[column[j]],value);
                    out[i]=value;
                }
            }
        };
        apply(inner);
        exchange.finish();
        apply(border);
    }

    // 一次归约合并各标量的位段。最后一列记录范数向量是否非零，不能把平方全面下溢当作零残差。
    template<std::size_t N>
    std::array<double,N> combine(const std::array<Math::Binary64Sum,N>& sums,bool nonzero=false) {
        auto width=segment.size();
        packed.resize(N*width+1);
        for(std::size_t j=0;j<N;++j) {
            sums[j].encode(segment);
            std::copy(segment.begin(),segment.end(),packed.begin()+j*width);
        }
        packed.back()=double(nonzero);
        exchange.sum(packed);
        std::array<double,N> result;
        for(std::size_t j=0;j<N;++j) {
            std::copy_n(packed.begin()+j*width,width,segment.begin());
            result[j]=Math::Binary64Sum::decode(segment);
        }
        if(result[0]==0. && packed.back()!=0.)reject("squared norm of a nonzero vector underflowed");
        return result;
    }

    double norm(const Vector& value) {
        std::array<Math::Binary64Sum,1> sum{};
        bool nonzero=false;
        for(int i=0;i<n;++i) {
            nonzero=nonzero || value[i]!=0.;
            sum[0].add(std::fma(value[i],value[i],0.));
        }
        return std::sqrt(combine(sum,nonzero)[0]);
    }

    double curvature() {
        std::array<Math::Binary64Sum,1> sum{};
        for(int i=0;i<n;++i)sum[0].add(std::fma(p[i],ap[i],0.));
        const double value=combine(sum)[0];
        if(!(value>0.))reject("nonpositive p^T A p in conjugate gradients");
        return value;
    }

    // 同一轮归约给出 ||r||² 和 r^T D^-1 r，所有分区使用同一收敛判据。
    std::array<double,2> precondition() {
        std::array<Math::Binary64Sum,2> sums{};
        bool nonzero=false;
        for(int i=0;i<n;++i) {
            z[i]=r[i]/diagonal[i];
            nonzero=nonzero || r[i]!=0.;
            sums[0].add(std::fma(r[i],r[i],0.));
            sums[1].add(std::fma(r[i],z[i],0.));
        }
        return combine(sums,nonzero);
    }

    SolveResult iterate(const SparseSystem& system) {
        const bool paired=!low.empty();
        if(paired)std::fill_n(low.begin(),n,0.);
        if(system.initialGuess.empty())std::fill_n(x.begin(),n,0.);
        else std::copy(system.initialGuess.begin(),system.initialGuess.end(),x.begin());
        const double b=norm(system.rhs);
        const double threshold=std::max(config.absoluteTolerance,config.relativeTolerance*b);
        if(!std::isfinite(threshold))reject("non-finite absolute residual limit");
        multiply(x,r,&system.rhs);
        int count=0;
        auto pair=precondition();
        double error=std::sqrt(pair[0]);
        // 每段以真实残差起步。搜索方向只用 r,z,p，故 x 可在补偿内积中累计，
        // 到验收点再按声明提取高位或高低两部分。不能用递推残差代表这个解。
        const auto start=[&] {
            solution.clear();
            for(int i=0;i<n;++i) {
                solution.emplace_back(x[i]);
                if(paired)solution.back().addProduct(1.,low[i]);
            }
            std::copy(z.begin(),z.end(),p.begin());
        };
        start();
        while(error>threshold && count<config.maxIterations) {
            if(!(pair[1]>0.))reject("nonpositive preconditioned residual product");
            multiply(p,ap);
            const double alpha=pair[1]/curvature();
            if(!(alpha>0. && std::isfinite(alpha)))reject("invalid PCG step");
            for(int i=0;i<n;++i) {
                solution[i].addProduct(alpha,p[i]);
                r[i]=std::fma(-alpha,ap[i],r[i]);
            }
            ++count;
            const double previous=pair[1];
            pair=precondition();
            error=std::sqrt(pair[0]);
            if(error<=threshold || count==config.maxIterations) {
                for(int i=0;i<n;++i) {
                    x[i]=solution[i].value();
                    if(paired)low[i]=solution[i].remainder();
                }
                multiply(x,r,&system.rhs,paired);
                pair=precondition();
                error=std::sqrt(pair[0]);
                // 更换为原矩阵残差同时重建搜索方向，迭代总预算和精度要求不变。
                if(error>threshold && count<config.maxIterations)start();
                continue;
            }
            const double beta=pair[1]/previous;
            if(!(beta>0. && std::isfinite(beta)))reject("invalid PCG direction coefficient");
            for(int i=0;i<n;++i)p[i]=std::fma(beta,p[i],z[i]);
        }
        if(!(error<=threshold)) {
            std::ostringstream message;
            message.precision(17);
            message<<"true residual ||b-Ax||2="<<error<<" exceeds "<<threshold
                   <<" after "<<count<<" iterations, ||b||2="<<b;
            reject(message.str());
        }
        SolveResult result;
        result.relativeResidual=b==0.?error:error/b;
        if(!std::isfinite(result.relativeResidual))reject("nonfinite relative residual");
        result.iterations=count;
        result.converged=true;
        if(paired) {
            multiply(x,r,&system.rhs);
            const double rounded=norm(r);
            result.roundedResidual=b==0.?rounded:rounded/b;
            if(!std::isfinite(*result.roundedResidual))reject("nonfinite rounded residual");
        }
        exchange.prepare([&]{
            result.solution.assign(x.begin(),x.begin()+n);
            if(paired)result.solutionLow.assign(low.begin(),low.begin()+n);
        });
        return result;
    }

    SolveResult solve(const SparseSystem& system,MatrixRevision revision,std::exception_ptr error) {
        const auto old=current;
        current.reset();
        exchange.prepare([&] {
            if(error)std::rethrow_exception(error);
            if(system.rows.size()>=maxCount || system.rowKeys.size()!=system.rows.size())
                reject("expected a stable row identity on each locally addressable row");
            if(old && revision && identity!=system.rowKeys)reject("row identity changed without invalidation");
            if(!old || !revision) {
                std::size_t nz=0;
                for(const auto& row:system.rows) {
                    if(row.columns.size()>maxCount-nz)reject("local nonzeros exceed index range");
                    nz+=row.columns.size();
                }
            }
        });
        const int change=exchange.change(!revision || !old?Graph:*revision!=*old?Values:Same);
        if(change==Graph) {
            graph(system);
            ++stats.structureRebuilds;
        }
        if(change!=Same)update(system);
        current=revision;
        ++stats.rhsUpdates;
        auto result=iterate(system);
        ++stats.solves;
        return result;
    }
};

ReproduciblePCG::ReproduciblePCG(const FDM::LinearSolverConfig& config)
    :impl_(std::make_unique<Impl>(config)) {}
ReproduciblePCG::~ReproduciblePCG()=default;

SolveResult ReproduciblePCG::solve(const SparseSystem& system,MatrixRevision revision,std::exception_ptr error) {
    return impl_->solve(system,revision,error);
}
void ReproduciblePCG::invalidateStructure() {impl_->current.reset();}
const ReuseStatistics& ReproduciblePCG::statistics() const {return impl_->stats;}

} // namespace SF::LinearAlgebra
