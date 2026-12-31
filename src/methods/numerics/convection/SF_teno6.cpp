/// @file SF_teno6.cpp
/// @brief Fu、Hu、Adams 的标准 TENO6，使用单元均值多项式的导数平方积分选取子模板。

#include "SF_teno6.h"
#include "SF_tenoWeights.h"
#include "methods/numerics/Flux/SF_face.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace SF::TENO6 {
namespace {

constexpr double square(double x) { return x*x; }

// 对应 (1,-8,37,37,-8,1)/60。差值写法保留常量，镜像输入的运算顺序对称。
inline double central(const double (&v)[6]) {
    return (.5*v[2]+.5*v[3])+((v[0]-v[2])+(v[5]-v[3])-8.*((v[4]-v[3])-(v[2]-v[1])))/60.;
}

// 六点全模板的 Jiang–Shu 指标。以相邻差分构造均值插值多项式在中心的各阶导数，
// 再用正交多项式的平方和积分，避免在大常值背景上直接相消二次型的各项。
double fullSmoothness(double a,double b,double c,double d,double e) {
    const double b5=(e+a)-4.*(d+b)+6.*c;
    const double b4=(d-a)-3.*(c-b);
    const double b3=.5*((d-c)-(b-a))-.25*b5;
    const double b2=c-b-b4/12.;
    const double b1=.5*(b+c)-b3/6.-b5/120.;
    const double high=square(b4)+square(b5);
    return square(b1)+square(b2)+square(b3)+high
         + (square(b2-b4/60.)+square(b3-b5/60.)+high)/12.
         + (square(b3-b5/42.)+high)/720.
         + high/100800.+square(b5)/25401600.;
}

} // namespace

Selection select(const double (&v)[6]) {
    for (double value:v)
        if (!std::isfinite(value))
            throw std::invalid_argument("TENO6 requires six finite scalar samples.");

    const double a=v[1]-v[0], b=v[2]-v[1], c=v[3]-v[2], d=v[4]-v[3], e=v[5]-v[4];
    // 子模板次序为中心三点、右三点、左三点、右四点。最后一项只读 i 至 i+3。
    const double third=(e-d)-(d-c);
    const double second=d-c-third;
    const double first=c-.5*second-third/6.;
    const double beta[]={
        .25*square(b+c)+(13./12.)*square(c-b),
        .25*square(3.*c-d)+(13./12.)*square(d-c),
        .25*square(3.*b-a)+(13./12.)*square(b-a),
        square(first)+(13./12.)*square(second)+(781./720.)*square(third)
    };
    const double tau=std::abs(fullSmoothness(a,b,c,d,e)-(4.*beta[0]+beta[1]+beta[2])/6.);
    constexpr double eps=1.e-40, cutoff=1.e-7;
    double gamma[4];
    const double sum=Numerics::TENO::scaledSixthPowers(beta,tau,eps,gamma);
    constexpr int linear[]={9,6,1,4};
    int active=0, weight[4];
    for (int k=0;k<4;++k) {
        weight[k]=gamma[k]>=cutoff*sum ? linear[k] : 0;
        active+=weight[k];
    }
    if (!active)
        throw std::runtime_error("TENO6 rejected every candidate stencil.");

    // 全部保留时，按关于面成对的运算顺序计算同一中心公式，正反序不会产生舍入跳跃。
    double face;
    if (active==20) {
        face=central(v);
    } else {
        const double increment=2.*(weight[0]*(b+2.*c)+weight[1]*(4.*c-d)+weight[2]*(5.*b-2.*a))
                             + weight[3]*(9.*c-4.*d+e);
        face=v[2]+increment/(12.*active);
    }
    if (!std::isfinite(face))
        throw std::overflow_error("TENO6 reconstructed a non-finite face value.");
    return {face,active==20};
}

double reconstruct(const double (&v)[6]) {
    return select(v).value;
}

void centralFlux(const double (&q)[6][5],const double normal[3],double gamma,double out[5]) {
    double values[5][6];
    for (int j=0;j<6;++j) {
        double nodal[5];
        Flux::physicalEulerFlux(q[j],normal,gamma,nodal);
        for (int v=0;v<5;++v) values[v][j]=nodal[v];
    }
    for (int v=0;v<5;++v) {
        out[v]=central(values[v]);
        if (!std::isfinite(out[v]))
            throw std::overflow_error("TENO6 central nodal flux is not finite.");
    }
}

} // namespace SF::TENO6
