/// @file ghost.cpp
/// @brief Compare three production ILW ghost layers to a heat-equation solution.
#include "SF_boundaryClosure.h"
#include <iomanip>
int main(){
 using namespace SF::Boundary::ILW::BoundaryClosure;
 for(int n:{8,16,32,64,128}){
  double h=1./n;
  std::vector<double> q;
  for(int j=1;j<=4;j++) q.push_back(std::exp(-j*h));
  auto g=normalPolynomial(5,h,0,.03,ScalarConstraint::Value,1,.03,q,3);
  std::cout<<n;
  for(int j=1;j<=3;j++) std::cout<<" "<<std::setprecision(16)<<std::abs(g.at(j)-std::exp(j*h));
  std::cout<<"\n";
 }
}
