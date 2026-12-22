#pragma once
/// @file wallExact.h
/// @brief Analytic states shared by the wall and viscous stencil checks.
#include "solver/boundary/reconstruction/ILW/SF_wallPolynomial.h"
#include "methods/math/geometry/SF_analyticSurface.h"
#include "solver/discretization/diffusion/SF_viscousCentral6.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <map>
using namespace SF::Boundary::ILW;
using namespace SF::Math::Geometry;
constexpr double mu=.12,kappa=.08,R=3.;
constexpr Point slope{1.8,-2.4,1.3};

// U=grad(phi) and p=p_ref+4 mu laplacian(phi)/3 satisfy all three
// stationary momentum constraints. F is positive outside, zero on the wall.
WallValues exact(Point x,bool sphere) {
    const double d=x.y+(sphere ? .5*norm2(x)/R:0.);
    const Point gradD=Point{0,1,0}+(sphere ? 1./R:0.)*x;
    const double lapD=sphere ? 3./R:0.;
    const double scale=std::exp(dot(slope,x));
    auto u=scale*(2.*d*gradD+d*d*slope);
    const double lap=scale*(2*norm2(gradD)+2*d*lapD+4*d*dot(slope,gradD)+d*d*norm2(slope));
    return {u.x,u.y,u.z,5.+4./3*mu*lap,3.+d*d*std::exp(dot(Point{-.7,2.1,1.7},x))};
}

