#pragma once
/// @file SF_formulaCentral6.h
/// @brief Sixth-order scalar diffusion on uniform Cartesian axes.
#include "solver/discretization/SF_formulaOperator.h"

namespace SF::Discretization {
/// Read the published stage with ILW, direct diffusion parity or explicitly even extensions. Pair differences
/// annihilate constant states before applying the inverse squared spacing.
inline System::FormulaValueKernel central6StageKernel(double D, std::size_t slot,int coefficient=-1) {
    return [D,slot,coefficient](const System::FormulaValues& v,int cell,int) {
        double result=0.;
        for(int axis=0;axis<3;++axis) {
            const double h=v.spacing(axis);
            if(h==0.) continue;
            const auto q=[&](int offset){return v.boundNeighbor(slot,cell,axis,offset,0);};
            const double center=q(0);
            const auto pair=[&](int j){return (q(j)-center)+(q(-j)-center);};
            if(coefficient>=0) {
                // (L(Dq)+D L(q)-q L(D))/2. Each undirected pair has
                // one symmetric weight and opposite signed increments.
                const auto a=[&](int j){return v.boundNeighbor(coefficient,cell,axis,j,0);};
                const double local=a(0);
                const auto flux=[&](int j){return (.5*local+.5*a(j))*(q(j)-center);};
                const auto sum=[&](int j){return flux(j)+flux(-j);};
                result+=(270.*sum(1)-27.*sum(2)+2.*sum(3))/(180.*h*h);
            } else result+=D*(270.*pair(1)-27.*pair(2)+2.*pair(3))/(180.*h*h);
        }
        return result;
    };
}
}
