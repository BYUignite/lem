
#include <algorithm>      // max
#include <cmath>          // abs
#include "Thermo.h"
#include "Variable.h"

using namespace std;

////////////////////////////////////////////////////////////////////////////////
/// @file regrid.cc
/// @brief Conservative grid regularization functions for variable-density LEM.
////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////
/// @brief Projects cell densities from a source grid onto a target grid.
///
/// Computes target cell densities conservatively, which are needed to project
/// mass-specific quantities:
/// @verbatim
/// source: i    |  *  |        *        |     *     |   *   |
///              ---------------------------------------------
/// target: j    |     *    |     *    |     *    |     *    |
/// @endverbatim
///
/// @param xfs @input Vector of cell-face positions on the source grid.
/// @param xft @input Vector of cell-face positions on the target grid.
/// @param ρs  @input Vector of cell densities on the source grid.
/// @return Vector of projected cell densities on the target grid.
////////////////////////////////////////////////////////////////////////////////

vector<double> project_ρ(const vector<double> &xfs, 
                         const vector<double> &xft, 
                         const vector<double> &ρs) {

    size_t ns = xfs.size() - 1;
    size_t nt = xft.size() - 1;
    size_t ifp = 0;
    vector<double> ρt(nt);

    for(size_t j=0; j<nt; j++) {            // loop cells j on target grid
        for(size_t i=ifp+1; i<=ns; i++) {   // loop faces i on source grid
            if(xfs[i] <= xft[j+1])
                ρt[j] += ρs[i-1]*(xfs[i]   - max(xfs[i-1], xft[j]));
            else {
                ρt[j] += ρs[i-1]*(xft[j+1] - max(xfs[i-1], xft[j]));
                ifp = i-1;
                break;
            }
        }
        ρt[j] /= (xft[j+1]-xft[j]);
    }
    return ρt;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Projects a mass-weighted intensive variable from a source grid onto a target grid.
///
/// Conservatively projects a mass-specific quantity @f$\phi@f$ (e.g., internal energy @f$u@f$
/// or species mass fraction @f$Y_k@f$) from the source grid to the target grid.
///
/// @param xfs @input Vector of cell-face positions on the source grid.
/// @param xft @input Vector of cell-face positions on the target grid.
/// @param ρs  @input Vector of cell densities on the source grid.
/// @param ρt  @input Vector of cell densities on the target grid.
/// @param φ   @input Vector of mass-specific variable values on the source grid.
/// @return Vector of projected variable values on the target grid.
////////////////////////////////////////////////////////////////////////////////

vector<double> project_φ(const vector<double> &xfs, 
                         const vector<double> &xft, 
                         const vector<double> &ρs, 
                         const vector<double> &ρt, 
                         const vector<double> &φ) {

    size_t ns = xfs.size() - 1;
    size_t nt = xft.size() - 1;
    size_t ifp = 0;
    vector<double> φt(nt);

    for(size_t j=0; j<nt; j++) {            // loop cells j on target grid
        for(size_t i=ifp+1; i<=ns; i++) {   // loop faces i on source grid
            if(xfs[i] <= xft[j+1])
                φt[j] += ρs[i-1]*φ[i-1]*(xfs[i]   - max(xfs[i-1], xft[j]));
            else {
                φt[j] += ρs[i-1]*φ[i-1]*(xft[j+1] - max(xfs[i-1], xft[j]));
                ifp = i-1;
                break;
            }
        }
        φt[j] /= ρt[j]*(xft[j+1]-xft[j]);
    }
    return φt;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Extracts a single species mass fraction profile ordered on the physical grid.
///
/// @param y  @input Species variable object (`Variable_ygas`).
/// @param yk @output Vector of mass fractions for species `k` on the physical grid.
/// @param k  @input Species index.
/// @param I  @input Grid permutation index array.
////////////////////////////////////////////////////////////////////////////////

void set_yk_from_y(const Variable &y, vector<double> &yk, size_t k, const vector<size_t> &I) {
    for(size_t i=0; i<yk.size(); i++)
        yk[i] = y.getData(I[i], k);
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Updates a single species mass fraction profile from physical-grid values.
///
/// @param y  @inout Species variable object (`Variable_ygas`).
/// @param yk @input Vector of mass fractions for species `k` on the physical grid.
/// @param k  @input Species index.
/// @param I  @input Grid permutation index array.
////////////////////////////////////////////////////////////////////////////////

void set_y_from_yk(Variable &y, const vector<double> &yk, size_t k, const vector<size_t> &I) {
    for(size_t i=0; i<yk.size(); i++)
        y.setData(I[i], k, yk[i]);
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Regularizes a non-uniform grid toward uniform spacing while conserving mass, energy, and species.
///
/// Projects density, internal energy, and species mass fractions onto a uniform
/// grid at constant volume, then performs an isentropic expansion/contraction
/// of each cell back to the system pressure `thrm.P`.
///
/// @param thrm @inout Thermo object.
/// @param grd  @inout Grid object.
/// @param ρ    @inout Vector of cell densities.
/// @param h    @inout Enthalpy variable object.
/// @param y    @inout Species mass fraction variable object.
/// @return Maximum relative cell-size deviation from uniformity (`max |dx - dxu| / dxu`).
////////////////////////////////////////////////////////////////////////////////

double regrid(Thermo &thrm, Grid &grd, vector<double> &ρ, Variable &h, Variable &y) {

    const vector<size_t> &I = grd.I;

    //--------------- set grid faces and uniform faces

    vector<double> xf(grd.ngrd+1);
    vector<double> xfu(grd.ngrd+1);
    xf[0] = 0.0;
    xfu[0] = 0.0;
    double dxu = grd.Ldomain/grd.ngrd;
    for(size_t i=0; i<grd.ngrd; i++) {
        xf[i+1]  = xf[i]  + grd.dx[i];
        xfu[i+1] = xfu[i] + dxu;
    }

    //--------------- internal energy
   
    vector<double> u(grd.ngrd);
    for(size_t i=0; i<grd.ngrd; i++) {
        thrm.gas->setMassFractions(y.getDataPtr(I[i]));
        thrm.gas->setState_HP(h.getData(I[i]), thrm.P);
        u[i] = thrm.gas->intEnergy_mass();
    }

    //--------------- project to uniform grid conserving mass, energy, and species

    vector<double> ρu = project_ρ(xf, xfu, ρ);
    u = project_φ(xf, xfu, ρ, ρu, u);
    vector<double> yk(grd.ngrd);
    for(size_t k=0; k<thrm.nsp; k++) {
        set_yk_from_y(y, yk, k, I);
        yk = project_φ(xf, xfu, ρ, ρu, yk);
        set_y_from_yk(y, yk, k, I);
    }

    //--------------- isentropic expansion/contraction back to P

    for(size_t i=0; i<grd.ngrd; i++) {
        thrm.gas->setMassFractions(y.getDataPtr(I[i]));
        thrm.gas->setState_UV(u[i], 1.0/ρu[i]);
        thrm.gas->setState_SP(thrm.gas->entropy_mass(), thrm.P);
        ρ[i] = thrm.gas->density();
        h.setData(I[i], thrm.gas->enthalpy_mass());
        grd.dx[i] = dxu*ρu[i]/ρ[i];
        grd.xpos[i] = (i==0 ? 0.5*grd.dx[0] : grd.xpos[i-1] + 0.5*(grd.dx[i-1]+grd.dx[i]));
    }
    grd.Ldomain = grd.xpos.back() + 0.5*grd.dx.back();

    //--------------- find degree of nonuniformity

    dxu = grd.Ldomain / grd.ngrd;
    double err = 0.0;
    double maxerr = 0.0;
    for(size_t i=0; i<grd.ngrd; i++) {
        err = abs(grd.dx[i] - dxu)/dxu;
        if(err > maxerr) maxerr = err;
    }
    return maxerr;
}
