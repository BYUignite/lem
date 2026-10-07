#include <iostream>
#include <algorithm>                 // min_element
#include "Variable_ygas.h"
#include "BC.h"
#include "yaml-cpp/yaml.h"

using namespace std;
using namespace Cantera;

////////////////////////////////////////////////////////////////////////////////
// Constructor
// @param _name variable name
// @param _ngrd size of data array

Variable_ygas::Variable_ygas(const string _name, const size_t _ngrd, const size_t _nvar,
                             std::shared_ptr<Cantera::ThermoPhase> gas) :
    Variable(_name), 
    nsp(_nvar),
    {

    data = vector<vector<double>>(_ngrd, vector<double>(_nvar, 0.0));
    rateTrnv = vector<vector<double>>(_ngrd, vector<double>(_nvar, 0.0));

    //----------- boundary conditions

    YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");

    char loType = inputFile["case_data"]["ygas"]["BC"]["loType"].as<char>(); // left boundary condition type (d, n, or p)
    char hiType = inputFile["case_data"]["ygas"]["BC"]["hiType"].as<char>(); // left boundary condition type (d, n, or p)
    bc.loType = loType=='D' ? BCT::D : (loType=='N' ? BCT::N : BCT::P);
    bc.hiType = hiType=='D' ? BCT::D : (hiType=='N' ? BCT::N : BCT::P);

    if(bc.loType == BCT::P || bc.hiType == BCT::P)
        bc.loType = bc.hiType = BCT::P;

    if(bc.loType != BCT::P) {            // load bc data values
        bc.lo.resize(nsp);
        bc.hi.resize(nsp);

        YAML::Node yy = inputFile["case_data"]["ygas"]["BC"]["lo"];
        for(auto it=yy.begin(); it!=yy.end(); it++)
        bc.lo[gas->speciesIndex(it->first.as<string>())] = it->second.as<double>();

        yy = inputFile["case_data"]["ygas"]["BC"]["hi"];
        for(auto it=yy.begin(); it!=yy.end(); it++)
        bc.hi[gas->speciesIndex(it->first.as<string>())] = it->second.as<double>();
    }

    //----------- initialize data

    //----------- 

    Dref = inputFile["case_data"]["ygas"]["Dref"].as<double>();

}

////////////////////////////////////////////////////////////////////////////////
// Minimum transport-based timestep size (explicit Euler stability)
// todo: fix D

double Variable_ygas::get_dtmin(const Grid &grd) {

    const double D=1.0; // todo
    auto min_iter= min_element(grd.dx.begin(), grd.dx.end());
    return 0.5 * (*min_iter) * (*min_iter) / D; 
}

////////////////////////////////////////////////////////////////////////////////
// Get fluxes on cell faces, ordered on physical grid (no index array mapping here)
//
// 0   1   2   3   4
// | * | * | * | * |
//   0   1   2   3 
//
// j_i = -rho*D_i*grad(y_i) - rho*D_i*y_i/M * grad(M)

vector<vector<double>> Variable_ygas::getFluxes(const Grid &grd,
                                                const Variable &h,
                                                shared_ptr<ThermoPhase> gas,
                                                shared_ptr<Transport>   trn) {

    //todo: hbclo, hbchi
    /////////////////

    vector<vector<double>>        flux(grd.ngrd+1, vector<double>(nsp));
    const vector<vector<double>> &y = data;
    const vector<size_t>         &I = grd.I;


    int ngrd = grd.ngrd;

    ///////////////// cell center rho, D, M

    vector<vector<double>> D(ngrd, vector<double>(nsp));
    vector<double>         rho(ngrd);
    vector<double>         M(ngrd);

    for(int i=0; i<ngrd; i++) {
        gas->setMassFractions_NoNorm(y[I[i]].data());
        gas->setState_HP(h.getData(I[i]), gas->pressure());

        rho[i] = gas->density();
        M[i]   = gas->meanMolecularWeight();
        trn->getMixDiffCoeffs(D[i].data());
    }

    ///////////////// interpolate to faces

    vector<vector<double>> Df(ngrd+1, vector<double>(nsp));
    vector<vector<double>> yf(ngrd+1, vector<double>(nsp));
    vector<double>         rhof(ngrd+1);
    vector<double>         Mf(ngrd+1);

    //--------------- interior

    double f;                                       // interpolation factor
    for(size_t i=1; i<ngrd; i++) {                  // interior faces
        f = grd.dx[i-1]/(grd.dx[i-1] + grd.dx[i]);  // interpolation factor
        rhof[i] = rho[i-1]*(1.0-f) + rho[i]*f;
        Mf[i]   = M[i-1]  *(1.0-f) + M[i]  *f;
        for(size_t k=0; k<nsp; k++) {
            yf[i][k] = y[I[i-1]][k]*(1.0-f) + y[I[i]][k]*f;
            Df[i][k] = D[i-1][k]*(1.0-f) + D[i][k]*f;
        }
    }

    //--------------- boundaries (lo)

    if(bc.loType == BCT::P) {
        f = grd.dx.back()/(grd.dx.back() + grd.dx[0]);  // interpolation factor
        rhof[0] = rho.back()*(1.0-f) + rho[0]*f;
        Mf[0]   = M.back()  *(1.0-f) + M[0]  *f;
        for(size_t k=0; k<nsp; k++) {
            yf[0][k] = y[I.back()][k]*(1.0-f) + y[I[0]][k]*f;
            Df[0][k] = D.back()[k]*(1.0-f) + D[0][k]*f;
        }
    }
    else if(bc.loType == BCT::D) {
        for(size_t k=0; k<nsp; k++)
            yf[0][k] = bc.lo[k];
        gas->setMassFractions_NoNorm(yf[0].data());
        gas->setState_HP(h.bc.lo[0], gas->pressure());
        rhof[0] = gas->density();
        Mf[0]   = gas->meanMolecularWeight();
        trn->getMixDiffCoeffs(Df[0].data());
    }
    // BCT::N not needed

    //--------------- boundaries (hi)

    if(bc.hiType == BCT::P) {
        rhof.back() = rhof[0];
        Mf.back() = Mf[0];
        for(size_t k=0; k<nsp; k++) {
            yf.back()[k] = yf[0][k];
            Df.back()[k] = Df[0][k];
        }
    }
    else if(bc.hiType == BCT::D) {
        for(size_t k=0; k<nsp; k++)
            yf.back()[k] = bc.hi[k];
        gas->setMassFractions_NoNorm(yf.back().data());
        gas->setState_HP(h.bc.hi[0], gas->pressure());
        rhof.back() = gas->density();
        Mf.back()   = gas->meanMolecularWeight();
        trn->getMixDiffCoeffs(Df.back().data());
    }
    // BCT::N not needed

    ///////////////// fluxes

    //--------------- interior

    double gradM;
    double gradY;
    double gfac;
    for(size_t i=1; i<ngrd; i++) {
        gfac = 2.0/(grd.dx[i-1]+grd.dx[i]);
        gradM = (M[i] - M[i-1]) * gfac;
        for(size_t k=0; k<nsp; k++) {
            gradY = (y[I[i]][k] - y[I[i-1]][k]) * gfac;
            flux[i][k] = -rhof[i]*Df[i][k] * (gradY + yf[i][k]/Mf[i]*gradM);
        }
    }

    //--------------- boundaries (lo)

    if(bc.loType == BCT::N) {
        for(size_t k=0; k<nsp; k++)
            flux[0][k] = bc.lo[k];
    }
    else if(bc.loType == BCT::P) {
        gfac = 2.0/(grd.dx[0]+grd.dx.back());
        gradM = (M[0] - M.back()) * gfac;
        for(size_t k=0; k<nsp; k++) {
            gradY = (y[I[0]][k] - y[I.back()][k]) * gfac;
            flux[0][k] = -rhof[0]*Df[0][k] * (gradY + yf[0][k]/Mf[0]*gradM);
        }
    }
    else {   // BCT::D
        gfac = 2.0/grd.dx[0];
        gradM = (M[0] - Mf[0]) * gfac;
        for(size_t k=0; k<nsp; k++) {
            gradY = (y[I[0]][k] - yf[0][k]) * gfac;
            flux[0][k] = -rhof[0]*Df[0][k] * (gradY + yf[0][k]/Mf[0]*gradM);
        }
    }

    //--------------- boundaries (hi)

    if(bc.hiType == BCT::N) {
        for(size_t k=0; k<nsp; k++)
            flux.back()[k] = bc.hi[k];
    }
    else if(bc.hiType == BCT::P) {
        flux.back() = flux[0];
    }
    else {   // BCT::D
        gfac = 2.0/grd.dx.back();
        gradM = (Mf.back() - M.back()) * gfac;
        for(size_t k=0; k<nsp; k++) {
            gradY = (yf.back()[k] - y[I.back()][k]) * gfac;
            flux.back()[k] = -rhof.back()*Df.back()[k] * (gradY + yf.back()[k]/Mf.back()*gradM);
        }
    }
    ///////////////// enforce sum_i j_i = 0

    double jstar;                   // correction flux so sum(j)=0.
                                    // ji_corrected = ji - Yi*jstar; jstar=sum(ji).
    for(int i=0; i<=ngrd; i++) {
        jstar = 0.0;
        for(int k=0; k<nsp; k++)
            jstar += flux[i][k];
        for(int k=0; k<nsp; k++)
            flux[i][k] -= y[I[i]][k] * jstar;
    }

    ///////////////// 

    return flux;
}

////////////////////////////////////////////////////////////////////////////////
// Set dmixf/dt at each cell on the physical ordered grid
// Values are on physical grid (no index array mapping here)
// Rate computed at point i should be applied to cell I[i]
// 0   1   2   3   4        // (little pictures help follow the code :-)
// | * | * | * | * |
//   0   1   2   3 

void Variable_ygas::setRateTrn(const Grid &grd) {

    //vector<double> flux = getFluxes(grd);
    //for(size_t i=0; i<grd.ngrd; i++)
    //    rateTrn[i] = -(flux[i+1] - flux[i])/grd.dx[i];
}

////////////////////////////////////////////////////////////////////////////////
// Advance one Explicit Euler step of size dt
// @param dt timestep size

void Variable_ygas::advance(const Grid &grd, double dt) {
    //todo for(size_t i=0; i<data.size(); i++)
    //        data[grd.I[i]] += dt *  rateTrn[i];
}
