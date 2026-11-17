#include <iostream>
#include "Variable_ygas.h"
#include "BC.h"
#include "batchReactor.h"
#include "yaml-cpp/yaml.h"

using namespace std;
using namespace Cantera;

////////////////////////////////////////////////////////////////////////////////
/// @brief Constructor for Variable_ygas.
///
/// @param _name @input Variable name.
/// @param _ngrd @input Number of grid cells.
/// @param thrm  @input Thermo object reference.
////////////////////////////////////////////////////////////////////////////////

Variable_ygas::Variable_ygas(const std::string _name, const size_t _ngrd, 
                             const Thermo &thrm) :
    Variable(_name), 
    nsp(thrm.gas->nSpecies()),
    y(data)
    {

    //-----------

    data    = vector<vector<double>>(_ngrd, vector<double>(nsp, 0.0));
    rateTrn = vector<vector<double>>(_ngrd, vector<double>(nsp, 0.0));

    vt = VT::ygas;

    //----------- boundary conditions

    YAML::Node ifile = YAML::LoadFile("../input/input.yaml");

    char loType = ifile["Vars"]["ygas"]["BC"]["loType"].as<char>(); // left boundary condition type (d, n, or p)
    char hiType = ifile["Vars"]["ygas"]["BC"]["hiType"].as<char>(); // left boundary condition type (d, n, or p)
    bc.loType = loType=='D' ? BCT::D : (loType=='N' ? BCT::N : BCT::P);
    bc.hiType = hiType=='D' ? BCT::D : (hiType=='N' ? BCT::N : BCT::P);

    if(bc.loType == BCT::P || bc.hiType == BCT::P)
        bc.loType = bc.hiType = BCT::P;

    if(bc.loType != BCT::P) {            // load bc data values
        bc.lo.resize(nsp);
        bc.hi.resize(nsp);

        if(bc.loType == BCT::D)
            bc.lo = ifile["Vars"]["ygas"]["BC"]["lo"].as<string>() == "Y0" ? thrm.y0 : thrm.y1;
        else if(bc.loType == BCT::N)
            bc.lo = vector<double>(nsp, ifile["Vars"]["ygas"]["BC"]["lo"].as<double>());

        if(bc.hiType == BCT::D)
            bc.hi = ifile["Vars"]["ygas"]["BC"]["hi"].as<string>() == "Y0" ? thrm.y0 : thrm.y1;
        else if(bc.hiType == BCT::N)
            bc.hi = vector<double>(nsp, ifile["Vars"]["ygas"]["BC"]["hi"].as<double>());
    }

    //----------- 

    unityLe = ifile["unityLe"].as<bool>();

    //----------- initialize data: (redone in LEM)

    for(size_t i=0; i<data.size(); i++)
        data[i] = i < data.size()/2 ? thrm.y0 : thrm.y1;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes species diffusive mass fluxes on cell faces assuming unity Lewis number.
///
/// @verbatim
/// 0   1   2   3   4
/// | * | * | * | * |
///   0   1   2   3 
/// @endverbatim
///
/// @param grd  @input Grid object.
/// @param h    @input Enthalpy variable.
/// @param thrm @inout Thermo object.
/// @return 2D vector of species diffusive fluxes at cell faces.
////////////////////////////////////////////////////////////////////////////////

vector<vector<double>> Variable_ygas::getFluxes_unityLe(const Grid &grd,
                                                        const Variable &h,
                                                        Thermo &thrm) {
    /////////////////

    vector<vector<double>> flux(grd.ngrd+1, vector<double>(nsp));
    const vector<size_t>   &I = grd.I;

    auto gas = thrm.gas;
    auto trn = thrm.trn;

    size_t ngrd = grd.ngrd;

    ///////////////// cell center rho, D, M

    vector<double> rhoD(ngrd);

    for(int i=0; i<ngrd; i++) {
        gas->setMassFractions_NoNorm(y[I[i]].data());
        gas->setState_HP(h.getData(I[i]), gas->pressure());
        rhoD[i] = trn->thermalConductivity()/gas->cp_mass();
    }

    ///////////////// interpolate to faces

    vector<vector<double>> yf(ngrd+1, vector<double>(nsp));
    vector<double>         rhoDf(ngrd+1);

    //--------------- interior

    double f;                                       // interpolation factor
    for(size_t i=1; i<ngrd; i++) {                  // interior faces
        f = grd.dx[i-1]/(grd.dx[i-1] + grd.dx[i]);  // interpolation factor
        rhoDf[i] = rhoD[i-1]*(1.0-f) + rhoD[i]*f;
        for(size_t k=0; k<nsp; k++)
            yf[i][k] = y[I[i-1]][k]*(1.0-f) + y[I[i]][k]*f;
    }

    //--------------- boundaries (lo)

    if(bc.loType == BCT::P) {
        f = grd.dx.back()/(grd.dx.back() + grd.dx[0]);  // interpolation factor
        rhoDf[0] = rhoD.back()*(1.0-f) + rhoD[0]*f;
        for(size_t k=0; k<nsp; k++)
            yf[0][k] = y[I.back()][k]*(1.0-f) + y[I[0]][k]*f;
    }
    else if(bc.loType == BCT::D) {
        yf[0] = bc.lo;
        gas->setMassFractions_NoNorm(yf[0].data());
        gas->setState_HP(h.bc.lo[0], gas->pressure());
        rhoDf[0] = trn->thermalConductivity()/gas->cp_mass();
    }
    // BCT::N not needed

    //--------------- boundaries (hi)

    if(bc.hiType == BCT::P) {
        rhoDf.back() = rhoDf[0];
        yf.back() = yf[0];
    }
    else if(bc.hiType == BCT::D) {
        yf.back() = bc.hi;
        gas->setMassFractions_NoNorm(yf.back().data());
        gas->setState_HP(h.bc.hi[0], gas->pressure());
        rhoDf.back() = trn->thermalConductivity()/gas->cp_mass();
    }
    // BCT::N not needed

    ///////////////// fluxes

    //--------------- interior

    double gradY;
    double gfac;
    for(size_t i=1; i<ngrd; i++) {
        gfac = 2.0/(grd.dx[i-1]+grd.dx[i]);
        for(size_t k=0; k<nsp; k++) {
            gradY = (y[I[i]][k] - y[I[i-1]][k]) * gfac;
            flux[i][k] = -rhoDf[i]*gradY;
        }
    }

    //--------------- boundaries (lo)

    if(bc.loType == BCT::N)
        flux[0] = bc.lo;
    else if(bc.loType == BCT::P) {
        gfac = 2.0/(grd.dx[0]+grd.dx.back());
        for(size_t k=0; k<nsp; k++) {
            gradY = (y[I[0]][k] - y[I.back()][k]) * gfac;
            flux[0][k] = -rhoDf[0]*gradY;
        }
    }
    else {   // BCT::D
        gfac = 2.0/grd.dx[0];
        for(size_t k=0; k<nsp; k++) {
            gradY = (y[I[0]][k] - yf[0][k]) * gfac;
            flux[0][k] = -rhoDf[0]*gradY;
        }
    }

    //--------------- boundaries (hi)

    if(bc.hiType == BCT::N)
        flux.back() = bc.hi;
    else if(bc.hiType == BCT::P)
        flux.back() = flux[0];
    else {   // BCT::D
        gfac = 2.0/grd.dx.back();
        for(size_t k=0; k<nsp; k++) {
            gradY = (yf.back()[k] - y[I.back()][k]) * gfac;
            flux.back()[k] = -rhoDf.back()*gradY;
        }
    }

    //---------------

    return flux;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes species diffusive mass fluxes on cell faces (mixture-averaged or unity Le).
///
/// Uses mixture-averaged diffusion with mean molecular weight gradient and
/// conservation correction flux:
/// @f[
/// j_i = -\rho D_i \nabla Y_i - \frac{\rho D_i Y_i}{M} \nabla M
/// @f]
///
/// @param grd  @input Grid object.
/// @param h    @input Enthalpy variable.
/// @param thrm @inout Thermo object.
/// @return 2D vector of species diffusive fluxes at cell faces.
////////////////////////////////////////////////////////////////////////////////

vector<vector<double>> Variable_ygas::getFluxes(const Grid &grd,
                                                const Variable &h,
                                                Thermo &thrm) {
    /////////////////

    if(unityLe)
        return getFluxes_unityLe(grd, h, thrm);

    /////////////////

    vector<vector<double>> flux(grd.ngrd+1, vector<double>(nsp));
    const vector<size_t>   &I = grd.I;

    auto gas = thrm.gas;
    auto trn = thrm.trn;

    size_t ngrd = grd.ngrd;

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
        yf[0] = bc.lo;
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
        yf.back() = yf[0];
        Df.back() = Df[0];
    }
    else if(bc.hiType == BCT::D) {
        yf.back() = bc.hi;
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

    if(bc.loType == BCT::N)
        flux[0] = bc.lo;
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

    if(bc.hiType == BCT::N)
        flux.back() = bc.hi;
    else if(bc.hiType == BCT::P)
        flux.back() = flux[0];
    else {   // BCT::D
        gfac = 2.0/grd.dx.back();
        gradM = (Mf.back() - M.back()) * gfac;
        for(size_t k=0; k<nsp; k++) {
            gradY = (yf.back()[k] - y[I.back()][k]) * gfac;
            flux.back()[k] = -rhof.back()*Df.back()[k] * (gradY + yf.back()[k]/Mf.back()*gradM);
        }
    }
    //--------------- enforce sum_i j_i = 0

    double jstar;                   // correction flux so sum(j)=0.
                                    // ji_corrected = ji - Yi*jstar; jstar=sum(ji).
    for(int i=0; i<=ngrd; i++) {
        jstar = 0.0;
        for(int k=0; k<nsp; k++)
            jstar += flux[i][k];
        for(int k=0; k<nsp; k++)
            flux[i][k] -= yf[i][k] * jstar;
    }

    //---------------

    return flux;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes the species diffusive transport rates at each cell on the physical grid.
///
/// Values are on the physical grid (no index array mapping here).
/// Rate computed at point `i` should be applied to cell `I[i]`.
///
/// @param grd  @input Grid object.
/// @param h    @input Enthalpy variable.
/// @param thrm @inout Thermo object.
/// @return 2D vector of species diffusive fluxes at cell faces (reused by enthalpy transport).
////////////////////////////////////////////////////////////////////////////////

vector<vector<double>> Variable_ygas::setRateTrn(const Grid &grd,
                                                 const Variable &h,
                                                 Thermo &thrm) {

    auto flux = getFluxes(grd, h, thrm);
    for(size_t i=0; i<grd.ngrd; i++) {
        thrm.gas->setMassFractions(y[grd.I[i]].data());
        thrm.gas->setState_HP(h.getData(grd.I[i]), thrm.P);
        for(size_t k=0; k<nsp; k++)
            rateTrn[i][k] = -(flux[i+1][k] - flux[i][k])/(thrm.gas->density()*grd.dx[i]);
    }
    return flux;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Advances species mass fractions by one Explicit Euler diffusive step of size `dt`.
///
/// @param grd @input Grid object.
/// @param dt  @input Timestep size (s).
////////////////////////////////////////////////////////////////////////////////

void Variable_ygas::advanceTrn(const Grid &grd, double dt) {

    for(size_t i=0; i<data.size(); i++)
        for(size_t k=0; k<nsp; k++)
            data[grd.I[i]][k] += dt * rateTrn[i][k];
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Advances chemical reactions in each grid cell over timestep `dt`.
///
/// @param grd  @input Grid object.
/// @param dt   @input Timestep size (s).
/// @param brxr @inout Batch reactor integrator object.
/// @param h    @input Enthalpy variable.
/// @param P    @input System pressure (Pa).
////////////////////////////////////////////////////////////////////////////////
void Variable_ygas::advanceRxn(const Grid &grd, double dt,
                               batchReactor &brxr, Variable &h, double P) {

    for(size_t i=0; i<data.size(); i++)
        brxr.react(h.getData(grd.I[i]), P, data[grd.I[i]], dt);
}
