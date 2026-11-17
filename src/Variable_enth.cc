#include <filesystem>
#include <iostream>
#include <iterator>
#include <numeric>                   // inner_product
#include "Variable_enth.h"
#include "BC.h"
#include "yaml-cpp/yaml.h"

using namespace std;
using namespace Cantera;

////////////////////////////////////////////////////////////////////////////////
/// @brief Constructor for Variable_enth.
///
/// @param _name @input Variable name.
/// @param _ngrd @input Number of grid cells.
/// @param thrm  @input Thermo object reference.
////////////////////////////////////////////////////////////////////////////////

Variable_enth::Variable_enth(const std::string _name, const size_t _ngrd,
                             const Thermo &thrm) :
    Variable(_name),
    h(data)
    {

    data = vector<double>(_ngrd, 0.0);
    rateTrn = vector<double>(_ngrd, 0.0);
    vt = VT::enth;

    //----------- boundary conditions

    YAML::Node ifile = YAML::LoadFile("../input/input.yaml");

    char loType = ifile["Vars"]["enth"]["BC"]["loType"].as<char>(); // left boundary condition type (d, n, or p)
    char hiType = ifile["Vars"]["enth"]["BC"]["hiType"].as<char>(); // left boundary condition type (d, n, or p)
    bc.loType = loType=='D' ? BCT::D : (loType=='N' ? BCT::N : BCT::P);
    bc.hiType = hiType=='D' ? BCT::D : (hiType=='N' ? BCT::N : BCT::P);

    if(bc.loType == BCT::P || bc.hiType == BCT::P)
        bc.loType = bc.hiType = BCT::P;

    if(bc.loType == BCT::D)
        bc.lo = vector<double>(1, ifile["Vars"]["enth"]["BC"]["lo"].as<string>() == "h0" ? thrm.h0 : thrm.h1);
    else if(bc.loType == BCT::N)
        bc.lo = vector<double>(1, ifile["Vars"]["enth"]["BC"]["lo"].as<double>());

    if(bc.hiType == BCT::D)
        bc.hi = vector<double>(1, ifile["Vars"]["enth"]["BC"]["hi"].as<string>() == "h0" ? thrm.h0 : thrm.h1);
    else if(bc.hiType == BCT::N)
        bc.hi = vector<double>(1,ifile["Vars"]["enth"]["BC"]["hi"].as<double>());

    //----------- 

    unityLe = ifile["unityLe"].as<bool>();        // redundant with the same call in Variable_ygas

    //----------- initialize data

    for(size_t i=0; i<data.size(); i++)
        data[i] = i < data.size()/2 ? thrm.h0 : thrm.h1;
}

//////////////////////////////////////////////////////////////////////////////////
/// @brief Computes enthalpy diffusive fluxes on cell faces assuming unity Lewis number.
///
/// @verbatim
/// 0   1   2   3   4
/// | * | * | * | * |
///   0   1   2   3 
/// @endverbatim
///
/// @param grd  @input Grid object.
/// @param y    @input Species mass fraction variable.
/// @param thrm @inout Thermo object.
/// @return Vector of enthalpy fluxes at cell faces.
////////////////////////////////////////////////////////////////////////////////

std::vector<double> Variable_enth::getFluxes_unityLe(const Grid &grd,
                                                     const Variable &y,
                                                     Thermo &thrm) {
    /////////////////

    vector<double>       flux(grd.ngrd+1);
    const vector<double> &h = data;
    const vector<size_t> &I = grd.I;

    auto gas = thrm.gas;
    auto trn = thrm.trn;

    size_t ngrd = grd.ngrd;

    ///////////////// cell center hsp, T, thermal conductivity

    vector<double> rhoD(ngrd);

    for(int i=0; i<ngrd; i++) {
        gas->setMassFractions_NoNorm(y.getDataPtr(I[i]));
        gas->setState_HP(h[I[i]], gas->pressure());
        rhoD[i] = trn->thermalConductivity()/gas->cp_mass();
    }

    ///////////////// interpolate to faces

    vector<double> rhoDf(ngrd+1);

    //--------------- interior

    double f;                                       // interpolation factor
    for(size_t i=1; i<ngrd; i++) {                  // interior faces
        f = grd.dx[i-1]/(grd.dx[i-1] + grd.dx[i]);  // interpolation factor
        rhoDf[i] = rhoD[i-1]*(1.0-f) + rhoD[i]*f;
    }

    //--------------- boundaries (lo)

    if(bc.loType == BCT::P) {
        f = grd.dx.back()/(grd.dx.back() + grd.dx[0]);  // interpolation factor
        rhoDf[0] = rhoD.back()*(1.0-f) + rhoD[0]*f;
    }
    else if(bc.loType == BCT::D) {
        gas->setMassFractions(y.bc.lo.data());
        gas->setState_HP(bc.lo[0], gas->pressure());
        rhoDf[0] = trn->thermalConductivity()/gas->cp_mass();
    }
    // BCT::N not needed

    //--------------- boundaries (hi)

    if(bc.hiType == BCT::P)
        rhoDf.back() = rhoDf[0];
    else if(bc.hiType == BCT::D) {
        gas->setMassFractions(y.bc.hi.data());
        gas->setState_HP(bc.hi[0], gas->pressure());
        rhoDf.back() = trn->thermalConductivity()/gas->cp_mass();
    }
    // BCT::N not needed

    ///////////////// fluxes

    //--------------- interior

    double gfac;
    double gradh;
    for(size_t i=1; i<ngrd; i++) {
        gfac = 2.0/(grd.dx[i-1]+grd.dx[i]);
        gradh = (h[I[i]] - h[I[i-1]]) * gfac;
        flux[i] = -rhoDf[i]*gradh;
    }

    //--------------- boundaries (lo)

    if(bc.loType == BCT::N)
        flux[0] = bc.lo[0];
    else if(bc.loType == BCT::P) {
        gfac = 2.0/(grd.dx[0]+grd.dx.back());
        gradh = (h[I[0]] - h[I.back()]) * gfac;
        flux[0] = -rhoDf[0]*gradh;
    }
    else {   // BCT::D
        gfac = 2.0/grd.dx[0];
        gradh = (h[I[0]] - bc.lo[0]) * gfac;
        flux[0] = -rhoDf[0]*gradh;
    }

    //--------------- boundaries (hi)

    if(bc.hiType == BCT::N)
        flux.back() = bc.hi[0];
    else if(bc.hiType == BCT::P)
        flux.back() = flux[0];
    else {   // BCT::D
        gfac = 2.0/grd.dx.back();
        gradh = (bc.hi[0] - h[I.back()]) * gfac;
        flux.back() = -rhoDf.back()*gradh;
    }
    ///////////////// 

    return flux;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes enthalpy diffusive fluxes on cell faces (general or unity Lewis number).
///
/// @verbatim
/// 0   1   2   3   4
/// | * | * | * | * |
///   0   1   2   3 
/// @endverbatim
///
/// @param grd  @input Grid object.
/// @param y    @input Species mass fraction variable.
/// @param jflx @input Species diffusive mass fluxes at cell faces.
/// @param thrm @inout Thermo object.
/// @return Vector of enthalpy fluxes at cell faces.
////////////////////////////////////////////////////////////////////////////////

std::vector<double> Variable_enth::getFluxes(const Grid &grd,
                                             const Variable &y,
                                             const vector<vector<double>> &jflx,
                                             Thermo &thrm) {
    /////////////////

    if(unityLe)
        return getFluxes_unityLe(grd, y, thrm);

    /////////////////

    vector<double>       flux(grd.ngrd+1);
    const vector<double> &h = data;
    const vector<size_t> &I = grd.I;

    auto gas = thrm.gas;
    auto trn = thrm.trn;

    size_t ngrd = grd.ngrd;
    size_t nsp  = thrm.gas->nSpecies();

    ///////////////// cell center hsp, T, thermal conductivity

    vector<vector<double>> hsp(ngrd, vector<double>(nsp));
    vector<double>         T(ngrd);
    vector<double>         tcnd(ngrd);

    for(int i=0; i<ngrd; i++) {
        gas->setMassFractions_NoNorm(y.getDataPtr(I[i]));
        gas->setState_HP(h[I[i]], gas->pressure());

        gas->getPartialMolarEnthalpies(hsp[i].data());         // J/kmol for each species
        T[i] = gas->temperature();
        tcnd[i] = trn->thermalConductivity();
    }

    ///////////////// interpolate to faces

    vector<vector<double>> hspf(ngrd+1, vector<double>(nsp));  // J/kg for reach species
    vector<double>         tcndf(ngrd+1);
    double                 Tflo, Tfhi;                         // boundary face temperatures (if needed)

    //--------------- interior

    double f;                                       // interpolation factor
    for(size_t i=1; i<ngrd; i++) {                  // interior faces
        f = grd.dx[i-1]/(grd.dx[i-1] + grd.dx[i]);  // interpolation factor
        tcndf[i] = tcnd[i-1]*(1.0-f) + tcnd[i]*f;
        for(size_t k=0; k<nsp; k++)
            hspf[i][k] = (hsp[i-1][k]*(1.0-f) + hsp[i][k]*f)/gas->molecularWeight(k);
    }

    //--------------- boundaries (lo)

    if(bc.loType == BCT::P) {
        f = grd.dx.back()/(grd.dx.back() + grd.dx[0]);  // interpolation factor
        tcndf[0] = tcnd.back()*(1.0-f) + tcnd[0]*f;
        for(size_t k=0; k<nsp; k++)
            hspf[0][k] = (hsp.back()[k]*(1.0-f) + hsp[0][k]*f)/gas->molecularWeight(k);
    }
    else if(bc.loType == BCT::D) {
        gas->setMassFractions(y.bc.lo.data());
        gas->setState_HP(bc.lo[0], gas->pressure());
        Tflo = gas->temperature();                      // should be redundant with thrm.T0
        tcndf[0] = trn->thermalConductivity();
        gas->getPartialMolarEnthalpies(hspf[0].data()); // J/kmol for each species
        for(size_t k=0; k<nsp; k++)
            hspf[0][k] /= gas->molecularWeight(k);
    }
    // BCT::N not needed

    //--------------- boundaries (hi)

    if(bc.hiType == BCT::P) {
        tcndf.back() = tcndf[0];
        hspf.back() = hspf[0];
    }
    else if(bc.hiType == BCT::D) {
        gas->setMassFractions(y.bc.hi.data());
        gas->setState_HP(bc.hi[0], gas->pressure());
        Tfhi = gas->temperature();                      // should be redundant with thrm.T0
        tcndf.back() = trn->thermalConductivity();
        gas->getPartialMolarEnthalpies(hspf.back().data()); // J/kmol for each species
        for(size_t k=0; k<nsp; k++)
            hspf.back()[k] /= gas->molecularWeight(k);
    }
    // BCT::N not needed

    ///////////////// fluxes

    //--------------- interior

    double gfac;
    double gradT;
    double hjsum;
    for(size_t i=1; i<ngrd; i++) {
        gfac = 2.0/(grd.dx[i-1]+grd.dx[i]);
        gradT = (T[i] - T[i-1]) * gfac;
        hjsum = inner_product(hspf[i].begin(), hspf[i].end(), jflx[i].begin(), 0.0); 
        flux[i] = -tcndf[i]*gradT + hjsum;
    }

    //--------------- boundaries (lo)

    if(bc.loType == BCT::N)
        flux[0] = bc.lo[0];
    else if(bc.loType == BCT::P) {
        gfac = 2.0/(grd.dx[0]+grd.dx.back());
        gradT = (T[0] - T.back()) * gfac;
        hjsum = inner_product(hspf[0].begin(), hspf[0].end(), jflx[0].begin(), 0.0); 
        flux[0] = -tcndf[0]*gradT + hjsum;
    }
    else {   // BCT::D
        gfac = 2.0/grd.dx[0];
        gradT = (T[0] - Tflo) * gfac;
        hjsum = inner_product(hspf[0].begin(), hspf[0].end(), jflx[0].begin(), 0.0); 
        flux[0] = -tcndf[0]*gradT + hjsum;
    }

    //--------------- boundaries (hi)

    if(bc.hiType == BCT::N)
        flux.back() = bc.hi[0];
    else if(bc.hiType == BCT::P)
        flux.back() = flux[0];
    else {   // BCT::D
        gfac = 2.0/grd.dx.back();
        gradT = (Tfhi - T.back()) * gfac;
        hjsum = inner_product(hspf.back().begin(), hspf.back().end(), jflx.back().begin(), 0.0); 
        flux.back() = -tcndf.back()*gradT + hjsum;
    }
    ///////////////// 

    return flux;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes the enthalpy diffusive transport rate at each cell on the physical grid.
///
/// Values are on the physical grid (no index array mapping here).
/// Rate computed at point `i` should be applied to cell `I[i]`.
///
/// @param grd  @input Grid object.
/// @param y    @input Species mass fraction variable.
/// @param jflx @input Species diffusive mass fluxes at cell faces.
/// @param thrm @inout Thermo object.
////////////////////////////////////////////////////////////////////////////////

void Variable_enth::setRateTrn(const Grid &grd,
                               const Variable &y,
                               const vector<vector<double>> &jflx,
                               Thermo &thrm) {

    auto flux = getFluxes(grd, y, jflx, thrm);
    for(size_t i=0; i<grd.ngrd; i++) {
        thrm.gas->setMassFractions(y.getDataPtr(grd.I[i]));
        thrm.gas->setState_HP(h[grd.I[i]], thrm.P);
        rateTrn[i] = -(flux[i+1] - flux[i])/(thrm.gas->density()*grd.dx[i]);
    }
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Advances the enthalpy field by one Explicit Euler step of size `dt`.
///
/// @param grd @input Grid object.
/// @param dt  @input Timestep size (s).
////////////////////////////////////////////////////////////////////////////////

void Variable_enth::advanceTrn(const Grid &grd, double dt) {
    for(size_t i=0; i<data.size(); i++)
        data[grd.I[i]] += dt * rateTrn[i];
}
