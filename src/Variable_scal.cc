#include <iostream>
#include <algorithm>                 // min_element
#include "Variable_scal.h"
#include "BC.h"
#include "yaml-cpp/yaml.h"

using namespace std;

////////////////////////////////////////////////////////////////////////////////
/// @brief Constructor for Variable_scal.
///
/// @param _name @input Scalar variable name.
/// @param _ngrd @input Number of grid cells.
////////////////////////////////////////////////////////////////////////////////

Variable_scal::Variable_scal(const std::string _name, const size_t _ngrd) :
    Variable(_name),
    data(vector<double>(_ngrd,0.0))
    {

    vt = VT::scal;
    rateTrn = vector<double>(_ngrd, 0.0);

    YAML::Node ifile = YAML::LoadFile("../input/input.yaml")["Vars"];
    D = ifile["scal"]["D"].as<double>();
    char loType = ifile["scal"]["BC"]["loType"].as<char>(); // left boundary condition type (d, n, or p)
    char hiType = ifile["scal"]["BC"]["hiType"].as<char>(); // left boundary condition type (d, n, or p)
    bc.loType = loType=='D' ? BCT::D : (loType=='N' ? BCT::N : BCT::P);
    bc.hiType = hiType=='D' ? BCT::D : (hiType=='N' ? BCT::N : BCT::P);

    if(bc.loType == BCT::P || bc.hiType == BCT::P)
        bc.loType = bc.hiType = BCT::P;

    if(bc.loType != BCT::P) {
        bc.lo.resize(1);
        bc.hi.resize(1);
        bc.lo[0] = ifile["scal"]["BC"]["lo"].as<double>();     // left boundary condition
        bc.hi[0] = ifile["scal"]["BC"]["hi"].as<double>();     // right boundary condition
    }

    //--------------- initial profile

    for(size_t i=0; i<data.size(); i++)
        data[i] = i < data.size()/2 ? 0 : 1;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes diffusive fluxes on cell faces ordered on the physical grid.
///
/// @verbatim
/// 0   1   2   3   4
/// | * | * | * | * |
///   0   1   2   3 
/// @endverbatim
///
/// @param grd @input Grid object.
/// @return Vector of diffusive fluxes at cell faces.
////////////////////////////////////////////////////////////////////////////////

vector<double> Variable_scal::getFluxes(const Grid &grd) {

    vector<double> flux(grd.ngrd+1);
    
    //----------- left (lo) boundary flux

    if(bc.loType == BCT::D)
        flux[0] = -D*(data[grd.I[0]] - bc.lo[0])/(0.5*grd.dx[0]);
    else if(bc.loType == BCT::P)
        flux[0] = -D*(data[grd.I[0]] - data[grd.I.back()])/(0.5*(grd.dx[0]+grd.dx.back()));
    else if(bc.loType == BCT::N)
        flux[0] = bc.lo[0];
    else {
        cerr << "\n\nERROR: loType unknown\n" << endl;
        exit(0);
    }

    //----------- interior fluxes

    for(size_t i=1; i<grd.ngrd; i++)
        flux[i] = -D*(data[grd.I[i]]-data[grd.I[i-1]])/(0.5*(grd.dx[i]+grd.dx[i-1]));

    //----------- right (hi) boundary flux

    if(bc.hiType == BCT::D)
        flux[grd.ngrd] = -D*(bc.hi[0] - data[grd.I[grd.ngrd-1]])/(0.5*grd.dx.back());
    else if(bc.hiType == BCT::P)
        flux[grd.ngrd] = flux[0];
    else if(bc.hiType == BCT::N)
        flux[grd.ngrd] = bc.hi[0];
    else {
        cerr << "\n\nERROR: hiType unknown\n" << endl;
        exit(0);
    }

    //-----------

    return flux;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes the diffusive transport rate at each cell on the physical grid.
///
/// Values are ordered on the physical grid (no index array mapping here).
/// Rate computed at point `i` is applied to cell `I[i]`.
///
/// @param grd @input Grid object.
////////////////////////////////////////////////////////////////////////////////

void Variable_scal::setRateTrn(const Grid &grd) {

    vector<double> flux = getFluxes(grd);
    for(size_t i=0; i<grd.ngrd; i++)
        rateTrn[i] = -(flux[i+1] - flux[i])/grd.dx[i];
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Advances the scalar field by one Explicit Euler diffusive step of size `dt`.
///
/// @param grd @input Grid object.
/// @param dt  @input Timestep size (s).
////////////////////////////////////////////////////////////////////////////////

void Variable_scal::advanceTrn(const Grid &grd, double dt) {
    for(size_t i=0; i<data.size(); i++)
        data[grd.I[i]] += dt * rateTrn[i];
}
