#include <iostream>
#include <algorithm>                 // min_element
#include "Variable_scalar.h"
#include "BC.h"
#include "yaml-cpp/yaml.h"

using namespace std;

////////////////////////////////////////////////////////////////////////////////
// Constructor
// @param _name scalar name
// @param _ngrd size of data array

Variable_scalar::Variable_scalar(const std::string _name, const size_t _ngrd) :
    Variable(_name),
    data(vector<double>(_ngrd,0.0))
    {

    rateTrn = vector<double>(_ngrd, 0.0);

    YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");
    D = inputFile["case_data"]["scalar"]["D"].as<double>();
    char loType = inputFile["case_data"]["scalar"]["BC"]["loType"].as<char>(); // left boundary condition type (d, n, or p)
    char hiType = inputFile["case_data"]["scalar"]["BC"]["hiType"].as<char>(); // left boundary condition type (d, n, or p)
    bc.loType = loType=='D' ? BCT::D : (loType=='N' ? BCT::N : BCT::P);
    bc.hiType = hiType=='D' ? BCT::D : (hiType=='N' ? BCT::N : BCT::P);

    if(bc.loType == BCT::P || bc.hiType == BCT::P)
        bc.loType = bc.hiType = BCT::P;

    if(bc.loType != BCT::P) {
        bc.lo.resize(1);
        bc.hi.resize(1);
        bc.lo[0] = inputFile["case_data"]["scalar"]["BC"]["lo"].as<double>();     // left boundary condition
        bc.hi[0] = inputFile["case_data"]["scalar"]["BC"]["hi"].as<double>();     // right boundary condition
    }
    for(size_t i=0; i<data.size(); i++)
        data[i] = i < data.size()/2 ? 0.0 : 1.0;
}

////////////////////////////////////////////////////////////////////////////////
///
/// minimum transport-based timestep size (explicit euler stability)
/// @param grd Grid object

double Variable_scalar::get_dtmin(const Grid &grd) { 
    auto min_iter= min_element(grd.dx.begin(), grd.dx.end());
    return 0.5 * (*min_iter) * (*min_iter) / D; 
}

////////////////////////////////////////////////////////////////////////////////
// Get fluxes on cell faces, ordered on physical grid (no index array mapping here)
//
// 0   1   2   3   4
// | * | * | * | * |
//   0   1   2   3 

vector<double> Variable_scalar::getFluxes(const Grid &grd) {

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
// Set dmixf/dt at each cell on the physical ordered grid
// Values are on physical grid (no index array mapping here)
// Rate computed at point i should be applied to cell I[i]
// 0   1   2   3   4        // (little pictures help follow the code :-)
// | * | * | * | * |
//   0   1   2   3 

void Variable_scalar::setRateTrn(const Grid &grd) {

    vector<double> flux = getFluxes(grd);
    for(size_t i=0; i<grd.ngrd; i++)
        rateTrn[i] = -(flux[i+1] - flux[i])/grd.dx[i];
}

////////////////////////////////////////////////////////////////////////////////
// Advance one Explicit Euler step of size dt
// @param dt timestep size

void Variable_scalar::advance(const Grid &grd, double dt) {
    for(size_t i=0; i<data.size(); i++)
        data[grd.I[i]] += dt *  rateTrn[i];
}
