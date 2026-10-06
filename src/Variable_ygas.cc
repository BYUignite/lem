#include <iostream>
#include <algorithm>                 // min_element
#include "Variable_ygas.h"
#include "BC.h"

using namespace std;

////////////////////////////////////////////////////////////////////////////////
// Constructor
// @param _name variable name
// @param _ngrd size of data array

Variable_ygas::Variable_ygas(const string _name, const size_t _ngrd, const size_t _nvar,
                             const vector<string> &_spNames) :
    Variable(_name), 
    nsp(_nvar),
    spNames(_spNames),
    datav(vector<vector<double>>(_ngrd, vector<double>(_nvar, 0.0))) 
    {

    datav = vector<vector<double>>(_ngrd, vector<double>(_nvar, 0.0));
    rateTrnv = vector<vector<double>>(_ngrd, vector<double>(_nvar, 0.0));

    //----------- boundary conditions

    YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");
    char loType = inputFile["case_data"]["ygas"]["BC"]["loType"].as<char>(); // left boundary condition type (d, n, or p)
    char hiType = inputFile["case_data"]["ygas"]["BC"]["hiType"].as<char>(); // left boundary condition type (d, n, or p)
    bc.loType = loType=='D' ? BCT::D : (loType=='N' ? BCT::N : BCT::P);
    bc.hiType = hiType=='D' ? BCT::D : (hiType=='N' ? BCT::N : BCT::P);

    if(bc.loType != BCT::P) {
        bc.lo = inputFile["case_data"]["ygas"]["BC"]["lo"].as<double>();     // left boundary condition
        bc.hi = inputFile["case_data"]["ygas"]["BC"]["hi"].as<double>();     // right boundary condition
    }

    //----------- initialize datav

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

vector<double> Variable_ygas::getFluxes(const Grid &grd) {

    double D = 1.0;

    vector<double> flux(grd.ngrd+1);
    
    //todo: //----------- left (lo) boundary flux

    //if(bc.loType == BCT::D)
    //    flux[0] = -D*(data[grd.I[0]] - bc.lo)/(0.5*grd.dx);
    //else if(bc.loType == BCT::P)
    //    flux[0] = -D*(data[grd.I[0]] - data[grd.I.back()])/grd.dx;
    //else if(bc.loType == BCT::N)
    //    flux[0] = bc.lo;
    //else {
    //    cerr << "\n\nERROR: loType unknown\n" << endl;
    //    exit(0);
    //}

    ////----------- interior fluxes

    //for(size_t i=1; i<grd.ngrd; i++)
    //    flux[i] = -D*(data[grd.I[i]]-data[grd.I[i-1]])/grd.dx;

    ////----------- right (hi) boundary flux

    //if(bc.hiType == BCT::D)
    //    flux[grd.ngrd] = -D*(bc.hi - data[grd.I[grd.ngrd-1]])/(0.5*grd.dx);
    //else if(bc.hiType == BCT::P)
    //    flux[grd.ngrd] = flux[0];
    //else if(bc.hiType == BCT::N)
    //    flux[grd.ngrd] = bc.hi;
    //else {
    //    cerr << "\n\nERROR: hiType unknown\n" << endl;
    //    exit(0);
    //}

    ////-----------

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

    vector<double> flux = getFluxes(grd);
    for(size_t i=0; i<grd.ngrd; i++)
        rateTrn[i] = -(flux[i+1] - flux[i])/grd.dx[i];
}

////////////////////////////////////////////////////////////////////////////////
// Advance one Explicit Euler step of size dt
// @param dt timestep size

void Variable_ygas::advance(const Grid &grd, double dt) {
    //todo for(size_t i=0; i<data.size(); i++)
    //        data[grd.I[i]] += dt *  rateTrn[i];
}
