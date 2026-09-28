#include "Variable_scalar.h"
#include "Variable.h"

using namespace std;

////////////////////////////////////////////////////////////////////////////////
// Get fluxes on cell faces, ordered on physical grid (no index array mapping here)
//
// 0   1   2   3   4
// | * | * | * | * |
//   0   1   2   3 

vector<double> Variable_scalar::getFluxes(const Grid &grd) {

    vector<double> flux_mixf(grd.ngrd);
    
    //----------- left (lo) boundary flux

    if(bc.loType == 'd')
        flux_mixf[0] = -D*(data[grd.I[0]] - bc.lo)/(0.5*grd.dx);
    else if(bc.loType == 'n')
        flux_mixf[0] = bc.lo;
    else {
        cerr << "\n\nERROR: loType unknown\n" << endl;
        exit(0);
    }

    //----------- interior fluxes

    for(size_t i=1; i<grd.ngrd; i++)
        flux_mixf[i] = -D*(mixf[grd.I[i]]-mixf[grd.I[i-1]])/grd.dx;

    //----------- right (hi) boundary flux

    if(bc_hiType == 'd')
        flux_mixf[ngrd] = -D*(bc.hi - mixf[grd.I[grd.ngrd-1]])/(0.5*grd.dx);
    else if(bc.hiType == 'n')
        flux_mixf[grd.ngrd] = bc.hi;
    else {
        cerr << "\n\nERROR: hiType unknown\n" << endl;
        exit(0);
    }

    //-----------

    return flux_mixf;
}

////////////////////////////////////////////////////////////////////////////////
// Set dmixf/dt at each cell on the physical ordered grid
// Values are on physical grid (no index array mapping here)
// Rate computed at point i should be applied to cell I[i]
// 0   1   2   3   4        // (little pictures help follow the code :-)
// | * | * | * | * |
//   0   1   2   3 

void Variable_scalar::setRateTrn(const Grid &grd) {

    vector<double> flux_mixf = getFluxes();
    for(size_t i=0; i<grd.ngrd; i++)
        rateTrn[i] = -(flux_mixf[i+1] - flux_mixf[i])/grd.dx;
}

