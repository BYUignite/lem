#include "cell_scalar.h"

using namespace std;

////////////////////////////////////////////////////////////////////////////////

void cell_scalar::setSizes(){ 
    rates.resize(ncells); 
    flux_mixf.resize(ncells+1);
}

////////////////////////////////////////////////////////////////////////////////
// set flux on the left (lo) face of the cell

void cell_scalar::setFlux() {

    if(ime == 0)
        flux_mixf[ime] = D*(mixf - mixf_bclo)/(0.5*dx);
    else
        flux_mixf[ime] = D*(mixf - lo->mixf)/dx;

    //------------- do last flux

    if(ime == ncells-1)
        flux_mixf.back() = D*(mixf_bchi - mixf)/(0.5*dx);

}

////////////////////////////////////////////////////////////////////////////////

void cell_scalar::setRates() {

}
