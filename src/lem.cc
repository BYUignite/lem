
#include "lem.h"
#include <iostream>
#include <cmath>

#include "cell_scalar.h"

using namespace std;

////////////////////////////////////////////////////////////////////////////////
// Constructor
// @param _Ldomain    domain size (m)
// @param _Li         integral length, largest eddy size (m)
// @param _k          turbulent kinetic energy (m2/s2)
// @param _nu         kinematic viscosity (m2/s)
// @param _trun       run time (s)
// @param _N_eta      model parameter (-)
// @param _C_lambda   model parameter (-)

LEM::LEM(double _Ldomain, double _Li, double _k, double _nu, 
         double _trun, double _N_eta, double _C_lambda) : 
    Ldomain(_Ldomain),
    Li(_Li),
    trun(_trun),
    rand01(uniform_real_distribution<double>(0.0, 1.0)) {

    //-----------

    double up = sqrt(2.0/3.0*_k);
    double Re = up*Li/_nu;
    eta = _N_eta * Li / pow(Re, 3.0/4.0);

    ngrd = ceil(Ldomain / (eta/6));
    dx = Ldomain / ngrd;             // nominally eta/6, slightly less, to within 1/ngrd depending on truncation

    cout << endl << "ngrd = " << ngrd;

    //----------- set grid

    xgrid.resize(ngrd);
    xgrid[0] = 0.5*dx;
    for(size_t i=1; i<ngrd; i++)
        xgrid[i] = xgrid[i-1] + dx;

    //----------- set cells

    cell::dx = dx;               // set static member
    cell::ncells = ngrd;         // set static member

    cells = vector<shared_ptr<cell>>(ngrd);

    if(ngrd < 6) {
        cout << endl << "Error: LEM::LEM ngrd must be >= 6" << endl;
        exit(0);
    }

    for(size_t i=0; i<ngrd; i++) {
        //cells[i] = make_shared<cell_scalar>(cell_scalar(i));
        if(i<ngrd/2)
            cells[i] = make_shared<cell_scalar>(cell_scalar(i, 0.0));
        else
            cells[i] = make_shared<cell_scalar>(cell_scalar(i, 1.0));
    }

    cells[0]->setSizes();               // set sizes of static members

    //----------- set cell connectivity

    cells[0]->lo = nullptr;
    cells[0]->hi = cells[1];
    for(size_t i=1; i<ngrd-1; i++) {
        cells[i]->lo = cells[i-1];
        cells[i]->hi = cells[i+1];
    }    
    cells[ngrd-1]->lo = cells[ngrd-2];
    cells[ngrd-1]->hi = nullptr;

    //----------- set random generator

    int seed = -33;
    random_device rd;
    MT = seed<0 ? mt19937(rd()) : mt19937(seed);

    //----------- set eddyRate

    eddyRate = 54.0/5.0*_nu*Re / 
               (_C_lambda*Li*Li*Li) * 
               (pow(Li/eta, 5.0/3.0)-1.0) / 
               (1.0-pow(eta/Li,4.0/3.0)) *
               Ldomain;

}

////////////////////////////////////////////////////////////////////////////////
// Triplet map the vector of cells
// @param istart is the starting cell index of the eddy
// @param ntm is the number of cells in the eddy (should be a multiple of three)
//
// 0   1 | 2  3 | 4   5    initial cells
// 0   3 | 1  4 | 2   5    rearranged, but center is not reversed yet
// 0   3 | 4  1 | 2   5    reverse the center cell
// 
// 0   1   2 | 3   4   5 | 6   7   8
// 0   3   6 | 1   4   7 | 2   5   8
// 0   3   6 | 7   4   1 | 2   5   8
// 
// 0   1   2   3 | 4   5   6   7  | 8  9  10  11
// 0   3   6   9 | 1   4   7   10 | 2  5   8  11
// 0   3   6   9 | 10  7   4    1 | 2  5   8  11

void LEM::tripletMap(size_t istart, size_t ntm) {

    if(ntm %3 != 0) {
        cout << endl << "Error: LEM::tripletMap ntm must be a multiple of 3" << endl;
        exit(0);
    }

    size_t j=0;
    vector<shared_ptr<cell>> bkp(ntm);

    for(size_t i=0;  i<ntm; i+=3, j++)
        bkp[j] = cells[i+istart];
    for(int i=ntm-2; i>0;   i-=3, j++)
        bkp[j] = cells[i+istart];
    for(size_t i=2;  i<ntm; i+=3, j++)
        bkp[j] = cells[i+istart];

    copy(bkp.begin(), bkp.end(), cells.begin()+istart);

    //----------- update cell connectivity

    cells[istart]->lo = istart==0 ? nullptr : cells[istart-1];
    cells[istart]->hi = cells[istart+1];
    for(size_t i=istart+1; i<istart+ntm-1; i++) {
        cells[i]->lo = cells[i-1];
        cells[i]->hi = cells[i+1];
        cells[i]->ime = i;
    }
    cells[istart+ntm-1]->lo = cells[istart+ntm-2];
    cells[istart+ntm-1]->hi = istart+ntm-1==ngrd-1 ? nullptr : cells[istart+ntm];
}

////////////////////////////////////////////////////////////////////////////////
// Sample an eddy position (cell index) and size (in cells)
// The eddy size will be a multiple of 3, and >= 6.
// @return a tuple of the starting index, and number of cells in the eddy.

tuple<size_t, size_t> LEM::sampleEddyLocationSize() {

    //------------- eddy size

    static double m53 = -5.0/3.0;
    static double m35 = -3.0/5.0;
    static double coef = 5.0/3.0/(pow(eta,m53) - pow(Li,m53));
    static double eta_m53 = pow(eta,-5.0/3.0);

    size_t ncellsInEddy = 0;
    while(ncellsInEddy < 6) {
        double r = rand01(MT);
        double l = pow(eta_m53 + m53*r/coef, m35);   // sampled eddy size

        //-------- convert l to number of cells as multiple of 3

        ncellsInEddy = round(l/dx);
        size_t slop = ncellsInEddy % 3;
        if(slop == 1)                   // round down
            ncellsInEddy--;
        else if (slop == 2)             // round up
            ncellsInEddy++;
        if(ncellsInEddy > ngrd)
            ncellsInEddy-=3;
    }

    //------------- eddy position

    uniform_int_distribution<> randi(0, ngrd-ncellsInEddy);
    size_t eddyLeftCell = randi(MT);

    return {eddyLeftCell, ncellsInEddy};
}

////////////////////////////////////////////////////////////////////////////////
// Sample time of next eddy event
// @return time of next eddy event

double LEM::sampleEddyTime() {

    double r = rand01(MT);
    return time + -log(r)/eddyRate;
}

////////////////////////////////////////////////////////////////////////////////

