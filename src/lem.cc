
#include <iostream>
#include <cmath>
#include <algorithm>
#include "lem.h"
#include "data_scalar.h"
#ifdef REACTIONS
    #include "data_combustion.h"
#endif

using namespace std;

////////////////////////////////////////////////////////////////////////////////
// Constructor
// @param _Ldomain    domain size (m)
// @param _Li         integral length, largest eddy size (m)
// @param _k          turbulent kinetic energy (m2/s2)
// @param _nu         kinematic viscosity (m2/s)
// @param _N_eta      model parameter (-)
// @param _C_lambda   model parameter (-)
// @param _dtFactor   multiplies stable step size for diffusion
// @param _dataDir    directory for output files

LEM::LEM(const double _Ldomain, const double _Li, const double _k, const double _nu, 
         const double _N_eta, const double _C_lambda, const double _dtFactor, 
         const string _dataDir, const string _caseType) : 
    Ldomain(_Ldomain),
    Li(_Li),
    dtFactor(_dtFactor),
    dataDir(_dataDir),
    time(0.0),
    caseType(_caseType),
    rand01(uniform_real_distribution<double>(0.0, 1.0)) {

    //-----------

    double up = sqrt(2.0/3.0*_k);
    double Re = up*Li/_nu;
    eta = _N_eta * Li / pow(Re, 3.0/4.0);

    ngrd = ceil(Ldomain / (eta/6));
    if(ngrd < 6) {
        cout << "\n\nERROR: LEM::LEM ngrd must be >= 6\n" << endl;
        exit(0);
    }
    dx = Ldomain / ngrd;             // nominally eta/6, slightly less +- 1/ngrd truncation

    //----------- set grid

    xgrid.resize(ngrd);
    xgrid[0] = 0.5*dx;
    for(size_t i=1; i<ngrd; i++)
        xgrid[i] = xgrid[i-1] + dx;

    //----------- set ldata

    if(caseType == "scalar")
        ldata = make_shared<data_scalar>(ngrd, Ldomain);
#ifdef REACTIONS
    else if(caseType == "combustion")
        ldata = make_shared<data_combustion>(ngrd, Ldomain);
#endif
    else {
        cout << "\n\nERROR: unknown caseType: " << caseType << endl << endl;
        exit(0);
    }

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

void LEM::tripletMap(const size_t istart, const size_t nEddy) {

    if(nEddy %3 != 0) {
        cout << endl << "Error: LEM::tripletMap nEddy must be a multiple of 3" << endl;
        exit(0);
    }

    size_t j=0;
    vector<size_t> bkp(nEddy);

    for(size_t i=0;  i<nEddy; i+=3, j++)
        bkp[j] = ldata->I[i+istart];
    for(int i=nEddy-2; i>0;   i-=3, j++)       // int not size_t!
        bkp[j] = ldata->I[i+istart];
    for(size_t i=2;  i<nEddy; i+=3, j++)
        bkp[j] = ldata->I[i+istart];

    copy(bkp.begin(), bkp.end(), ldata->I.begin()+istart);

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

    size_t nEddy = 0;
    while(nEddy < 6) {
        double r = rand01(MT);
        double l = pow(eta_m53 + m53*r/coef, m35);   // sampled eddy size

        //-------- convert l to number of cells as multiple of 3

        nEddy = round(l/dx);
        size_t slop = nEddy % 3;
        if(slop == 1)                   // round down
            nEddy--;
        else if (slop == 2)             // round up
            nEddy++;
        if(nEddy > ngrd)
            nEddy-=3;
    }

    //------------- eddy position

    uniform_int_distribution<> randi(0, ngrd-nEddy);
    size_t eddyLeftCell = randi(MT);

    return {eddyLeftCell, nEddy};
}

////////////////////////////////////////////////////////////////////////////////
// Sample time of next eddy event
// @return time of next eddy event

double LEM::sampleEddyTime() {
    return time + -log(rand01(MT))/eddyRate;
}

////////////////////////////////////////////////////////////////////////////////
// Solve LEM system
// @param tRun run time to solve for
// @param dtWrite time between output files (passed through to advanceTransportEquations)

void LEM::solve(const double tRun, const double dtWrite) {

    ldata->writeDataFile(dataDir, time);

    static unsigned long neddies = 0;

    double tnextEE = sampleEddyTime();

    while(tnextEE <= tRun) {

        advanceTransportEquations(tnextEE, dtWrite);
        auto [iStartEddy, nEddy] = sampleEddyLocationSize();
        //doldb tripletMap(iStartEddy, nEddy);
        neddies++;

        tnextEE = sampleEddyTime();
    }

    if(tnextEE > tRun)
        advanceTransportEquations(tRun, dtWrite);
}

////////////////////////////////////////////////////////////////////////////////
// Solve ODE system of the form dphi/dt = -div(flux) + S
// @param tAdvanceTo: advance from current time (time) to tAdvanceTo; at end time = tAdvanceTo
// @param dtWrite time between output files

void LEM::advanceTransportEquations(const double tAdvanceTo, const double dtWrite) {

    double dtStepNominal = ldata->get_dtmin() * dtFactor; 
    double dtStep;

    static double tNextWrite = dtWrite;
    bool doWrite = false;

    if(ldata->squishyGrid) ldata->setRhoDx();

    while (time < tAdvanceTo) {

        dtStep = dtStepNominal;

        if(time+dtStep > tAdvanceTo) dtStep = tAdvanceTo - time;
        if(time+dtStep > tNextWrite) {
            dtStep = tNextWrite-time;
            tNextWrite += dtWrite;
            doWrite = true;
        }

        ldata->advance_trn(dtStep);
        //doldb ldata->advance_src(dtStep);

        time += dtStep;

        if(doWrite) {
            if(ldata->squishyGrid) {
                ldata->interpolateBackToUniformGrid(xgrid);
                ldata->setRhoDx();
            }
            ldata->writeDataFile(dataDir, time);
            doWrite = false;
        }
    }
    if(ldata->squishyGrid) ldata->interpolateBackToUniformGrid(xgrid);
}
