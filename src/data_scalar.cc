#include "data_scalar.h"
#include "yaml-cpp/yaml.h"

#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>

using namespace std;

////////////////////////////////////////////////////////////////////////////////

data_scalar::data_scalar(const size_t _ngrd, const double _Ldomain) : 
    data(_ngrd),
    dx(_Ldomain/_ngrd),
    mixf(vector<double>(ngrd,0.0)),
    dmixfdt_trn(vector<double>(ngrd,0.0)) {

    nvars = 1;

    for(size_t i=0; i<ngrd; i++)
        mixf[i] = i < ngrd/2 ? 0.0 : 1.0;

    //-------- read input parameters

    YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");

    D = inputFile["case_data"]["D"].as<double>();  // diffusivity (m2/s)
    mixf_bclo = inputFile["case_data"]["mixf_bclo"].as<double>();  // left boundary condition
    mixf_bchi = inputFile["case_data"]["mixf_bchi"].as<double>();  // right boundary condition
    bclo_type = inputFile["case_data"]["bclo_type"].as<char>();    // left boundary condition type (d or n)
    bchi_type = inputFile["case_data"]["bchi_type"].as<char>();    // right boundary condition type (d or n)
} 

////////////////////////////////////////////////////////////////////////////////
// Get fluxes on cell faces, ordered on physical grid (no index array mapping here)
//
// 0   1   2   3   4
// | * | * | * | * |
//   0   1   2   3 

vector<double> data_scalar::getFluxes() {

    vector<double> flux_mixf(ngrd);
    
    //----------- left (lo) boundary flux

    if(bclo_type == 'd')
        flux_mixf[0] = -D*(mixf[I[0]] - mixf_bclo)/(0.5*dx);
    else if(bclo_type == 'n')
        flux_mixf[0] = mixf_bclo;
    else {
        cerr << "\n\nERROR: bclo_type unknown\n" << endl;
        exit(0);
    }

    //----------- interior fluxes

    for(size_t i=1; i<ngrd; i++)
        flux_mixf[i] = -D*(mixf[I[i]]-mixf[I[i-1]])/dx;

    //----------- right (hi) boundary flux

    if(bchi_type == 'd')
        flux_mixf[ngrd] = -D*(mixf_bchi - mixf[I[ngrd-1]])/(0.5*dx);
    else if(bchi_type == 'n')
        flux_mixf[ngrd] = mixf_bchi;
    else {
        cerr << "\n\nERROR: bchi_type unknown\n" << endl;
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

void data_scalar::setRates_trn() {

    vector<double> flux_mixf = getFluxes();
    for(size_t i=0; i<ngrd; i++)
        dmixfdt_trn[i] = -(flux_mixf[i+1] - flux_mixf[i])/dx;

}
////////////////////////////////////////////////////////////////////////////////

void data_scalar::advance_trn(double dt) {

    setRates_trn();

    for(size_t i=0; i<ngrd; i++)
        mixf[I[i]] += dt * dmixfdt_trn[i];
}

////////////////////////////////////////////////////////////////////////////////

void data_scalar::writeDataFile(const std::string dataDir, const double time, const string prefix) {

    static size_t nfiles = 0;
    stringstream ss; ss << setfill('0') << setw(4) << nfiles++;
    string fname = dataDir + prefix + "_" + ss.str() + ".dat";

    ofstream ofile(fname.c_str());
    if(!ofile) {
        cerr << "\n\nERROR OPENING FILE " << fname << endl << endl;
        exit(0);
    }
    //-----------------

    ofile << "# time (s)  = " << time << endl;
    ofile << "#";
    int j=1;
    ofile << setw(15) << "00" << j++ << "_x";
    ofile << setw(13) << "00" << j++ << "_mixf";

    //-----------------

    ofile << scientific;
    ofile << setprecision(10);

    double x = 0.0;
    if(bclo_type == 'd')
        ofile << endl << setw(19) << x << setw(19) << mixf_bclo;
    else if(bclo_type == 'n')
        ofile << endl << setw(19) << x << setw(19) << mixf[I[0]] - mixf_bclo*dx*0.5;

    x += 0.5*dx;
    for(size_t i=0; i<ngrd; i++){
        ofile << endl << setw(19) << x << setw(19) << mixf[I[i]];
        x += dx;
    }

    x -= 0.5*dx;
    if(bchi_type == 'd')
        ofile << endl << setw(19) << x << setw(19) << mixf_bchi;
    else if(bchi_type == 'n')
        ofile << endl << setw(19) << x << setw(19) << mixf[I[ngrd-1]] + mixf_bchi*dx*0.5;

    //-----------------

    ofile.close();
}
