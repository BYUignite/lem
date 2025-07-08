#include "data_scalar.h"
#include "yaml-cpp/yaml.h"

#include <iostream>

using namespace std;

////////////////////////////////////////////////////////////////////////////////

data_scalar::data_scalar(size_t _ngrd, double _dx) : 
    data(_ngrd, _dx),
    mixf(vector<double>(ngrd,0.0)),
    dmixfdt_Trn(vector<double>(ngrd,0.0)) {

    nvars = 1;
    vars.resize(nvars);
    rates_Trn.resize(nvars);
    vars[0] = &mixf;
    rates_Trn[0] = &dmixfdt_Trn;

    for(size_t i=0; i<ngrd; i++)
        mixf[i] = i < ngrd/2 ? 0.1 : 1.1;

    //-------- read input parameters

    YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");

    D = inputFile["case_data"]["D"].as<double>();  // diffusivity (m2/s)
    mixf_bclo = inputFile["case_data"]["mixf_bclo"].as<double>();  // left boundary condition
    mixf_bchi = inputFile["case_data"]["mixf_bchi"].as<double>();  // right boundary condition

    std::cout << std::endl << "AAAAAA: " << vars.size() << std::endl;
    std::cout << std::endl << "BBBBBB: " << vars[0]->at(0) << std::endl;
    //std::cout << std::endl << "BBBBBB: " << *(vars[0])[0] << std::endl;
} 

////////////////////////////////////////////////////////////////////////////////
// set flux cell faces
// 0   1   2   3   4
// | * | * | * | * |
//   0   1   2   3 

vector<double> data_scalar::getFlux() {

    vector<double> flux_mixf(ngrd);
    flux_mixf[0] = -D*(mixf[I[0]] - mixf_bclo)/(0.5*dx);
    for(size_t i=1; i<ngrd-1; i++)
        flux_mixf[i] = -D*(mixf[I[i]]-mixf[I[i-1]])/dx;
    flux_mixf[ngrd-1] = -D*(mixf_bchi - mixf[I[ngrd-1]])/(0.5*dx);
    return flux_mixf;

}

////////////////////////////////////////////////////////////////////////////////
// set dmixf/dt at each cell on the physical ordered grid
// rate computed at point i should be applied to cell I[i]
// 0   1   2   3   4
// | * | * | * | * |
//   0   1   2   3 

void data_scalar::setRatesTrn() {

    vector<double> flux_mixf = getFlux();
    for(size_t i=0; i<ngrd; i++)
        dmixfdt_Trn[i] = (flux_mixf[i+1] - flux_mixf[i])/dx;

}
