#include "data_combustion.h"
#include "yaml-cpp/yaml.h"
#include "cantera/base/Solution.h"

#include <iostream>
#include <iomanip>
#include <fstream>
#include <string>
#include <sstream>

using namespace std;

////////////////////////////////////////////////////////////////////////////////

data_combustion::data_combustion(const size_t _ngrd, const double _Ldomain) : 
    data(_ngrd) {

    //-------- 

    YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");

    //-------- setup cantera, nsp, dx

    string mechanism = inputFile["case_data"]["mechanism"].as<string>();

    auto csol = Cantera::newSolution("../input/"+mechanism);
    gas  = csol->thermo();
    trn  = csol->transport();
    kin  = csol->kinetics();

    nsp = gas->nSpecies();

    dx = vector<double>(ngrd, _Ldomain/ngrd);

    //-------- 

    P = inputFile["case_data"]["P"].as<double>();

    T.resize(ngrd, 300.0);
    dTdt_trn.resize(ngrd, 0.0);
    y = vector<vector<double>>(ngrd, vector<double>(nsp, 0.0));
    dYspdt_trn = vector<vector<double>>(ngrd, vector<double>(nsp, 0.0));

    y_bclo_type = inputFile["case_data"]["y_bclo_type"].as<char>();
    T_bclo_type = inputFile["case_data"]["T_bclo_type"].as<char>();
    if(T_bclo_type=='n') T_bchi = inputFile["case_data"]["T_bclo"].as<double>();

    y_bchi_type = inputFile["case_data"]["y_bchi_type"].as<char>();
    T_bchi_type = inputFile["case_data"]["T_bchi_type"].as<char>();
    if(T_bchi_type=='n') T_bchi = inputFile["case_data"]["T_bchi"].as<double>();

    T0 = inputFile["case_data"]["T0"].as<double>();
    if(T_bclo_type=='d') T_bclo = T0;
    y0 = vector<double>(nsp, 0.0);
    YAML::Node yy = inputFile["case_data"]["y0"];
    for(auto it=yy.begin(); it!=yy.end(); it++)
        y0[gas->speciesIndex(it->first.as<string>())] = it->second.as<double>();

    T1 = inputFile["case_data"]["T1"].as<double>();
    if(T_bchi_type=='d') T_bchi = T1;
    y1 = vector<double>(nsp, 0.0);
    yy = inputFile["case_data"]["y1"];
    for(auto it=yy.begin(); it!=yy.end(); it++)
        y1[gas->speciesIndex(it->first.as<string>())] = it->second.as<double>();

    //-------- set streams

    gas->setState_TPY(T0, P, &y0[0]);
    double h0 = gas->enthalpy_mass();

    gas->setState_TPY(T1, P, &y1[0]);
    double h1 = gas->enthalpy_mass();

    strm = streams(gas, P, h0, h1, y0, y1);

    //-------- set initial condition

    double f_fuel = inputFile["case_data"]["initial_condition"]["f_fuel"].as<double>();
    double tran   = inputFile["case_data"]["initial_condition"]["tran"].as<double>();
    double r_f = f_fuel*_Ldomain/2;
    tran *= _Ldomain;

    double mixf, heq, Teq;
    vector<double> yeq(nsp);
    for(int i=0; i<ngrd; i++){
        double x = dx[0]*(i+0.5) - _Ldomain/2;
        mixf = 0.5*(1.0+tanh(2.0/tran*(x+r_f))) *
               0.5*(1.0+tanh(2.0/tran*(r_f-x)));

        strm.getEquilibrium_HP(mixf, yeq, heq, Teq);
        T[i] = Teq;
        y[i] = yeq;
    }
} 

////////////////////////////////////////////////////////////////////////////////
// Get fluxes on cell faces, ordered on physical grid (no index array mapping here)
//
// 0   1   2   3   4
// | * | * | * | * |
//   0   1   2   3 

tuple<vector<double>, vector<vector<double>>> data_combustion::getFluxes() {

    vector<vector<double>> jflx(ngrd+1, vector<double>(nsp,0.0));    // species fluxes [igrid][kspecies]
    double jstar;                    // correction flux so that all fluxes sum to zero. This is equal to using a correction velocity
                                     // j_i_corrected = j_i - Yi*jstar; jstar = sum(j_i).
    vector<double> qflx(ngrd+1,0.0); // heat flux

    ////////////// left boundary

    if(y_bclo_type=='n')
        jflx[0] = vector<double>(nsp, 0.0);
    else if(y_bclo_type=='d') {
        gas->setState_TPY(T0, P, &y0[0]);
        double rholo = gas->density();
        double tcondlo = trn->thermalConductivity();
        vector<double> Dlo(nsp);
        vector<double> hlo(nsp);
        trn->getMixDiffCoeffs(&Dlo[0]);
        gas->getEnthalpy_RT(&hlo[0]);
        double Mlo = gas->meanMolecularWeight();
        gas->setState_TPY(T[0], P, &y[0][0]);
        double Mgrid0 = gas->meanMolecularWeight();
        jstar = 0.0;
        for(size_t k=0; k<nsp; k++) {
            jflx[0][k] = -rholo*Dlo[k]*( (y[0][k]-y0[k])/(0.5*dx[0]) + 
                                         y0[k]/Mlo*(Mgrid0-Mlo)/(0.5*dx[0]) );
            jstar += jflx[0][k];
            hlo[k] *= T0*Cantera::GasConstant/gas->molecularWeight(k); // J/kg species k
        }
        for(size_t k=0; k<nsp; k++) {
            jflx[0][k] -= y0[k]*jstar;
            qflx[0]    += jflx[0][k]*hlo[k];
        }
        qflx[0] += -tcondlo*(T[0]-T0)/(0.5*dx[0]);
    }
    else {
        cerr << "\n\nERROR: y_bclo_type unknown\n" << endl;
        exit(0);
    }

    ////////////// interior points

    //------------ set mean molecular weight at cell centers

    vector<double> M(ngrd);             // interior cell values
    for(size_t i=0; i<nsp; i++){        // set M at grid centers
        gas->setState_TPY(T[i], P, &y[i][0]);
        M[i] = gas->meanMolecularWeight();
    }

    //------------ set density, mean molecular weight, and diffusivities at faces

    vector<double> rhof(ngrd);          // interior face densities (ngrd-1 needed but use ngrd for better indexing)
    vector<double> tcondf(ngrd);        // interior face thermal conductivity
    vector<double> Mf(ngrd);            // interior face mean MW
    vector<vector<double>> Df(ngrd, vector<double>(nsp));  // interior face diffusivities m2/s
    vector<vector<double>> yf(ngrd, vector<double>(nsp));  // interior face species mass fractions
    vector<vector<double>> hf(ngrd, vector<double>(nsp));  // interior face species enthalpies J/kg

    double Tf;                          // face temperture by interpolation
    double w;                           // interpolation weight; phif[i] = phi[i-1]*w + phi[i]*(1-w)
    for(size_t i=1; i<ngrd; i++) {      // for ngrd=4; fill faces 1, 2, 3 (ignore 0)
        w = dx[i]/(dx[i-1]+dx[i]);
        Tf = T[i-1]*w + T[i]*(1-w);
        for(size_t k=0; k<nsp; k++) 
            yf[i][k] = y[i-1][k]*w + y[i][k]*(1-w);
        gas->setState_TPY(Tf, P, &yf[0][0]);
        rhof[i] = gas->density();
        Mf[i] = gas->meanMolecularWeight();
        tcondf[i] = trn->thermalConductivity();
        trn->getMixDiffCoeffs(&Df[i][0]);
        gas->getEnthalpy_RT(&hf[i][0]);
        for(size_t k=0; k<nsp; k++) 
            hf[i][k] *= Tf*Cantera::GasConstant/gas->molecularWeight(k);
    }
    //------------ fill interior fluxes

    for(size_t i=1; i<ngrd; i++) {
        jstar = 0.0;
        for(size_t k=0; k<nsp; k++) {
            jflx[i][k] = -rhof[i]*Df[i][k]*( (y[i][k]-y[i-1][k])/(0.5*(dx[i-1]+dx[i])) + 
                                    yf[i][k]/Mf[i]*(M[i]-M[i-1])/(0.5*(dx[i-1]+dx[i])) );
            jstar += jflx[i][k];
        }
        for(size_t k=0; k<nsp; k++) {
            jflx[i][k] -= y[i][k]*jstar;
            qflx[i]    += jflx[i][k]*hf[i][k];
        }
        qflx[i] += -tcondf[i]*(T[i]-T[i-1])/(0.5*(dx[i-1]+dx[i]));
    }

    ////////////// right boundary

    if(y_bchi_type=='n')
        jflx[0] = vector<double>(nsp, 0.0);
    else if(y_bchi_type=='d') {
        gas->setState_TPY(T1, P, &y1[0]);
        double rhohi = gas->density();
        double tcondhi = trn->thermalConductivity();
        vector<double> Dhi(nsp);
        vector<double> hhi(nsp);
        trn->getMixDiffCoeffs(&Dhi[0]);
        gas->getEnthalpy_RT(&hhi[0]);
        double Mhi = gas->meanMolecularWeight();
        gas->setState_TPY(T[ngrd-1], P, &y[ngrd-1][0]);
        double MgridEnd = gas->meanMolecularWeight();
        jstar = 0.0;
        for(size_t k=0; k<nsp-1; k++) {
            jflx[ngrd-1][k] = -rhohi*Dhi[k]*( (y1[k]-y[ngrd-1][k])/(0.5*dx[ngrd-1]) + 
                                          y1[k]/Mhi*(Mhi-MgridEnd)/(0.5*dx[ngrd-1]) );
            jstar += jflx[ngrd-1][k];
            hhi[k] *= T1*Cantera::GasConstant/gas->molecularWeight(k);
        }
        for(size_t k=0; k<nsp; k++) {
            jflx[ngrd-1][k] -= y1[k]*jstar;
            qflx[ngrd-1]    += jflx[ngrd-1][k]*hhi[k];
        }
        qflx[ngrd-1] += -tcondhi*(T1 - T[ngrd-1])/(0.5*dx[ngrd-1]);
    }
    else {
        cerr << "\n\nERROR: y_bchi_type unknown\n" << endl;
        exit(0);
    }

    return {qflx, jflx};
}

////////////////////////////////////////////////////////////////////////////////
// Set dmixf/dt at each cell on the physical ordered grid
// Values are on physical grid (no index array mapping here)
// Rate computed at point i should be applied to cell I[i]
// 0   1   2   3   4        // (little pictures help follow the code :-)
// | * | * | * | * |
//   0   1   2   3 

void data_combustion::setRates_trn() {

}
////////////////////////////////////////////////////////////////////////////////

double data_combustion::get_dtmin() {
    return 0.0;
}
////////////////////////////////////////////////////////////////////////////////

void data_combustion::writeDataFile(const std::string dataDir, const double time, const string prefix) {

    static size_t nfiles = 0;
    stringstream ss; ss << setfill('0') << setw(4) << nfiles++;
    string fname = dataDir + prefix + "_" + ss.str() + ".dat";

    ofstream ofile(fname.c_str());
    if(!ofile) {
        cerr << "\n\nERROR OPENING FILE " << fname << endl << endl;
        exit(0);
    }
    //----------------- output header

    ofile << "# time (s)  = " << time << endl;
    ofile << "# Pressure (Pa)  = " << P << endl;
    ofile << "#";
    int j=1;
    ofile << setw(15) << "00" << j++ << "_x";
    ofile << setw(13) << "00" << j++ << "_mixf";
    ofile << setw(13) << "00" << j++ << "_T";
    ofile << setw(13) << "00" << j++ << "_rho";
    for(size_t k=0; k<nsp; k++) {
        stringstream ss; ss << setfill('0') << setw(3) << j++ << "_" << gas->speciesName(k);
        ofile << setw(19) << ss.str();
    }
    //----------------- output data

    ofile << scientific;
    ofile << setprecision(10);

    double x = 0.5*dx[0];
    for(size_t i=0; i<ngrd; i++){
        gas->setState_TPY(T0, P, &y[i][0]);
        ofile << endl << setw(19) << x 
                      << setw(19) << strm.getMixtureFraction(&y[i][0])
                      << setw(19) << T[i]
                      << setw(19) << gas->density();
        for(size_t k=0; k<nsp; k++)
            ofile << setw(19) << y[i][k];
        x += dx[0];   // assuming uniform dx grid!
    }

    //-----------------

    ofile.close();

}
