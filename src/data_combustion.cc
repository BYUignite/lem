#include "data_combustion.h"
#include "yaml-cpp/yaml.h"
#include "cantera/base/Solution.h"
#include "linearInterp.h"

#include <iostream>
#include <iomanip>
#include <fstream>
#include <string>
#include <sstream>
#include <limits>

using namespace std;

////////////////////////////////////////////////////////////////////////////////

int rhsf_cvode(sunrealtype t, N_Vector varsCV, N_Vector dvarsdtCV, void *user_data);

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

    nsp   = gas->nSpecies();
    nvars = nsp+1;                                 // y species mass fractions, T

    dx = vector<double>(ngrd, _Ldomain/ngrd);
    rhodx.resize(ngrd);

    //-------- 

    P = inputFile["case_data"]["P"].as<double>();

    T.resize(ngrd, 300.0);
    y = vector<vector<double>>(ngrd, vector<double>(nsp, 0.0));

    y_bclo_type = inputFile["case_data"]["y_bclo_type"].as<char>();
    T_bclo_type = inputFile["case_data"]["T_bclo_type"].as<char>();

    y_bchi_type = inputFile["case_data"]["y_bchi_type"].as<char>();
    T_bchi_type = inputFile["case_data"]["T_bchi_type"].as<char>();

    T0 = inputFile["case_data"]["T0"].as<double>();
    y0 = vector<double>(nsp, 0.0);
    YAML::Node yy = inputFile["case_data"]["y0"];
    for(auto it=yy.begin(); it!=yy.end(); it++)
        y0[gas->speciesIndex(it->first.as<string>())] = it->second.as<double>();

    T1 = inputFile["case_data"]["T1"].as<double>();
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

    //-------- initialize integrator_cvode

    double rtol = 1E-4;                        // 1E-4 --> error at 0.01%, cvode documentation recomends < 1E-3
    vector<double> atol(nvars, 1.0);           // noise level of the given variable
    for(int i=0; i<nvars; i++)
        atol[i] = 1E-12;

    vector<double> vars(nvars);                // initial vars for setup of integrator; is reset when advance
    for(size_t k=0; k<nsp; k++)
        vars[k] = y[0][k];
    vars[nvars-1] = T[0]/Tscale;

    integrator = make_shared<integrator_cvode>(rhsf_cvode, this, nvars, rtol, atol, vars);

    //-------- 

    squishyGrid = true;

} 

////////////////////////////////////////////////////////////////////////////////
//
// Get fluxes on cell faces, ordered on physical grid (no index array mapping here)
// Also returns the heat capacity profile
// @return tuple of heat flux, species flux, cp, hk (species enthalpies at each grid pt)
//
// 0   1   2   3   4
// | * | * | * | * |
//   0   1   2   3 

tuple< vector<double>, 
       vector<vector<double>>,
       vector<double>,
       vector<vector<double>> > data_combustion::getFluxesCpHk() {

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
        vector<double> Dlo(nsp);
        vector<double> hlo(nsp);
        trn->getMixDiffCoeffs(&Dlo[0]);
        gas->getEnthalpy_RT(&hlo[0]);
        double Mlo = gas->meanMolecularWeight();
        gas->setState_TPY(T[I[0]], P, &y[I[0]][0]);
        double Mgrid0 = gas->meanMolecularWeight();
        jstar = 0.0;
        for(size_t k=0; k<nsp; k++) {
            jflx[0][k] = -rholo*Dlo[k]*( (y[I[0]][k]-y0[k]) +
                                         y0[k]/Mlo*(Mgrid0-Mlo) ) / (0.5*dx[0]);
            //jflx[0][k] = -rholo*Dlo[k]*(y[I[0]][k]-y0[k])/(0.5*dx[0]);
            jstar += jflx[0][k];
            hlo[k] *= T0*Cantera::GasConstant/gas->molecularWeight(k); // J/kg species k
        }
        for(size_t k=0; k<nsp; k++) {
            jflx[0][k] -= y0[k]*jstar;
            qflx[0]    += jflx[0][k]*hlo[k];
        }
    }
    else {
        cerr << "\n\nERROR: y_bclo_type unknown\n" << endl;
        exit(0);
    }
    if(T_bclo_type=='n')
        qflx[0] += 0.0;
    else if(T_bclo_type=='d')
        qflx[0] -= trn->thermalConductivity()*(T[I[0]]-T0)/(0.5*dx[0]);
    else {
        cerr << "\n\nERROR: T_bclo_type unknown\n" << endl;
        exit(0);
    }

    ////////////// interior points

    //------------ set mean molecular weight at cell centers

    vector<double> M(ngrd);             // interior cell values
    vector<double> cp(ngrd);            // interior cell values
    vector<vector<double>> hk(ngrd, vector<double>(nsp));
    for(size_t i=0; i<ngrd; i++){       // set M at grid centers
        gas->setState_TPY(T[I[i]], P, &y[I[i]][0]);
        M[i] = gas->meanMolecularWeight();
        cp[i] = gas->cp_mass();
        gas->getEnthalpy_RT(&hk[i][0]);
        for(size_t k=0; k<nsp; k++) 
            hk[i][k] *= T[i]*Cantera::GasConstant/gas->molecularWeight(k);
    }

    //------------ set face properties and fill fluxes

    double rhof;                     // interior face density
    double tcondf;                   // interior face thermal conductivity
    double Mf;                       // interior face mean MW
    vector<double> Df(nsp);          // interior face diffusivities m2/s
    vector<double> yf(nsp);          // interior face species mass fractions
    vector<double> hf(nsp);          // interior face species enthalpies J/kg
    double Tf;                       // face temperture by interpolation
    double w;                        // interpolation weight; phif = phi[i-1]*w + phi[i]*(1-w)

    for(size_t i=1; i<ngrd; i++) {   // for ngrd=4; fill faces 1, 2, 3 (ignore 0; convenient for indexing)
        w = dx[i]/(dx[i-1]+dx[i]);
        Tf = T[I[i-1]]*w + T[I[i]]*(1-w);
        for(size_t k=0; k<nsp; k++) 
            yf[k] = y[I[i-1]][k]*w + y[I[i]][k]*(1-w);
        gas->setState_TPY(Tf, P, &yf[0]);
        rhof   = gas->density();
        Mf     = gas->meanMolecularWeight();
        trn->getMixDiffCoeffs(&Df[0]);
        gas->getEnthalpy_RT(&hf[0]);
        for(size_t k=0; k<nsp; k++) 
            hf[k] *= Tf*Cantera::GasConstant/gas->molecularWeight(k);

        //-------- fill fluxes
        
        jstar = 0.0;
        for(size_t k=0; k<nsp; k++) {
            jflx[i][k] = -rhof*Df[k]*( (y[I[i]][k]-y[I[i-1]][k]) + 
                                       yf[k]/Mf*(M[i]-M[i-1]) ) / (0.5*(dx[i-1]+dx[i]));
            //jflx[i][k] = -rhof*Df[k]* (y[I[i]][k]-y[I[i-1]][k]) / (0.5*(dx[i-1]+dx[i]));
            jstar += jflx[i][k];
        }
        for(size_t k=0; k<nsp; k++) {
            jflx[i][k] -= yf[k]*jstar;
            qflx[i]    += jflx[i][k]*hf[k];
        }
        qflx[i] -= trn->thermalConductivity()*(T[I[i]]-T[I[i-1]])/(0.5*(dx[i-1]+dx[i]));
    }

    ////////////// right boundary

    if(y_bchi_type=='n')
        jflx[ngrd] = vector<double>(nsp, 0.0);
    else if(y_bchi_type=='d') {
        gas->setState_TPY(T1, P, &y1[0]);
        double rhohi = gas->density();
        vector<double> Dhi(nsp);
        vector<double> hhi(nsp);
        trn->getMixDiffCoeffs(&Dhi[0]);
        gas->getEnthalpy_RT(&hhi[0]);
        double Mhi = gas->meanMolecularWeight();
        gas->setState_TPY(T[I[ngrd-1]], P, &y[I[ngrd-1]][0]);
        double MgridEnd = gas->meanMolecularWeight();
        jstar = 0.0;
        for(size_t k=0; k<nsp-1; k++) {
            jflx[ngrd][k] = -rhohi*Dhi[k]*( (y1[k]-y[I[ngrd-1]][k]) +
                                              y1[k]/Mhi*(Mhi-MgridEnd) ) / (0.5*dx[ngrd-1]);
            //jflx[ngrd-1][k] = -rhohi*Dhi[k]* (y1[k]-y[I[ngrd-1]][k]) / (0.5*dx[ngrd-1]);
            jstar += jflx[ngrd][k];
            hhi[k] *= T1*Cantera::GasConstant/gas->molecularWeight(k);
        }
        for(size_t k=0; k<nsp; k++) {
            jflx[ngrd][k] -= y1[k]*jstar;
            qflx[ngrd]    += jflx[ngrd][k]*hhi[k];
        }
        qflx[ngrd] -= trn->thermalConductivity()*(T1 - T[I[ngrd-1]])/(0.5*dx[ngrd-1]);
    }
    else {
        cerr << "\n\nERROR: y_bchi_type unknown\n" << endl;
        exit(0);
    }
    if(T_bchi_type=='n')
        qflx[ngrd] += 0.0;
    else if(T_bchi_type=='d')
        qflx[ngrd] -= trn->thermalConductivity()*(T1 - T[I[ngrd-1]])/(0.5*dx[ngrd-1]);
    else {
        cerr << "\n\nERROR: T_bchi_type unknown\n" << endl;
        exit(0);
    }

    return {qflx, jflx, cp, hk};
}
////////////////////////////////////////////////////////////////////////////////
//
// Set dy/dt and dT/dt at each cell on the physical ordered grid:
// Rate computed at point i should be applied to cell I[i].
// Only the transport portion of the rate is computed here.
// Qrad/(rho*cp) is added to the dT/dt equation if radiation is present; Q (=) W/m3
//
// dy/dt = -(j_e-j_w)/(rho*dx)      + [m'''/(rho*dx)]
// dT/dt = -(q_e-q_w)/(cp*rho*dx)   - [(1/cp)*sum_k(h_k*dy_k/dt)]
// neglect the terms in brackets [*] here, keeping just the initial transport terms
//
// 0   1   2   3   4        // (little pictures help follow the code :-)
// | * | * | * | * |
//   0   1   2   3 

tuple< vector<double>,
       vector<vector<double>> > data_combustion::getRates_trn() {

    //--------- compute heat and species fluxes

    auto [qflx, jflx, cp, hk] = getFluxesCpHk();

    //--------- evaluate transport portion of rates

    vector<double> dTdt_trn(ngrd, 0.0);
    vector<vector<double>> dydt_trn(ngrd, vector<double>(nsp));

    for(size_t i=0; i<ngrd; i++) {
        for(size_t k=0; k<nsp; k++) {
            dydt_trn[i][k] = -(jflx[i+1][k] - jflx[i][k])/(rhodx[i]);
            dTdt_trn[i] -= hk[i][k]*dydt_trn[i][k];
        }
        dTdt_trn[i] -= (qflx[i+1] - qflx[i])/rhodx[i];
        dTdt_trn[i] /= cp[i];
    }

    return {dTdt_trn, dydt_trn};
}
////////////////////////////////////////////////////////////////////////////////
//
// Advance solution using only transport portion of the rate
// setDx at the end of the single step. 
// (rhodx is set in lem and only needs to be updated between eddies.)
// 
// @param dt length of time to integrate for

void data_combustion::advance_trn(double dt) {

    auto [dTdt_trn, dydt_trn] = getRates_trn();

    for(size_t i=0; i<ngrd; i++) {
        T[I[i]] += dt * dTdt_trn[i];
        for(size_t k=0; k<nsp; k++)
            y[I[i]][k] += dt * dydt_trn[i][k];
    }
    setDx();
}

////////////////////////////////////////////////////////////////////////////////
//
// Advance solution using only the source term portion of the rate (integrate 
// the chemistry in each grid cell).
// The loop over cells sets variable ime, which is used in other routines to set the rates
// setDx at the end (shouldn't need to update it during the integration).
//
// @param dt length of time to integrate for

void data_combustion::advance_src(double dt) {

    vector<double> vars(nvars);                // list of variable initial conditions and solution for integrator

    for(ime=0; ime<ngrd; ime++) {              // ime is a data member, used elsewhere

        for(size_t k=0; k<nsp; k++)
            vars[k] = y[ime][k];
        vars[nvars-1] = T[ime]/Tscale;

        integrator->integrate(vars, dt);       // integrate (cvode) calls rhsf_cvode which cas setRates_src

        for(size_t k=0; k<nsp; k++)
            y[ime][k] = vars[k];
        T[ime] = vars[nvars-1]*Tscale;
    }
    setDx();
}

////////////////////////////////////////////////////////////////////////////////
///
/// CVODE interface; CVODE calls this function, which then calls user_data's rhsf 
/// @param t         \input current time (not used here as there are no explicit time dependencies, like S(t)
/// @param varsCV    \input cvode variables (all vars at all grid points)
/// @param dvarsdtCV \output cvode rates of all variables (all vars at all grid points)
/// @param user_data \inout pointer to user data ("this" ignis object).
///
////////////////////////////////////////////////////////////////////////////////

int rhsf_cvode(sunrealtype t, N_Vector varsCV, N_Vector dvarsdtCV, void *user_data) {

    data_combustion *cmb = static_cast<data_combustion *>(user_data);

    double *cvVars    = N_VGetArrayPointer(varsCV);
    double *dvarsdt = N_VGetArrayPointer(dvarsdtCV);

    //---------- recover variables from cvode

    for(size_t k=0; k<cmb->nsp; k++)
        cmb->y[cmb->ime][k] = cvVars[k];
    cmb->T[cmb->ime] = cvVars[cmb->nvars-1]*cmb->Tscale;

    //----------

    cmb->setRates_src(dvarsdt);

    return 0;
}

////////////////////////////////////////////////////////////////////////////////
//
// Set source term portion of rates at grid point ime.
// @param dvarsdt pointer to array of doubles for the rates (size nvars).

void data_combustion::setRates_src(double *dvarsdt) {

    gas->setState_TPY(T[ime], P, &y[ime][0]);

    double rho = gas->density();
    vector<double> rr(nsp);
    kin->getNetProductionRates(&rr[0]);
    for(size_t k=0; k<nsp; k++)
        dvarsdt[k] = rr[k] * gas->molecularWeight(k)/rho;

    vector<double> hsp(nsp);
    gas->getEnthalpy_RT(&hsp[0]);                                      // (h/RT)
    for(size_t k=0; k<nsp; k++)
        hsp[k] *= T[ime]*Cantera::GasConstant/gas->molecularWeight(k); // hsp (=) J/kg
    dvarsdt[nvars-1] = 0.0;
    for(size_t k=0; k<nsp; k++)
        dvarsdt[nvars-1] -= hsp[k] * dvarsdt[k];
    dvarsdt[nvars-1] /= gas->cp_mass();
    dvarsdt[nvars-1] /= Tscale;
}

////////////////////////////////////////////////////////////////////////////////
//
// Compute stable diffusive timescale (based on explicit Euler). 
// Assuming unity Lewis numbers, so, using thermal diffusivity.

double data_combustion::get_dtmin() {

    double dtmin = numeric_limits<double>::max(); 
    double dt;

    for(size_t i=0; i<ngrd; i++) {
        gas->setState_TPY(T[I[i]], P, &y[I[i]][0]);
        dt = dx[i]*dx[i]*gas->density()*gas->cp_mass()/trn->thermalConductivity();
        if(dtmin > dt) dtmin = dt;
    }
    return dtmin*0.5;
}
////////////////////////////////////////////////////////////////////////////////
//
// compute product rho*dx. This is constant during reaction/dilatation

void data_combustion::setRhoDx() {
    for(size_t i=0; i<ngrd; i++) {
        gas->setState_TPY(T[I[i]], P, &y[I[i]][0]);
        rhodx[i] = gas->density()*dx[i];
    }
}
////////////////////////////////////////////////////////////////////////////////
// compute dx as dx = rhodx/rho to update dx during reaction/dilatation

void data_combustion::setDx() {
    for(size_t i=0; i<ngrd; i++) {
        gas->setState_TPY(T[I[i]], P, &y[I[i]][0]);
        dx[i] = rhodx[i]/gas->density();
    }
}

////////////////////////////////////////////////////////////////////////////////
//
// Write data file
// @param dataDir directory to write to
// @param time time to write into the data file
// @param prefix fille name prefix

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
        gas->setState_TPY(T[i], P, &y[i][0]);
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
////////////////////////////////////////////////////////////////////////////////
//
// Interpolate from nonuniform grid (due to Lagrangian dilation during reaction/diffusion) 
// to uniform grid.
// (This is not conservative of mass and energy :-(
// @param xu uniform grid
//
// |  *  |     *    | * |        *        |  *  |

void data_combustion::interpolateBackToUniformGrid(const vector<double> &xu) {

    if(xu.size() != ngrd){
        cerr << "\n\nERROR: xu size should be ngrd\n" << endl;
        exit(0);
    }
    //------------ set nonuniform grid

    double dxu = xu[1] - xu[0];               // uniform grid spacing

    vector<double> xnu(ngrd);                 // nonuniform grid
    xnu[0] = dx[0]*0.5;
    double Ld = dx[0];
    for(size_t i=1; i<ngrd; i++) {
        xnu[i] = xnu[i-1] + 0.5*(dx[i-1]+dx[i]);
        Ld += dx[i];
    }

    cout << endl << dxu*ngrd << " " << Ld << " ";
    double xshift = 0.5*(dxu*ngrd - Ld);      // shift to match the domain centers
    for(size_t i=0; i<ngrd; i++)              // apply the shift
        xnu[i] -= xshift;

    //------------ temperature

    vector<double> Tnu(ngrd);                 // current nonuniform T profile
    for(size_t i=0; i<ngrd; i++)              // recombobulate T into Tnu (make Tnu in grid order)
        Tnu[i] = T[I[i]];
    linearInterp LI(xnu, Tnu);                // create interpolator (pointers, so don't update Tnu)
    for(size_t i=0; i<ngrd; i++)              // copy over and discombobulate
        T[I[i]] = LI.interp(xu[i]);

    //------------ species mass fractions

    for(size_t k=0; k<nsp; k++) {
        vector<double> yknu(ngrd);
        for(size_t i=0; i<ngrd; i++)
            yknu[i] = y[I[i]][k];
        linearInterp LI(xnu, yknu);
        for(size_t i=0; i<ngrd; i++)
            y[I[i]][k] = LI.interp(xu[i]);
    }
    //----------- reset dx array to be uniform

    dx = vector<double>(ngrd, dxu);
}
