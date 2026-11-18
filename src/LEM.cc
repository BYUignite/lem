
#include <cmath>
#include <algorithm>
#include <iterator>
#include <memory>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>

#include "LEM.h"
#include "Grid.h"
#include "BC.h"
#include "Variable_scal.h"
#include "Variable_enth.h"
#include "Variable_ygas.h"
#include "yaml-cpp/yaml.h"

using namespace std;

////////////////////////////////////////////////////////////////////////////////

double regrid(Thermo &thrm, Grid &grd, vector<double> &ρ, Variable &h, Variable &y);

////////////////////////////////////////////////////////////////////////////////
/// @brief Constructor for the LEM class.
///
/// Initializes the 1D grid, random number generator, eddy rate parameters,
/// thermochemistry, transported variables, and initial reacting profiles.
///
/// @param _Ldomain  @input Domain size (m).
/// @param _Li       @input Integral length, largest eddy size (m).
/// @param _k        @input Turbulent kinetic energy (m2/s2).
/// @param _nu       @input Kinematic viscosity (m2/s).
/// @param _N_eta    @input Kolmogorov scale model parameter (-).
/// @param _C_lambda @input Eddy frequency model parameter (-).
/// @param _dtFactor @input Multiplier for the stable diffusive step size.
/// @param _dataDir  @input Directory for output files.
////////////////////////////////////////////////////////////////////////////////

LEM::LEM(const double _Ldomain, const double _Li, const double _k, const double _nu, 
         const double _N_eta, const double _C_lambda, const double _dtFactor, const string _dataDir) {

    Li       = _Li;
    time     = 0.0;
    dtFactor = _dtFactor;
    dataDir  = _dataDir;

    //-----------

    double up = sqrt(2.0/3.0*_k);
    double Re = up*Li/_nu;
    eta = _N_eta * Li / pow(Re, 3.0/4.0);

    //----------- set grd

    size_t ngrd = ceil(_Ldomain / (eta/6));
    //size_t ngrd = ceil(_Ldomain / (eta/12));
    if(ngrd < 6) {
        cout << endl << "Error: LEM::LEM ngrd must be >= 6" << endl;
        exit(0);
    }
    grd = Grid(ngrd, _Ldomain);

    //----------- set random generator

    int seed = -33;
    random_device rd;
    MT = seed<0 ? mt19937(rd()) : mt19937(seed);
    rand01   = uniform_real_distribution<double>(0.0, 1.0);

    //----------- set eddyRate

    eddyRate = 54.0/5.0*_nu*Re / 
               (_C_lambda*Li*Li*Li) * 
               (pow(Li/eta, 5.0/3.0)-1.0) / 
               (1.0-pow(eta/Li,4.0/3.0)) *
               grd.Ldomain;

    //----------- thrm setup by default (empty) constructor

    //----------- set pvars

    pvars.push_back(make_shared<Variable_scal>( "scal", grd.ngrd));
    pvars.push_back(make_shared<Variable_enth>( "enth", grd.ngrd, thrm));
    pvars.push_back(make_shared<Variable_ygas>( "ygas", grd.ngrd, thrm));

    scal = pvars[0];
    enth = pvars[1];
    ygas = pvars[2];

    isPeriodic = pvars[0]->bc.loType == BCT::P;

    //-----------

    Dref = _nu;

    strang = true;     // reaction dominates so two half steps of diffusion doesn't affect the cost

    //-----------

    brxr = make_shared<batchReactor>(thrm.gas, thrm.kin);

    //-----------

    initialize_vars_reaction();

}

////////////////////////////////////////////////////////////////////////////////
/// @brief Applies a discrete triplet map to rearrange cells within an eddy.
///
/// @verbatim
/// 0   1 | 2  3 | 4   5    initial cells
/// 0   3 | 1  4 | 2   5    rearranged, but center is not reversed yet
/// 0   3 | 4  1 | 2   5    reverse the center cell
/// 
/// 0   1   2 | 3   4   5 | 6   7   8
/// 0   3   6 | 1   4   7 | 2   5   8
/// 0   3   6 | 7   4   1 | 2   5   8
/// 
/// 0   1   2   3 | 4   5   6   7  | 8  9  10  11
/// 0   3   6   9 | 1   4   7   10 | 2  5   8  11
/// 0   3   6   9 | 10  7   4    1 | 2  5   8  11
/// @endverbatim
///
/// @param istart @input Starting cell index of the eddy.
/// @param nEddy  @input Number of cells in the eddy (must be a multiple of 3).
/// @param I      @inout Index array that is mapped.
////////////////////////////////////////////////////////////////////////////////

void LEM::tripletMap(const size_t istart, const size_t nEddy, vector<size_t> &I) {

    if(nEddy %3 != 0) {
        cout << endl << "Error: LEM::tripletMap nEddy must be a multiple of 3" << endl;
        exit(0);
    }
    size_t j=0;
    vector<size_t> bkp(nEddy);

    if(isPeriodic && istart + nEddy > grd.ngrd) {    // use modulo ngrd to wrap around periodic eddies if needed
        for(size_t i=0;    i<nEddy; i+=3, j++)
            bkp[j] = I[(i+istart)%grd.ngrd];
        for(int i=nEddy-2; i>0;     i-=3, j++)       // int not size_t!
            bkp[j] = I[(i+istart)%grd.ngrd];
        for(size_t i=2;    i<nEddy; i+=3, j++)
            bkp[j] = I[(i+istart)%grd.ngrd];

        for(size_t i=0; i<nEddy; i++)
            I[(i+istart)%grd.ngrd] = bkp[i];
    }
    else {                                           // no wrapping needed
        for(size_t i=0;    i<nEddy; i+=3, j++)
            bkp[j] = I[i+istart];
        for(int i=nEddy-2; i>0;     i-=3, j++)       // int not size_t!
            bkp[j] = I[i+istart];
        for(size_t i=2;    i<nEddy; i+=3, j++)
            bkp[j] = I[i+istart];

        copy(bkp.begin(), bkp.end(), I.begin()+istart);
    }
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Samples an eddy position (cell index) and size (in cells).
///
/// Samples a physical eddy length, converts it to a cell count using the first
/// cell width, and rounds that count to a multiple of three. Samples smaller
/// than six cells are discarded. The conversion assumes uniform cell spacing;
/// on a nonuniform grid the sampled count is still based on `grd.dx[0]`.
///
/// @return A tuple of the starting cell index and the number of cells in the eddy.
////////////////////////////////////////////////////////////////////////////////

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

        nEddy = round(l/grd.dx[0]);
        size_t slop = nEddy % 3;
        if(slop == 1)                   // round down
            nEddy--;
        else if (slop == 2)             // round up
            nEddy++;
        if(nEddy > grd.ngrd)
            nEddy-=3;
    }

    //------------- eddy position

    uniform_int_distribution<> randi(0, grd.ngrd - (isPeriodic ? 1 : nEddy));
    size_t eddyLeftCell = randi(MT);
    return {eddyLeftCell, nEddy};
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Samples the occurrence time of the next eddy event from a Poisson process.
///
/// @return Simulation time of the next eddy event (s).
////////////////////////////////////////////////////////////////////////////////

double LEM::sampleEddyTime() {
    return time + -log(rand01(MT))/eddyRate;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes the minimum transport-based timestep size for explicit Euler stability.
///
/// @return Half the minimum cell-width-squared divided by an effective species
/// or thermal diffusivity (thermal diffusivity alone for unity-Le transport),
/// @f$\Delta t_{\min}=0.5\min_i(\Delta x_i^2/D)@f$.
////////////////////////////////////////////////////////////////////////////////

double LEM::get_dtmin() { 

    vector<double> D(ygas->unityLe ? 1 : thrm.nsp+1);           // species diffusivities and thermal diffusivity
    double dtmin = 1E100;
    double dt, dx2;
    for(size_t i=0; i<grd.ngrd; i++) {
        thrm.gas->setMassFractions(ygas->getDataPtr(grd.I[i])); 
        thrm.gas->setState_HP(enth->getData(grd.I[i]), thrm.P);
        if(!ygas->unityLe)
            thrm.trn->getMixDiffCoeffs(D.data());
        D.back() = thrm.trn->thermalConductivity()/(thrm.gas->density()*thrm.gas->cp_mass());

        dx2 = grd.dx[i]*grd.dx[i];
        for(size_t k=0; k<D.size(); k++) {
            dt = dx2/D[k];
            if(dt < dtmin)
                dtmin = dt;
        }
    }

    return 0.5*dtmin;        
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Main driver loop to solve the LEM system up to `tRun`.
///
/// @param tRun    @input Total simulation run time (s).
/// @param dtWrite @input Time interval between output files (s).
////////////////////////////////////////////////////////////////////////////////

void LEM::solve(const double tRun, const double dtWrite) {

    writeDataFile(dataDir, time);

    static unsigned long neddies = 0;

    double tnextEE = sampleEddyTime();

    while(tnextEE <= tRun) {

        if(neddies % 5 == 0)
            cout << endl << "neddies, tnextEE, tRun: " << neddies << " " << tnextEE << " " << tRun;

        advanceTransportEquations(tnextEE, dtWrite);
        auto [iStartEddy, nEddy] = sampleEddyLocationSize();
        tripletMap(iStartEddy, nEddy, grd.I);
        neddies++;

        tnextEE = sampleEddyTime();
    }

    if(tnextEE > tRun)
        advanceTransportEquations(tRun, dtWrite);
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Advances the transport and reaction equations from current `time` to `tAdvanceTo`.
///
/// Solves the operator-split system (diffusive transport and chemical kinetics)
/// with variable-density grid updates and conservative regridding.
///
/// @param tAdvanceTo @input Target simulation time to advance to (s).
/// @param dtWrite    @input Time interval between output files (s).
////////////////////////////////////////////////////////////////////////////////

void LEM::advanceTransportEquations(const double tAdvanceTo, const double dtWrite) {

    double dtStepNominal = get_dtmin() * dtFactor; 
    double dtStep;

    static double tNextWrite = dtWrite;
    bool doWrite = false;

    vector<double> rho_old, rho_new;

    while (time < tAdvanceTo) {

        dtStep = dtStepNominal;

        if(time+dtStep > tAdvanceTo) 
            dtStep = tAdvanceTo - time;
        if(time+dtStep > tNextWrite) {
            dtStep = tNextWrite-time;
            tNextWrite += dtWrite;
            doWrite = true;
        }

        //--------------- diffusive transport

        rho_old = set_rho_field();

        scal->setRateTrn(grd);
        auto jflux = ygas->setRateTrn(grd, *enth, thrm);
        enth->setRateTrn(grd, *ygas, jflux, thrm);
        for(size_t k=0; k<pvars.size(); k++)
            pvars[k]->advanceTrn(grd, strang ? dtStep*0.5 : dtStep);
        rho_new = set_rho_field();
        update_grid(rho_old, rho_new);

        //--------------- reaction

        rho_old = rho_new;
        ygas->advanceRxn(grd, dtStep, *brxr, *enth, thrm.P);
        rho_new = set_rho_field();
        update_grid(rho_old, rho_new);

        if(strang) {
            rho_old = rho_new;
            scal->setRateTrn(grd);
            jflux = ygas->setRateTrn(grd, *enth, thrm);
            enth->setRateTrn(grd, *ygas, jflux, thrm);
            for(size_t k=0; k<pvars.size(); k++)
                pvars[k]->advanceTrn(grd, dtStep*0.5);
            rho_new = set_rho_field();
            update_grid(rho_old, rho_new);
        }

        //--------------- reset grid to uniform

        const int maxit = 10;
        for(size_t iter=0; iter <= maxit; iter++) {
            if(regrid(thrm, grd, rho_new, *enth, *ygas) <= 1E-5)
                break;
            if(iter==10)
                cout << endl << "WARNING: no convergence in " << maxit << "iterations" << endl;
        }

        //---------------

        time += dtStep;

        if(doWrite) {
            writeDataFile(dataDir, time);
            doWrite = false;
        }
    }
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes and returns the density field across the grid.
///
/// @return Vector of cell densities (kg/m3).
////////////////////////////////////////////////////////////////////////////////

vector<double> LEM::set_rho_field() {

    vector<double> rho(grd.ngrd);
    for(size_t i=0; i<grd.ngrd; i++) {
        thrm.gas->setMassFractions_NoNorm(ygas->getDataPtr(grd.I[i])); 
        thrm.gas->setState_HP(enth->getData(grd.I[i]), thrm.P);
        rho[i] = thrm.gas->density();
    }
    return rho;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes and returns the temperature field across the grid.
///
/// @return Vector of cell temperatures (K).
////////////////////////////////////////////////////////////////////////////////

vector<double> LEM::set_T_field() {

    vector<double> T(grd.ngrd);
    for(size_t i=0; i<grd.ngrd; i++) {
        thrm.gas->setMassFractions_NoNorm(ygas->getDataPtr(grd.I[i])); 
        thrm.gas->setState_HP(enth->getData(grd.I[i]), thrm.P);
        T[i] = thrm.gas->temperature();
    }
    return T;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Computes and returns the Bilger mixture fraction field across the grid.
///
/// @return Vector of cell mixture fractions.
////////////////////////////////////////////////////////////////////////////////

vector<double> LEM::set_mixf_field() {

    vector<double> mixf(grd.ngrd);
    for(size_t i=0; i<grd.ngrd; i++)
        mixf[i] = thrm.getMixtureFraction(ygas->getDataPtr(grd.I[i]));
    return mixf;
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Updates grid cell sizes to preserve cell mass after density changes.
///
/// Enforces @f$\rho \Delta x = \text{const} \implies \Delta x_{\text{new}} = \Delta x_{\text{old}} (\rho_{\text{old}} / \rho_{\text{new}})@f$.
///
/// @param rho_old @input Vector of cell densities prior to transport or reaction step.
/// @param rho_new @input Vector of cell densities after transport or reaction step.
////////////////////////////////////////////////////////////////////////////////

void LEM::update_grid(const vector<double> rho_old, const vector<double> rho_new) {

    for(size_t i=0; i<grd.ngrd; i++) {
        grd.dx[i] *= rho_old[i]/rho_new[i];
        grd.xpos[i] = (i==0 ? 0.5*grd.dx[0] : grd.xpos[i-1] + 0.5*(grd.dx[i-1]+grd.dx[i]));
    }
    grd.Ldomain = grd.xpos.back() + 0.5*grd.dx.back();
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Writes the current simulation state to a sequentially numbered output file.
///
/// @param dataDir @input Path to the output data directory.
/// @param time    @input Current simulation time (s).
/// @param prefix  @input Filename prefix string (defaults to `"data"`).
////////////////////////////////////////////////////////////////////////////////

void LEM::writeDataFile(const std::string dataDir, const double time, const string prefix) {

    static size_t nfiles = 0;
    stringstream ss; ss << setfill('0') << setw(4) << nfiles++;
    string fname = dataDir + prefix + "_" + ss.str() + ".dat";

    ofstream ofile(fname.c_str());
    if(!ofile) {
        cerr << "\n\nERROR OPENING FILE " << fname << endl << endl;
        exit(0);
    }
    //-----------------

    vector<double> T    = set_T_field();
    vector<double> mixf = set_mixf_field();

    //-----------------

    ofile << "# time (s)  = " << time << endl;
    ofile << "#";
    int j=0;
    ofile << setw(15) << "00" << j++ << "_x";
    ofile << setw(15) << "00" << j++ << "_mixf";
    ofile << setw(15) << "00" << j++ << "_T";
    for(size_t i=0; i<pvars.size(); i++) {
        if(pvars[i]->vt != VT::ygas)
            ofile << setw(13) << "00" << j++ << "_" << pvars[i]->name;
        else
            for(size_t k=0; k<thrm.gas->nSpecies(); k++)
                ofile << setw(13) << "00" << j++ << "_y" << thrm.gas->speciesName(k);
    }

    ofile << scientific;
    ofile << setprecision(10);

    for(size_t i=0; i<grd.ngrd; i++) {
        ofile << endl << setw(19) << grd.xpos[i];
        ofile << setw(19) << mixf[i];
        ofile << setw(19) << T[i];
        for(size_t j=0; j<pvars.size(); j++) {
            if(pvars[j]->vt != VT::ygas)
                ofile << setw(19) << pvars[j]->getData(grd.I[i]);
            else
                for(size_t k=0; k<thrm.gas->nSpecies(); k++)
                    ofile << setw(19) << pvars[j]->getData(grd.I[i], k);
        }
    }

    //-----------------

    ofile.close();
}

////////////////////////////////////////////////////////////////////////////////
/// @brief Initializes reacting variables (`enth` and `ygas`) using adiabatic equilibrium.
////////////////////////////////////////////////////////////////////////////////

void LEM::initialize_vars_reaction() {

    //--------------- set mixture fraction field

    YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");

    string mixf_profile = inputFile["IC"]["mixf_profile"].as<string>();
    double tanh_width;
    double xc1_mixf;
    double xc2_mixf;

    if(mixf_profile == "tanh") {
        tanh_width = inputFile["IC"]["tanh_width"].as<double>();
        xc1_mixf   = inputFile["IC"]["xc1_mixf"].as<double>();
    }
    else if(mixf_profile == "block") {
        tanh_width  = inputFile["IC"]["tanh_width"].as<double>();
        xc1_mixf    = inputFile["IC"]["xc1_mixf"].as<double>();
        xc2_mixf    = inputFile["IC"]["xc2_mixf"].as<double>();
    }

    vector<double> mixf(grd.ngrd, 0.0);
    for(size_t i=0; i<grd.ngrd; i++) {
        if(mixf_profile == "linear")
            mixf[i] = grd.xpos[i]/grd.Ldomain;
        else if (mixf_profile == "tanh")
            mixf[i] = 0.5*(1.0+tanh(2.0/tanh_width*(grd.xpos[i]-xc1_mixf*grd.Ldomain)));
        else if (mixf_profile == "block")
            mixf[i] = 0.5*(1.0+tanh(2.0/tanh_width*(grd.xpos[i]-xc1_mixf*grd.Ldomain))) *
                      0.5*(1.0+tanh(2.0/tanh_width*(xc2_mixf*grd.Ldomain-grd.xpos[i])));
    }

    //--------------- set enthalpy and species fields

    vector<double> ymix(thrm.nsp);
    double         hmix;
    double         Tmix;     // not used

    for(size_t i=0; i<grd.ngrd; i++) {

        thrm.getMixingState(mixf[i], ymix, hmix, Tmix);
        thrm.gas->setMassFractions(ymix.data());
        thrm.gas->setState_HP(hmix, thrm.P);
        thrm.gas->equilibrate("HP");

        enth->setData(grd.I[i], hmix);
        thrm.gas->getMassFractions(ygas->getDataPtr(grd.I[i])); // set the ygas data to the equilibrium state
    }
}
