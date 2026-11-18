#pragma once

#include <vector>
#include <memory>
#include <tuple>
#include <random>
#include <string>

#include "Variable.h"
#include "BC.h"
#include "Grid.h"
#include "Thermo.h"
#include "batchReactor.h"

////////////////////////////////////////////////////////////////////////////////
/// @file LEM.h
/// @brief Primary driver class for the Linear Eddy Model (LEM).
////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////
/// @brief Class implementing the Linear Eddy Model (LEM) for turbulent mixing and reacting flows.
///
/// Manages the 1D grid, transported variables (`scal`, `enth`, `ygas`), stochastic
/// eddy sampling and triplet mapping, operator-split diffusive transport and
/// chemical kinetics, and data output.
////////////////////////////////////////////////////////////////////////////////

class LEM {


    //////////////////// DATA MEMBERS //////////////////////

    public: 

        std::vector<std::shared_ptr<Variable>> pvars;       ///< vector of shared pointers to variables
        Grid                                   grd;         ///< grid object

        std::uniform_real_distribution<double> rand01;      ///< random on [0,1]; call as rand01(MT);
        std::mt19937                           MT;          ///< Mersenne Twister random number generator

        double                                 eta;         ///< modeled smallest eddy length (m)
        double                                 Li;          ///< integral length / largest modeled eddy (m)
        double                                 eddyRate;    ///< domain-wide eddy event rate (1/s)

        double                                 time;        ///< current simulation time
        double                                 dtFactor;    ///< diffusive timestep size factor
        double                                 Dref;        ///< reference diffusivity (set to kinematic viscosity _nu)

        std::string                            dataDir;     ///< output directory

        bool                                   isPeriodic;  ///< true if problem is periodic

        Thermo                                 thrm;        ///< Thermo object

        std::shared_ptr<Variable>              scal;        ///< pointer to passive scalar variable
        std::shared_ptr<Variable>              enth;        ///< pointer to enthalpy variable
        std::shared_ptr<Variable>              ygas;        ///< pointer to gas species mass fraction variable

        std::shared_ptr<batchReactor>          brxr;        ///< pointer to batch reactor integrator

        bool                                   strang;      ///< flag indicating Strang splitting for transport and reaction

        //-------------


    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
        LEM(const double _Ldomain, const double _Li, const double _k, const double _nu, 
            const double _N_eta, const double _C_lambda, const double _dtFactor, const std::string _dataDir);

        ~LEM(){}

    //////////////////// MEMBER FUNCTIONS /////////////////

        void solve(const double tRun, const double dtWrite);
        double get_dtmin();

        virtual void writeDataFile(const std::string dataDir, 
                                   const double time, 
                                   const std::string prefix="data");

    private:

        std::tuple<size_t, size_t> sampleEddyLocationSize();
        double                     sampleEddyTime();
        void                       tripletMap(const size_t istart, const size_t nEddy, std::vector<size_t> &I);
        void                       advanceTransportEquations(const double tAdvanceTo, const double dtWrite);
        std::vector<double>        set_rho_field();
        std::vector<double>        set_T_field();
        std::vector<double>        set_mixf_field();
        void                       update_grid(const std::vector<double> rho_old, const std::vector<double> rho_new);
        void                       regularize_grid();
        void                       initialize_vars_reaction();
};
