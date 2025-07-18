#pragma once

#include "data.h"
#include "cantera/thermo.h"
#include "cantera/transport.h"
#include "cantera/kinetics.h"
#include "integrator_cvode.h"
#include "streams.h"

#include <memory>
#include <vector>
#include <string>

////////////////////////////////////////////////////////////////////////////////

class data_combustion : public data {

    //////////////////// DATA MEMBERS //////////////////////

    public: 

        std::shared_ptr<Cantera::ThermoPhase> gas;           ///< Cantera thermo object
        std::shared_ptr<Cantera::Transport>   trn;           ///< Cantera transport object
        std::shared_ptr<Cantera::Kinetics>    kin;           ///< Cantera kinetics object

        streams                               strm;               ///< streams object (mixture fraction, etc.)
        size_t                                nsp;                ///< number of chemical species
        std::vector<double>                   dx;                 ///< grid cell sizes
        std::vector<double>                   rhodx;              ///< density (kg/m3)
        std::vector<double>                   cp;                 ///< heat capacity (J/kg*K)

        double                                P;                  ///< system pressure (Pa)

        std::vector<double>                   T;                  ///< temperature [I[igrid]]
        double                                T_bclo = 0.0;       ///< left boundary condition, reset from input file
        double                                T_bchi = 1.0;       ///< right boundary condition, reset from input file
        char                                  T_bclo_type = 'd';  ///< 'd' or 'n' = Dirichlet or Neumann boundary on left/lo (Neumann is heat flux)
        char                                  T_bchi_type = 'd';  ///< 'd' or 'n' = Dirichlet or Neumann boundary on right/hi (Neumann is heat flux)

        std::vector<std::vector<double>>      y;                  ///< species mass fractions y[I[i_grid]][k_species]
        char                                  y_bclo_type = 'd';  ///< 'd' or 'n' = Dirichlet or Neumann bc on left/lo
        char                                  y_bchi_type = 'd';  ///< 'd' or 'n' = Dirichlet or Neumann bc on right/hi

        double                                T0;                 ///< T for mixf=0 stream (K)
        double                                T1;                 ///< T for mixf=1 stream (K)
        std::vector<double>                   y0;                 ///< mass fractions of mixf=0 stream
        std::vector<double>                   y1;                 ///< mass fractions of mixf=1 stream

        std::vector<double>                   dTdt_trn;           ///< temperature equation rate due to transport
        std::vector<std::vector<double>>      dydt_trn;           ///< species equations rates due to transport [igrid][ksp]

        size_t                                ime;                ///< grid cell being worked on for advance_src
        double                                Tscale = 5000;      ///< temperature scale factor for normalization for cvode

    private: 

        std::shared_ptr<integrator_cvode>     integrator;         ///< cvode interface

    //////////////////// MEMBER FUNCTIONS /////////////////

    public: 

        virtual void   advance_trn(double dt);
        virtual void   advance_src(double dt);
        virtual double get_dtmin();
        virtual void   writeDataFile(const std::string dataDir, 
                                     const double time, 
                                     const std::string prefix="data");
        void setRates_src(double *dvarsdt);
        virtual void setRhoDx();
        virtual void interpolateBackToUniformGrid(const std::vector<double> &xu);

    private: 

        void setRates_trn();
        std::tuple<std::vector<double>, std::vector<std::vector<double>>> getFluxes();
        void setDx();

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 

        data_combustion(){};
        data_combustion(const size_t _ngrd, const double _Ldomain);
};
