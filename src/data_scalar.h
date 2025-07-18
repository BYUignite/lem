#pragma once

#include "data.h"
#include <memory>
#include <vector>
#include <string>

////////////////////////////////////////////////////////////////////////////////

class data_scalar : public data {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        double              dx;                 ///< cell size (m)
        std::vector<double> mixf;               ///< scalar data (mixture fraction)
        double              mixf_bclo = 0.0;    ///< left boundary condition, reset from input file
        double              mixf_bchi = 1.0;    ///< right boundary condition, reset from input file
        char                bclo_type = 'd';    ///< 'd' or 'n' = Dirichlet or Neumann boundary on left/lo
        char                bchi_type = 'd';    ///< 'd' or 'n' = Dirichlet or Neumann boundary on right/hi
        std::vector<double> dmixfdt_trn;        ///< mixture fraction rates
        double              D = 1.0;            ///< diffusivity (m2/s), reset from input file

    //////////////////// MEMBER FUNCTIONS /////////////////

        virtual void   advance_trn(double dt);
        virtual double get_dtmin() { return 0.5*dx*dx/D; }           ///< minimum transport-based timestep size (explicit euler stability)
        virtual void   writeDataFile(const std::string dataDir, 
                                     const double time, 
                                     const std::string prefix="data");
    private: 

        void setRates_trn();
        std:: vector<double> getFluxes();

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 

        data_scalar(){};
        data_scalar(const size_t _ngrd, const double _Ldomain);
};
