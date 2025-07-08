#pragma once

#include "data.h"

////////////////////////////////////////////////////////////////////////////////

class data_scalar : public data {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        std::vector<double> mixf;               ///< scalar data (mixture fraction)
        double              mixf_bclo = 0.0;    ///< left boundary condition, reset from input file
        double              mixf_bchi = 1.0;    ///< right boundary condition, reset from input file
        std::vector<double> dmixfdt_Trn;        ///< mixture fraction rates
        double              D = 1.0;            ///< diffusivity (m2/s), reset from input file

    //////////////////// MEMBER FUNCTIONS /////////////////

        virtual void setRatesTrn();
        virtual double get_dtmin() { return dx*dx/D; }; ///< minimum transport-based timestep size

    private: 
        std:: vector<double> getFlux();

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
        data_scalar(){};
        data_scalar(size_t _ngrd, double _dx);
};
