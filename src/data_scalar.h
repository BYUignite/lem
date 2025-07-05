#pragma once

#include "data.h"

////////////////////////////////////////////////////////////////////////////////

class data_scalar : public data {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        std::vector<double> mixf;               ///< scalar data (mixture fraction)
        double              mixf_bclo = 0.0;    ///< left boundary condition
        double              mixf_bchi = 1.0;    ///< right boundary condition
        double              D = 1.0;            ///< diffusivity (m2/s)

    private: 
        std::vector<double> flux_mixf;

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:
        virtual void setRates();

    private: 
        void setFlux();

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
        data_scalar(){};
        data_scalar(size_t _ngrd, double _dx);
};
