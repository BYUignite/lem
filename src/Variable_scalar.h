#pragma once

#include "Variable.h"

////////////////////////////////////////////////////////////////////////////////

class Variable_scalar : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
    
    double D = 1.0;  ///< diffusivity (m2/s)

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    Variable(){}

    Variable(const std::string _name, const size_t _ngrd, const BC _bc) :
        name(_name),
        bc(_bc),
        data(std::vector<double>(_ngrd, 0.0)) {}

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual void setRatesTrn();
    virtual double get_dtmin() { return 0.5*dx*dx/D; }           ///< minimum transport-based timestep size (explicit euler stability)

    private: 
        std:: vector<double> getFluxes();
};
