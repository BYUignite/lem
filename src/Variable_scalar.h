#pragma once

#include "Variable.h"
#include "Grid.h"

////////////////////////////////////////////////////////////////////////////////

class Variable_scalar : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    private: 
    
    std::vector<double> data;            ///< data for scalar variables, like mixf, enthalpy
    double D;                            ///< diffusivity (m2/s)

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

    public:
    
    Variable_scalar(){}
    Variable_scalar(const std::string _name, const size_t _ngrd);

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin(const Grid &grd) override ;
    virtual void   setRateTrn(const Grid &grd) override ;
    virtual void   advance(const Grid &grd, double dt) override ;
    virtual double getData(const size_t i) const override { return data[i]; };

    private: 
        std::vector<double> getFluxes(const Grid &grd);
};
