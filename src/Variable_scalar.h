#pragma once

#include "Variable.h"
#include "Grid.h"
#include "yaml-cpp/yaml.h"

////////////////////////////////////////////////////////////////////////////////

class Variable_scalar : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    private: 
    
    double D;  ///< diffusivity (m2/s)

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

    public:
    
    Variable_scalar(){}
    Variable_scalar(const std::string _name, const size_t _ngrd);

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin(const Grid &grd) { return 0.5*grd.dx*grd.dx/D; }           ///< minimum transport-based timestep size (explicit euler stability)
    virtual void setRateTrn(const Grid &grd);
    virtual void advance(const Grid &grd, double dt);

    private: 
        std::vector<double> getFluxes(const Grid &grd);
};
