#pragma once

#include "Variable.h"
#include "Grid.h"
#include "yaml-cpp/yaml.h"

#include <vector>
#include <string>

////////////////////////////////////////////////////////////////////////////////

class Variable_ygas : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    size_t nsp;    
    std::vector<std::string> spNames;

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

    public:
    
    Variable_ygas(){}
    Variable_ygas(const std::string _name, const size_t _ngrd, const size_t _nvar,
                  const std::vector<std::string> &spNames);

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin(const Grid &grd);              ///< minimum transport-based timestep size (explicit euler stability)
    virtual void setRateTrn(const Grid &grd);
    virtual void advance(const Grid &grd, double dt);

    private: 
        std::vector<double> getFluxes(const Grid &grd);
};
