#pragma once

#include "Variable.h"
#include "Grid.h"
#include "yaml-cpp/yaml.h"

#include <vector>
#include <string>

////////////////////////////////////////////////////////////////////////////////

class Variable_ygas : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    size_t                           nsp;    
    std::vector<std::string>         spNames;

    private: 

    std::vector<std::vector<double>> datav;           // data for vector variables, like yi, soot moments

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

    public:
    
    Variable_ygas(){}
    Variable_ygas(const std::string _name, const size_t _ngrd, const size_t _nvar,
                  const std::vector<std::string> &spNames);

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin(const Grid &grd);              ///< minimum transport-based timestep size (explicit euler stability)
    virtual void   setRateTrn(const Grid &grd);
    virtual void   advance(const Grid &grd, double dt);
    virtual double getData(const size_t igrd, const size_t ivar) { return datav[igrd][ivar]; };

    private: 
        std::vector<double> getFluxes(const Grid &grd);
};
