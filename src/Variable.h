#pragma once

#include <vector>
#include <string>
#include "BC.h"
#include "Grid.h"

////////////////////////////////////////////////////////////////////////////////

class Variable {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
    
    std::string                      name;
    BC                               bc;
    std::vector<double>              rateTrn;
    std::vector<std::vector<double>> rateTrnv;

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    Variable(){}

    Variable(const std::string _name) : name(_name) {}

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin(const Grid &grd) { return 0.0; }           ///< minimum transport-based timestep size (explicit euler stability)
    virtual void   setRateTrn(const Grid &grd) {};
    virtual void   advance(const Grid &grd, double dt) {};
    virtual double getData(const size_t i) const { return 0; };
    virtual double getData(const size_t igrd, const size_t ivar) const { return 0; };

};
