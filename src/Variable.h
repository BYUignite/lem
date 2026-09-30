#pragma once

#include <vector>
#include <string>
#include "BC.h"
#include "Grid.h"

////////////////////////////////////////////////////////////////////////////////

class Variable {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
    
    std::string         name;
    std::vector<double> data;
    BC                  bc;
    std::vector<double> rateTrn;

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    Variable(){}

    Variable(const std::string _name, const size_t _ngrd) :
        name(_name),
        data(std::vector<double>(_ngrd, 0.0)),
        rateTrn(std::vector<double>(_ngrd, 0.0)) {}

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin(const Grid &grd) { return 0.0; }           ///< minimum transport-based timestep size (explicit euler stability)
    virtual void setRateTrn(const Grid &grd) {};
    virtual void advance(const Grid &grd, double dt) {};

};
