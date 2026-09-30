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
    std::vector<double>              data;            // data for scalar variables, like mixf, enthalpy
    std::vector<std::vector<double>> datav;           // data for vector variables, like yi, soot moments
    BC                               bc;
    std::vector<double>              rateTrn;
    std::vector<std::vector<double>> rateTrnv;

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    Variable(){}

    Variable(const std::string _name) : name(_name) {}

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin(const Grid &grd) { return 0.0; }           ///< minimum transport-based timestep size (explicit euler stability)
    virtual void setRateTrn(const Grid &grd) {};
    virtual void advance(const Grid &grd, double dt) {};

};
