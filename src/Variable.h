#pragma once

#include <vector>
#include <string>
#include "BC.h"

////////////////////////////////////////////////////////////////////////////////

class Variable {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
    
    std::string         name;
    std::vector<double> data;
    BC                  bc;

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    Variable(){}

    Variable(const std::string _name, const size_t _ngrd, const BC _bc) :
        name(_name),
        bc(_bc),
        data(std::vector<double>(_ngrd, 0.0)) {}

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual void setRatesTrn() {};
    virtual double get_dtmin() { return 0; }           ///< minimum transport-based timestep size (explicit euler stability)

};
