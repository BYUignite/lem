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

    Variable_scalar(const std::string _name, const size_t _ngrd) :
        Variable(_name, _ngrd) {

        YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");
        D = inputFile["case_data"]["scalar"]["D"].as<double>();
        bc.lo     = inputFile["case_data"]["scalar"]["BC"]["lo"].as<double>();   // left boundary condition
        bc.hi     = inputFile["case_data"]["scalar"]["BC"]["hi"].as<double>();   // right boundary condition
        bc.loType = inputFile["case_data"]["scalar"]["BC"]["loType"].as<char>(); // left boundary condition type (d or n)
        bc.hiType = inputFile["case_data"]["scalar"]["BC"]["hiType"].as<char>(); // right boundary condition type (d or n)

        for(size_t i=0; i<data.size(); i++)
            data[i] = i < data.size()/2 ? 0.0 : 1.0;

    }

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin(const Grid &grd) { return 0.5*grd.dx*grd.dx/D; }           ///< minimum transport-based timestep size (explicit euler stability)
    virtual void setRateTrn(const Grid &grd);

    private: 
        std::vector<double> getFluxes(const Grid &grd);
};
