#pragma once

#include "Variable.h"
#include "Grid.h"

////////////////////////////////////////////////////////////////////////////////

class Variable_scal : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    private: 
    
        std::vector<double> data;            ///< data for scal variables, like mixf, enthalpy
        std::vector<double> rateTrn;
        double D;                            ///< diffusivity (m2/s)

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

    public:
    
        Variable_scal(){}
        Variable_scal(const std::string _name, const size_t _ngrd);

    //////////////////// MEMBER FUNCTIONS /////////////////

        virtual void   setRateTrn(const Grid &grd) override ;
        virtual void   advanceTrn(const Grid &grd, double dt) override ;
        virtual double getData(   const size_t i) const override { return data[i];    };
        virtual double getRateTrn(const size_t i) const override { return rateTrn[i]; };

    private: 
        std::vector<double> getFluxes(const Grid &grd);
};
