#pragma once

#include "Variable.h"
#include "Grid.h"

////////////////////////////////////////////////////////////////////////////////
/// @file Variable_scal.h
/// @brief Passive scalar variable class for LEM.
////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////
/// @brief Class implementing a transported passive scalar variable (`VT::scal`).
///
/// Uses a constant configured diffusivity and the variable's configured
/// Dirichlet, Neumann, or periodic boundary conditions.
////////////////////////////////////////////////////////////////////////////////

class Variable_scal : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    private: 
    
        std::vector<double> data;            ///< scalar value for each data cell
        std::vector<double> rateTrn;         ///< scalar diffusive transport rate (value/s)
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
