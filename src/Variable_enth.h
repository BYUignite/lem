#pragma once

#include "Variable.h"
#include "Grid.h"
#include "yaml-cpp/yaml.h"

#include "cantera/core.h"

#include <vector>
#include <string>
#include <memory>

////////////////////////////////////////////////////////////////////////////////
/// @file Variable_enth.h
/// @brief Enthalpy variable class for LEM.
////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////
/// @brief Class implementing the transported specific enthalpy variable (`VT::enth`).
///
/// Supports both unity Lewis number and mixture-averaged differential diffusion
/// enthalpy flux formulations.
////////////////////////////////////////////////////////////////////////////////

class Variable_enth : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    private: 

        std::vector<double> data;     ///< specific enthalpy data array (J/kg)
        std::vector<double> rateTrn;  ///< diffusive transport rate (dh/dt)
        std::vector<double> &h;       ///< reference to data

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

    public:
    
        Variable_enth() : h(data) {}
        Variable_enth(const std::string _name, const size_t _ngrd,
                      const Thermo &thrm);

    //////////////////// MEMBER FUNCTIONS /////////////////

        virtual void   setRateTrn(const Grid &grd,
                                  const Variable &y,
                                  const std::vector<std::vector<double>> &jflx,
                                  Thermo &thrm) override;
        virtual void   advanceTrn(const Grid &grd, double dt) override;
        virtual double getData(const size_t i) const override { return data[i]; }
        virtual void   setData(const size_t i, const double value) override { data[i] = value; }
        virtual double getRateTrn(const size_t i) const override { return rateTrn[i]; }

    private: 
        std::vector<double> getFluxes(const Grid &grd,
                                      const Variable &y,
                                      const std::vector<std::vector<double>> &jflx,
                                      Thermo &thrm);
        std::vector<double> getFluxes_unityLe(const Grid &grd,
                                              const Variable &y,
                                              Thermo &thrm);
};
