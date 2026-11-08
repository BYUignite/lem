#pragma once

#include "Variable.h"
#include "Grid.h"
#include "yaml-cpp/yaml.h"

#include "cantera/core.h"

#include <vector>
#include <string>
#include <memory>

////////////////////////////////////////////////////////////////////////////////

class Variable_enth : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    private: 

        std::vector<double> data;
        std::vector<double> rateTrn;
        std::vector<double> &h;       ///< referece to data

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
