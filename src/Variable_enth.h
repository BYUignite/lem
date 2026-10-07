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

    double data;     ///< data for vector variables, like yi, soot moments

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

    public:
    
    Variable_enth(){}
    Variable_enth(const std::string _name, const size_t _ngrd);

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin( const Grid &grd) override;              ///< minimum transport-based timestep size (explicit euler stability)
    virtual void   setRateTrn(const Grid &grd) override;
    virtual void   advance(   const Grid &grd, double dt) override;
    virtual double getData(const size_t i) const override { return data[i]; };

    private: 
    std::vector<std::vector<double>> getFluxes(const Grid &grd,
                                               const Variable &y,
                                               const std::vector<std::vector<double>> &jflx,
                                               std::shared_ptr<Cantera::ThermoPhase> gas,
                                               std::shared_ptr<Cantera::Transport>   trn);
};
