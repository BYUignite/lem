#pragma once

#include "Variable.h"
#include "Grid.h"
#include "yaml-cpp/yaml.h"

#include "cantera/core.h"

#include <vector>
#include <string>
#include <memory>

////////////////////////////////////////////////////////////////////////////////

class Variable_ygas : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

    size_t                           nsp;      ///< number of species

    private: 

    std::vector<std::vector<double>> data;     ///< data for vector variables, like yi, soot moments
    double                           Dref;     ///< reference thermal diffusity (for computeing stable timestep)

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

    public:
    
    Variable_ygas(){}
    Variable_ygas(const std::string _name, const size_t _ngrd, const size_t _nvar,
                  std::shared_ptr<Cantera::ThermoPhase> gas);

    //////////////////// MEMBER FUNCTIONS /////////////////

    virtual double get_dtmin( const Grid &grd) override;              ///< minimum transport-based timestep size (explicit euler stability)
    virtual void   setRateTrn(const Grid &grd) override;
    virtual void   advance(   const Grid &grd, double dt) override;
    virtual double getData(   const size_t igrd, const size_t ivar) const override { 
        return data[igrd][ivar]; 
    };

    private: 
    std::vector<std::vector<double>> getFluxes(const Grid &grd,
                                               const Variable &h,
                                               std::shared_ptr<Cantera::ThermoPhase> gas,
                                               std::shared_ptr<Cantera::Transport>   trn);
};
