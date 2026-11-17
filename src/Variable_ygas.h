#pragma once

#include "Variable.h"
#include "Grid.h"
#include "batchReactor.h"
#include "yaml-cpp/yaml.h"
#include "Thermo.h"

#include "cantera/core.h"

#include <vector>
#include <string>
#include <memory>

////////////////////////////////////////////////////////////////////////////////
/// @file Variable_ygas.h
/// @brief Gas-phase species mass fraction variable class for LEM.
////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////
/// @brief Class implementing transported and reacting gas species mass fractions (`VT::ygas`).
///
/// Supports unity Lewis number and mixture-averaged diffusive transport as well
/// as chemical reaction integration via `batchReactor`.
////////////////////////////////////////////////////////////////////////////////

class Variable_ygas : public Variable {

    //////////////////// DATA MEMBERS //////////////////////

        size_t                           nsp;      ///< number of species

    private: 

        std::vector<std::vector<double>> data;     ///< data for vector variables, like yi, soot moments
        std::vector<std::vector<double>> rateTrn;  ///< transport rate
        std::vector<std::vector<double>> &y;       ///< reference to data

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

    public:
    
        Variable_ygas() : y(data) {}
        Variable_ygas(const std::string _name, const size_t _ngrd, 
                      const Thermo &thrm);

    //////////////////// MEMBER FUNCTIONS /////////////////

        virtual std::vector<std::vector<double>> setRateTrn(const Grid &grd, const Variable &h, Thermo &thrm) override;
        virtual void advanceTrn( const Grid &grd, double dt) override;
        virtual void advanceRxn( const Grid &grd, double dt, batchReactor &brxr, Variable &h, double P) override;
        virtual double getData(  const size_t igrd, const size_t ivar) const override { 
            return data[igrd][ivar]; 
        }
        virtual void setData(  const size_t igrd, const size_t ivar, const double value) override { 
            data[igrd][ivar] = value; 
        }
        virtual const double* getDataPtr(const size_t igrd) const override {
            return data[igrd].data();
        }
        virtual double* getDataPtr(const size_t igrd) override {
            return data[igrd].data();
        }
        virtual double getRateTrn(const size_t igrd, const size_t ivar) const override {
            return rateTrn[igrd][ivar];
        }

    private: 

        std::vector<std::vector<double>> getFluxes(const Grid &grd,
                                                   const Variable &h,
                                                   Thermo &thrm);
        std::vector<std::vector<double>> getFluxes_unityLe(const Grid &grd,
                                                           const Variable &h,
                                                           Thermo &thrm);
};
