#pragma once

#include <vector>
#include <string>
#include <memory>
#include "BC.h"
#include "Grid.h"
#include "Thermo.h"
#include "batchReactor.h"

////////////////////////////////////////////////////////////////////////////////
/// @file Variable.h
/// @brief Base class for transported variables in LEM.
////////////////////////////////////////////////////////////////////////////////

/// @brief Enumeration of variable types.
enum class VT { scal, enth, ygas, size };         ///< Scalar, Enthalpy, Gas species

////////////////////////////////////////////////////////////////////////////////
/// @brief Base class for transported variables on the 1D LEM grid.
///
/// Provides the common interface implemented by the scalar, enthalpy, and
/// species variable classes.
////////////////////////////////////////////////////////////////////////////////

class Variable {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
    
        std::string name;              ///< variable name
        BC          bc;                ///< boundary conditions used by the variable
        VT          vt;                ///< variable type identifier
        bool        unityLe = false;   ///< whether transport assumes a unity Lewis number

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
        Variable(){}

        Variable(const std::string _name) : name(_name) {}

    //////////////////// MEMBER FUNCTIONS /////////////////

        virtual void   setRateTrn(const Grid &grd) {};
        virtual void   setRateTrn(const Grid &grd,
                                  const Variable &y,
                                  const std::vector<std::vector<double>> &jflx,
                                  Thermo &thrm) {}
        virtual std::vector<std::vector<double>> 
                       setRateTrn(const Grid &grd,
                                  const Variable &h,
                                  Thermo &thrm) { return std::vector<std::vector<double>>(); }
        virtual void   advanceTrn(const Grid &grd, double dt) {}
        virtual void   advanceRxn( const Grid &grd, double dt, batchReactor &brxr, Variable &h, double P) {}
        virtual double getData(const size_t i) const { return 0; }
        virtual double getData(const size_t igrd, const size_t ivar) const { return 0; }
        virtual void   setData(const size_t igrd, const size_t ivar, const double value) {};
        virtual void   setData(const size_t i, const double value) {};
        virtual const double* getDataPtr(const size_t igrd) const { return nullptr; }
        virtual double* getDataPtr(const size_t igrd) { return nullptr; }
        virtual double getRateTrn(const size_t i) const { return 0; }
        virtual double getRateTrn(const size_t igrd, const size_t ivar) const { return 0; }
};
