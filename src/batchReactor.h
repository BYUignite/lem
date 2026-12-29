#pragma once

#include "cantera/core.h"
#include "cantera/numerics/Integrator.h"

#include <memory>
#include <vector>

////////////////////////////////////////////////////////////////////////////////
/// @file batchReactor.h
/// @brief Adiabatic constant-pressure batch reactor integrator using Cantera and CVODE.
////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////
///
/// Integrates species mass fraction ODEs at fixed specific enthalpy and pressure
/// using Cantera's CVODE wrapper.
////////////////////////////////////////////////////////////////////////////////

class batchReactor : public Cantera::FuncEval {

////////////////////////////// DATA MEMBERS /////////////////////////////

protected:

    std::unique_ptr<Cantera::Integrator>  integrator;   ///< Cantera cvode wrapper

    std::shared_ptr<Cantera::ThermoPhase> gas;          ///< Cantera thermo object
    std::shared_ptr<Cantera::Kinetics>    kin;          ///< Cantera kinetics object

    int                                   nvar;         ///< number of variables/equations solved

    double                                h_fixed;      ///< adiabatic h during integrate
    double                                P_fixed;      ///< pressure during integrate
    
public:
    double                                temperature;  ///< temperature during integrate
    double                                rho;          ///< density during integrate

/////////////////////////////// MEMBER FUNCTIONS//////////////////////////////////////////

public:

    batchReactor(std::shared_ptr<Cantera::ThermoPhase> _gas,
                 std::shared_ptr<Cantera::Kinetics>    _kin);

    virtual ~batchReactor() {}

    virtual void react(double h, double P, std::vector<double> &y, const double tRun);

    void eval(double t, double *vars, double *dvarsdt, double *not_used);  // rhsf: dydt = rhsf

    size_t neq() const { return nvar; }                                    // Called by Cantera

    void getState(double* y) { gas->getMassFractions(y); }                 // Called by cantera to set y
};
