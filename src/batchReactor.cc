#include "batchReactor.h"

using namespace std;

///////////////////////////////////////////////////////////////////////////////
/// @brief Constructor for batchReactor.
/// 
/// Initializes a batch reactor object using Cantera thermochemistry and kinetics objects.
/// 
/// @param _gas @input Shared pointer to a Cantera ThermoPhase object.
/// @param _kin @input Shared pointer to a Cantera Kinetics object.
///////////////////////////////////////////////////////////////////////////////

batchReactor::batchReactor(shared_ptr<Cantera::ThermoPhase> _gas,
                           shared_ptr<Cantera::Kinetics>    _kin) : 
    gas(_gas), kin(_kin) {

    nvar = gas->nSpecies();

    integrator.reset(Cantera::newIntegrator("CVODE"));        // Use reset() instead of make_unique
    integrator->setTolerances(1E-4, 1E-10);                   // Set tolerances for CVODE
    integrator->setMaxSteps(5000);                            // Set maximum number of steps
    integrator->initialize(0.0, *this);                       // Initialize the integrator
}

///////////////////////////////////////////////////////////////////////////////
/// @brief Simulates a constant-pressure, adiabatic reaction in the batch reactor.
/// 
/// @param h    @input Specific enthalpy of the reactor (J/kg).
/// @param P    @input Pressure of the reactor (Pa).
/// @param y    @inout Vector of species mass fractions.
/// @param tRun @input Integration time duration (s).
///////////////////////////////////////////////////////////////////////////////

void batchReactor::react(double h, double P, std::vector<double> &y, const double tRun) {

    gas->setMassFractions(&y[0]);
    gas->setState_HP(h, gas->pressure());

    h_fixed = h;
    P_fixed = P;

    integrator->reinitialize(0.0, *this);

    integrator->integrate(tRun);

    //--------------- recover the solution

    double *solution = integrator->solution();
    for (int k = 0; k < nvar; k++)
        y[k] = solution[k];
}

///////////////////////////////////////////////////////////////////////////////
/// @brief Evaluates the species mass fraction ODE right-hand side (`dY/dt`) for CVODE.
/// 
/// @param t        @input Current integration time (s).
/// @param vars     @input Array of current species mass fractions.
/// @param dvarsdt  @output Array of time derivatives of species mass fractions (1/s).
/// @param not_used @input Unused sensitivity parameter array required by `Cantera::FuncEval`.
///////////////////////////////////////////////////////////////////////////////

void batchReactor::eval(double t, double *vars, double *dvarsdt, double *not_used) {
    // Set mass fractions and state
    gas->setMassFractions_NoNorm(vars);
    gas->setState_HP(h_fixed, P_fixed);

    // Calculate density and reaction rates
    double rho = gas->density();
    vector<double> rr(gas->nSpecies());
    kin->getNetProductionRates(&rr[0]);
    for (size_t k = 0; k < gas->nSpecies(); k++)
        dvarsdt[k] = rr[k] * gas->molecularWeight(k) / rho;
}
