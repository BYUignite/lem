#include "batchReactor.h"

using namespace std;

///////////////////////////////////////////////////////////////////////////////
/// \brief Constructor for batchReactor.
/// 
/// Initializes a batch reactor object using Cantera solution for simulations.
/// 
/// \param cantSol A shared pointer to a Cantera solution object.
/// 
///////////////////////////////////////////////////////////////////////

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
/// \brief Simulates a reaction in the batch reactor.
/// 
/// \param h enthalpy of the reactor (J/kg)
/// \param y species mass fractions
/// \param tRun run time (s)
///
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
/// \brief Evaluates the reaction rates.
/// 
/// \param t Time.
/// \param vars Variables.
/// \param dvarsdt Derivatives of variables with respect to time.
/// \param not_used Unused parameter.
/////////////////////////////////////////////////////////////////////////////////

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
