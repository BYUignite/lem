#pragma once

#include "cantera/core.h"

#include <memory>
#include <vector>
#include <string>

////////////////////////////////////////////////////////////////////////////////
/// @file Thermo.h
/// @brief Thermochemistry, transport, and two-stream mixture fraction helper class.
////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////
/// @brief Helper class for treating two-stream systems of nominally fuel and oxidizer.
///
/// Holds pointers to Cantera `ThermoPhase`, `Kinetics`, and `Transport` objects
/// and implements mixture fraction, mixing state, equilibrium, and complete
/// combustion state calculations.
////////////////////////////////////////////////////////////////////////////////

class Thermo {

    public:

    //////////////////// DATA MEMBERS //////////////////////

        std::shared_ptr<Cantera::ThermoPhase> gas; ///< Cantera thermochemistry object
        std::shared_ptr<Cantera::Kinetics>    kin; ///< Cantera kinetics object
        std::shared_ptr<Cantera::Transport>   trn; ///< Cantera transport object

        int                 nsp;             ///< number of species in the gas mechanism
        double              P;               ///< pressure (Pa)
        double              T0;              ///< stream mixf=0 temperature (K)
        double              T1;              ///< stream mixf=1 temperature (K)
        double              h0;              ///< stream mixf=0 enthalpy (J/kg)
        double              h1;              ///< stream mixf=1 enthalpy (J/kg)
        std::vector<double> y0;              ///< stream mixf=0 composition vector
        std::vector<double> y1;              ///< stream mixf=1 composition vector

        double              mixfStoic;       ///< stoichiometric mixture fraction

                                             /// @fun{\text{mixf} = \frac{\beta-\beta_0}{\beta_1-\beta_0}}
        double              beta0;           ///< Bilger scalar for stream 0, used to normalize mixture fraction
                                             /// @fun{\text{mixf} = \frac{\beta-\beta_0}{\beta_1-\beta_0}}
        double              beta1;           ///< Bilger scalar for stream 1, used to normalize mixture fraction

        std::vector<double> gCHON;           ///< gammas, as in beta = sum_i (y_i*gamma_i)

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////

        Thermo();

        Thermo(std::string mech, double _P, double _T0, double _T1, 
                std::string X0, std::string X1);

        ~Thermo(){}

    //////////////////// MEMBER FUNCTIONS /////////////////

        void getProdOfCompleteComb(const double mixf,
                                   std::vector<double> &ypcc,
                                   double &hpcc,
                                   double &Tpcc);

        void getEquilibrium_HP(const double mixf,
                                     std::vector<double> &yeq,
                                     double &heq,
                                     double &Teq);

        void getEquilibrium_TP(const double mixf,
                                     double Teq,
                                     std::vector<double> &yeq,
                                     double &heq);

        void getMixingState(const double mixf,
                            std::vector<double> &ymix,
                            double &hmix,
                            double &Tmix);

        void setGasMixingState(const double mixf);

        double getMixtureFraction(const double *y,
                                  const bool doBeta01=false);

    private:

        void setStoicMixf();
        std::vector<double> setElementMassFracs(const double *y);
        std::vector<double> getElementMoles(const double *x,
                                            double &nOnotFromO2,
                                            double &nHnotFromH2O,
                                            double &nCnotFromCO2);
};
