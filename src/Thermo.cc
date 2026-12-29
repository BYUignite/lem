
#include "Thermo.h"
#include <cassert>
#include <iostream>
#include "yaml-cpp/yaml.h"

using namespace std;
using namespace Cantera;

///////////////////////////////////////////////////////////////////////////////
/// @brief Default constructor for Thermo, reading stream parameters from `../input/input.yaml`.
///////////////////////////////////////////////////////////////////////////////

Thermo::Thermo() {

    YAML::Node ifile = YAML::LoadFile("../input/input.yaml")["thermo"];
   
    auto sol = newSolution(ifile["mech"].as<string>());
    gas = sol->thermo();
    trn = sol->transport();
    kin = sol->kinetics();
    nsp = gas->nSpecies();
    P = ifile["P"].as<double>();

    //---------------

    T0 = ifile["T0"].as<double>();
    gas->setState_TPX(T0, P, ifile["X0"].as<string>());
    y0.resize(nsp); gas->getMassFractions(y0.data()); 
    h0 = gas->enthalpy_mass();

    //---------------

    T1 = ifile["T1"].as<double>();
    gas->setState_TPX(T1, P, ifile["X1"].as<string>());
    y1.resize(nsp); gas->getMassFractions(y1.data()); 
    h1 = gas->enthalpy_mass();

    //---------------

    gCHON.resize(4);
    gCHON[0] =  2.0/gas->atomicWeight(gas->elementIndex("C"));
    gCHON[1] =  0.5/gas->atomicWeight(gas->elementIndex("H"));
    gCHON[2] = -1.0/gas->atomicWeight(gas->elementIndex("O"));
    gCHON[3] =  0.0;

    //---------------- stoich mixf, beta

    setStoicMixf();

    getMixtureFraction(&y0[0], true);    // set beta0 and beta1
}

///////////////////////////////////////////////////////////////////////////////
/// @brief Parameterized constructor for Thermo.
///
/// @param mech @input Cantera mechanism file name.
/// @param _P   @input System pressure (Pa).
/// @param _T0  @input Temperature of stream 0 (K).
/// @param _T1  @input Temperature of stream 1 (K).
/// @param X0   @input Mole fraction composition string for stream 0.
/// @param X1   @input Mole fraction composition string for stream 1.
///////////////////////////////////////////////////////////////////////////////

Thermo::Thermo(std::string mech, double _P, double _T0, double _T1, 
                std::string X0, std::string X1) :
    P(_P),
    T0(_T0),
    T1(_T1) 
    {

    //-----------

    auto sol = newSolution(mech);
    gas = sol->thermo();
    trn = sol->transport();
    nsp = gas->nSpecies();
    
    //---------------

    gas->setState_TPX(T0, P, X0);
    y0.resize(nsp); gas->getMassFractions(y0.data()); 
    h0 = gas->enthalpy_mass();

    //---------------

    gas->setState_TPX(T1, P, X1);
    y1.resize(nsp); gas->getMassFractions(y1.data()); 
    h1 = gas->enthalpy_mass();

    //---------------

    gCHON.resize(4);
    gCHON[0] =  2.0/gas->atomicWeight(gas->elementIndex("C"));
    gCHON[1] =  0.5/gas->atomicWeight(gas->elementIndex("H"));
    gCHON[2] = -1.0/gas->atomicWeight(gas->elementIndex("O"));
    gCHON[3] =  0.0;

    //---------------- stoich mixf, beta

    setStoicMixf();

    getMixtureFraction(&y0[0], true);    // set beta0 and beta1

}

///////////////////////////////////////////////////////////////////////////////
/// @brief Computes the temperature, enthalpy, and composition of mixing among streams.
///
/// @param mixf @input Mixture fraction, defines elemental composition.
/// @param ymix @output Mass fractions of the unreacted mixture.
/// @param hmix @output Specific enthalpy of the unreacted mixture (J/kg).
/// @param Tmix @output Temperature of the unreacted mixture (K).
///////////////////////////////////////////////////////////////////////////////

void Thermo::getMixingState(const double mixf, vector<double> &ymix,
                             double &hmix, double &Tmix){

    hmix = h1*mixf + h0*(1.0-mixf);
    for(int k=0; k<nsp; k++)
        ymix[k] = y1[k]*mixf + y0[k]*(1.0-mixf);

    gas->setMassFractions( &ymix[0] );
    gas->setState_HP(hmix, P, 1.E-10);    // get temperature as Tadiabatic

    Tmix = gas->temperature();
}

///////////////////////////////////////////////////////////////////////////////
/// @brief Sets the gas state based on the mixture fraction.
///
/// @param mixf @input Mixture fraction, defines elemental composition.
///////////////////////////////////////////////////////////////////////////////

void Thermo::setGasMixingState(const double mixf){

    double hmix = h1*mixf + h0*(1.0-mixf);
    vector<double> ymix(nsp);
    for(int k=0; k<nsp; k++)
        ymix[k] = y1[k]*mixf + y0[k]*(1.0-mixf);

    gas->setMassFractions( ymix.data() );
    gas->setState_HP(hmix, P, 1.E-10);
}

///////////////////////////////////////////////////////////////////////////////
/// @brief Computes the temperature, enthalpy, and composition of equilibrium at the given mixf.
///
/// @param mixf @input Mixture fraction, defines elemental composition.
/// @param yeq  @output Equilibrium mass fractions.
/// @param heq  @output Equilibrium specific enthalpy (J/kg).
/// @param Teq  @output Equilibrium temperature (K).
///////////////////////////////////////////////////////////////////////////////

void Thermo::getEquilibrium_HP(const double mixf, vector<double> &yeq,
                                      double &heq, double &Teq){

    //---------- Compute the mixing mass fractions and enthalpy

    yeq.resize(nsp);
    for(int k=0; k<nsp; k++)
        yeq[k] = y1[k]*mixf + y0[k]*(1.0-mixf);
    heq = h1*mixf + h0*(1.0-mixf);

    gas->setMassFractions(yeq.data());
    gas->setState_HP(heq, P, 1.E-10);

    gas->equilibrate("HP");
    gas->getMassFractions(&yeq[0]);

    Teq = gas->temperature();

}

///////////////////////////////////////////////////////////////////////////////
/// @brief Computes the enthalpy and composition of equilibrium at the given mixf for a given T.
///
/// @param mixf @input Mixture fraction, defines elemental composition.
/// @param Teq  @input Specified equilibrium temperature (K).
/// @param yeq  @output Equilibrium mass fractions.
/// @param heq  @output Equilibrium specific enthalpy (J/kg).
///////////////////////////////////////////////////////////////////////////////

void Thermo::getEquilibrium_TP(const double mixf, double Teq, 
                                      vector<double> &yeq, double &heq ){

    //---------- Compute the mixing mass fractions and enthalpy

    yeq.resize(nsp);
    for(int k=0; k<nsp; k++)
        yeq[k] = y1[k]*mixf + y0[k]*(1.0-mixf);

    gas->setState_TPY(Teq, P, &yeq[0]);

    gas->equilibrate("TP");
    gas->getMassFractions(&yeq[0]);

    heq = gas->enthalpy_mass();

}

///////////////////////////////////////////////////////////////////////////////
/// @brief Computes the temperature, enthalpy, and composition of complete combustion at the given mixf.
///
/// Assumes nonpremixed fuel and oxidizer streams. The mechanism must include
/// the elements C, H, N, and O and species `H2O`, `N2`, and `O2`; `CO2` is used
/// when it is present in the mechanism.
///
/// @param mixf @input Mixture fraction, defines elemental composition.
/// @param ypcc @output Mass fractions of products of complete combustion.
/// @param hpcc @output Specific enthalpy of products of complete combustion (J/kg).
/// @param Tpcc @output Temperature of products of complete combustion (K).
///////////////////////////////////////////////////////////////////////////////

void Thermo::getProdOfCompleteComb(const double mixf, vector<double> &ypcc,
                                    double &hpcc, double &Tpcc){

    //---------- Compute the mixing mass fractions and enthalpy

    ypcc.resize(nsp);
    double d1 = 1.0-mixf;
    for(int k=0; k<nsp; k++) {
        ypcc[k] = y1[k]*mixf + y0[k]*d1;
    }
    hpcc = h1*mixf + h0*d1;

    //--------- Set gas and element indicicies

    int iC = gas->elementIndex("C");
    int iH = gas->elementIndex("H");
    //int iO = gas->elementIndex("O"); // !!!!!  currently unusedvariable
    int iN = gas->elementIndex("N");
    int iCO2 = gas->speciesIndex("CO2");
    int iH2O = gas->speciesIndex("H2O");
    int iN2  = gas->speciesIndex("N2");
    int iO2  = gas->speciesIndex("O2");

    //---------- Set ypcc as the mixing mole fractions: Take a basis of one mole:
    // now we are working in moles
    // elemM are moles of each element
    // when stoic:
    // CxHyNz   + (x+y/4)O2  ==>  (z/2)N2 + (x)CO2 + (y/2)H2O
    // otherwise:
    // CxHyNz   + (beta)O2   ==>  (z/2)N2 + (x)CO2 + (y/2)H2O
    // Note this allows fuels with nitrogen and oxygen

    gas->setMassFractions( &ypcc[0] );
    gas->getMoleFractions( &ypcc[0] );

    double nOnotFromO2  = 0.0;
    double nHnotFromH2O = 0.0;
    double nCnotFromCO2 = 0.0;
    vector<double> elemM = getElementMoles( &ypcc[0], nOnotFromO2,
            nHnotFromH2O, nCnotFromCO2 );

    double x    = elemM[iC];
    double y    = elemM[iH];
    double z    = elemM[iN];
    double beta = elemM[gas->elementIndex("O")] * 0.5;        // moles of O as O2

    //--------------------------------------------------------------------------

    if(mixf < mixfStoic) {                        // lean: burn all fuel, leftover O2

        for(int k=0; k<nsp; k++)
            ypcc[k] = 0.0;

        if(iCO2 > 0)                              // CO2 is not in the H2 mechs
            ypcc[iCO2] = x;
        ypcc[iH2O] = y*0.5;
        ypcc[iN2]  = z*0.5;
        ypcc[iO2]  = beta - (x+y/4.0);

    }
    else{                                         // rich: burn all O2, leftover fuel

        //double eta = beta/(x+y/4.0); // extent of reaction
        double eta = (beta-nOnotFromO2/2)/(x+y/4-nOnotFromO2/2); // extent of reaction
        if(eta > 1.0)
            cout << endl << "eta > 1.0" << endl;
        d1 = 1.0-eta;                            // fraction of fuel unburnt

        for(int k=0; k<nsp; k++)
            ypcc[k] *= d1;                       // initialize everything then correct
        if(iCO2 > 0)                             // CO2 is not in the H2 mechs
            ypcc[iCO2] = (x-nCnotFromCO2) + nCnotFromCO2*eta;       // init + formed
        ypcc[iH2O] = (y-nHnotFromH2O)*0.5 + nHnotFromH2O*0.5*eta;   // init + formed
        ypcc[iN2]  = z*0.5;
        ypcc[iO2]  = 0.0;

    }

    //--------------------------------------------------------------------------

    double sum = 0.0;                       // normalize moles
    for(int k=0; k<nsp; k++)
        sum += ypcc[k];
    assert(sum != 0.0);
    for(int k=0; k<nsp; k++)
        ypcc[k] /= sum;
    gas->setMoleFractions( &ypcc[0] );      // set mole fractions
    gas->getMassFractions( &ypcc[0] );      // set ypcc as mass fractions


    //--------------------------------------------------------------------------

    gas->setState_HP(hpcc, P, 1.E-10);    // get temperature as Tadiabatic
    //gas->setState_HP(hpcc, P);    // get temperature as Tadiabatic
    Tpcc = gas->temperature();

}

///////////////////////////////////////////////////////////////////////////////
/// @brief Sets the stoichiometric mixture fraction using Bilger's definition.
///////////////////////////////////////////////////////////////////////////////

void Thermo::setStoicMixf() {

    vector<double> x_c(nsp,0.0);

    double mc0, mc1, mo0, mo1, mh0, mh1;

    vector<double> elemMassFrac0 = setElementMassFracs(&y0[0]);
    vector<double> elemMassFrac1 = setElementMassFracs(&y1[0]);

    mc0 = elemMassFrac0[gas->elementIndex("C")]/
        gas->atomicWeight(gas->elementIndex("C"));
    mc1 = elemMassFrac1[gas->elementIndex("C")]/
        gas->atomicWeight(gas->elementIndex("C"));
    mh0 = elemMassFrac0[gas->elementIndex("H")]/
        gas->atomicWeight(gas->elementIndex("H"));
    mh1 = elemMassFrac1[gas->elementIndex("H")]/
        gas->atomicWeight(gas->elementIndex("H"));
    mo0 = elemMassFrac0[gas->elementIndex("O")]/
        gas->atomicWeight(gas->elementIndex("O"));
    mo1 = elemMassFrac1[gas->elementIndex("O")]/
        gas->atomicWeight(gas->elementIndex("O"));

    mixfStoic = (2.0*mc0 + 0.5*mh0 - mo0) /
        (mo1-mo0 + 2.0*(mc0-mc1) + 0.5*(mh0-mh1));

}

///////////////////////////////////////////////////////////////////////////////
/// @brief Sets the elements to have the correct mass fractions based on the specified array.
///
/// @param y @input Mass fraction array to use to get corresponding element fractions.
/// @return Vector of element mass fractions.
///////////////////////////////////////////////////////////////////////////////

vector<double> Thermo::setElementMassFracs(const double *y) {

    vector<double> elemMassFrac(gas->nElements(), 0.0);
    gas->setMassFractions( &y[0] );
    for(int k=0; k<gas->nElements(); k++)
        elemMassFrac[k] = gas->elementalMassFraction(k);
    return elemMassFrac;
}

///////////////////////////////////////////////////////////////////////////////
/// @brief Gets the amount of moles for each element.
///
/// @param x            @input Pointer to vector of species mole fractions.
/// @param nOnotFromO2  @output Number of moles of oxygen not from O2 (oxygen in the base fuel).
/// @param nHnotFromH2O @output Number of moles of hydrogen not from H2O.
/// @param nCnotFromCO2 @output Number of moles of carbon not from CO2.
/// @return Vector of element moles.
///////////////////////////////////////////////////////////////////////////////

vector<double> Thermo::getElementMoles(const double *x,
                                        double &nOnotFromO2,
                                        double &nHnotFromH2O,
                                        double &nCnotFromCO2) {

    nOnotFromO2  = 0.0;
    nHnotFromH2O = 0.0;
    nCnotFromCO2 = 0.0;

    vector<double> elemM(gas->nElements(), 0.0);
    int iO2  = gas->speciesIndex("O2");
    int iO   = gas->elementIndex("O");
    int iCO2 = gas->speciesIndex("CO2");
    int iC   = gas->elementIndex("C");
    int iH2O = gas->speciesIndex("H2O");
    int iH   = gas->elementIndex("H");

    for(int k=0; k<nsp; k++) {
        vector<double> xx(nsp, 0.0);
        xx[k] = 1.0;
        gas->setMoleFractions(&xx[0]);
        for(int m=0; m<gas->nElements(); m++)
            elemM[m] += x[k] * gas->elementalMoleFraction(m);
        if(k != iO2)  nOnotFromO2  += gas->elementalMoleFraction(iO) * x[k];
        if(k != iCO2) nCnotFromCO2 += gas->elementalMoleFraction(iC) * x[k];
        if(k != iH2O) nHnotFromH2O += gas->elementalMoleFraction(iH) * x[k];
    }
    return elemM;
}

///////////////////////////////////////////////////////////////////////////////
/// @brief Computes the mixture fraction from the mass fractions using Bilger's definition.
///
/// Set `doBeta01=true` to initialize or refresh members `beta0` and `beta1`
/// from the configured stream compositions. Calls with the default `false`
/// value reuse those member values and compute the mixture fraction for `y`.
/// 
/// @param y        @input Vector of species mass fractions.
/// @param doBeta01 @input Whether to initialize or refresh stream endpoint values `beta0`, `beta1`.
/// @return Mixture fraction.
///////////////////////////////////////////////////////////////////////////////


double Thermo::getMixtureFraction(const double *y, const bool doBeta01) {

    vector<double> elemMF;
    double         beta;

    elemMF = setElementMassFracs(y);
    beta   = gCHON[0] * elemMF[gas->elementIndex("C")] +
             gCHON[1] * elemMF[gas->elementIndex("H")] +
             gCHON[2] * elemMF[gas->elementIndex("O")] +
             gCHON[3] * elemMF[gas->elementIndex("N")];

    if(doBeta01) {
        elemMF = setElementMassFracs(&y0[0]);
        beta0  = gCHON[0] * elemMF[gas->elementIndex("C")] +
                 gCHON[1] * elemMF[gas->elementIndex("H")] +
                 gCHON[2] * elemMF[gas->elementIndex("O")] +
                 gCHON[3] * elemMF[gas->elementIndex("N")];

        elemMF = setElementMassFracs(&y1[0]);
        beta1  = gCHON[0] * elemMF[gas->elementIndex("C")] +
                 gCHON[1] * elemMF[gas->elementIndex("H")] +
                 gCHON[2] * elemMF[gas->elementIndex("O")] +
                 gCHON[3] * elemMF[gas->elementIndex("N")];
    }

    if( beta1-beta0 == 0 )
        return 0.0;            // to avoid division by zero
    else
        return (beta - beta0)/(beta1 - beta0);

}

