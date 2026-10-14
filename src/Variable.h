#pragma once

#include <vector>
#include <string>
#include "BC.h"
#include "Grid.h"
#include "Thermo.h"

////////////////////////////////////////////////////////////////////////////////

class Variable {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
    
        std::string name;
        BC          bc;

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
        Variable(){}

        Variable(const std::string _name) : name(_name) {}

    //////////////////// MEMBER FUNCTIONS /////////////////

        virtual void   setRateTrn(const Grid &grd) {};
        virtual void   setRateTrn(const Grid &grd,
                                  const Variable &y,
                                  const std::vector<std::vector<double>> &jflx,
                                  Thermo &thrm) {}
        virtual std::vector<std::vector<double>>   setRateTrn(const Grid &grd,
                                                              const Variable &h,
                                                              Thermo &thrm) { return std::vector<std::vector<double>>(); }
        virtual void   advance(const Grid &grd, double dt) {};
        virtual double getData(const size_t i) const { return 0; };
        virtual double getData(const size_t igrd, const size_t ivar) const { return 0; };
        virtual const double* getDataPtr(const size_t igrd) const { return nullptr; };
        virtual double getRateTrn(const size_t i) const { return 0; };
        virtual double getRateTrn(const size_t igrd, const size_t ivar) const { return 0; };

};
