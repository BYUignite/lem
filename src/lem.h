#pragma once

#include <vector>
#include <memory>
#include <tuple>
#include <random>

#include "data.h"
////////////////////////////////////////////////////////////////////////////////

class LEM {


    //////////////////// DATA MEMBERS //////////////////////

    public: 
        size_t                                 ngrd;        ///< number of grid cells
        double                                 Ldomain;     ///< domain length
        double                                 dx;          ///< dx = Ldomain / ngrd
        std::shared_ptr<data>                  ldata;       ///< lem data object (parent with child)

        std::uniform_real_distribution<double> rand01;      ///< random on [0,1]; call as rand01(MT);
        std::mt19937                           MT;          ///< Mersenne Twister random number generator

        double                                 eta;         ///< smallest eddy
        double                                 Li;          ///< largest eddy
        double                                 eddyRate;    ///< lambda * Ldomain

        double                                 time;        ///< current simulation time
        double                                 dtfactor;    ///< diffusive timestep size factor

        std::vector<double>                    xgrid;       ///< grid center locations

    //////////////////// MEMBER FUNCTIONS /////////////////

    private:
        void tripletMap(size_t istart, size_t ntm);
        std::tuple<size_t, size_t> sampleEddyLocationSize();
        double sampleEddyTime();
        void advanceTransportEquations(double dtAdvance);

    public:
        void solve(double trun);


    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
        LEM(double _Ldomain, double _Li, double _k, double _nu, 
            double _dtfactor, double _N_eta, double _C_lambda);

        ~LEM(){}
};
