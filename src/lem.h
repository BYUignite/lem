#pragma once

#include <vector>
#include <memory>
#include <tuple>
#include <random>
#include <string>

#include "data.h"
////////////////////////////////////////////////////////////////////////////////

class LEM {


    //////////////////// DATA MEMBERS //////////////////////

    public: 
        size_t                                 ngrd;        ///< number of grid cells
        double                                 Ldomain;     ///< domain length
        double                                 dx;          ///< dx = Ldomain / ngrd
        std::vector<std::shared_ptr<data>>     ldata;       ///< vector of shared pointers to lem data object

        std::uniform_real_distribution<double> rand01;      ///< random on [0,1]; call as rand01(MT);
        std::mt19937                           MT;          ///< Mersenne Twister random number generator

        double                                 eta;         ///< smallest eddy
        double                                 Li;          ///< largest eddy
        double                                 eddyRate;    ///< lambda * Ldomain

        double                                 time;        ///< current simulation time
        double                                 dtFactor;    ///< diffusive timestep size factor

        std::vector<double>                    xgrid;       ///< grid center locations

        std::string                            dataDir;     ///< output directory

    //////////////////// MEMBER FUNCTIONS /////////////////

    private:
        std::tuple<size_t, size_t> sampleEddyLocationSize();
        void   tripletMap(const size_t istart, const size_t ntm);
        double sampleEddyTime();
        void   advanceTransportEquations(const double dtAdvance, const double dtWrite);

    public:
        void solve(const double tRun, const double dtWrite);

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
        LEM(const double _Ldomain, const double _Li, const double _k, const double _nu, 
            const double _N_eta, const double _C_lambda, const double _dtfactor, const std::string _dataDir);

        ~LEM(){}
};
