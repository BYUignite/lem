#pragma once

#include <vector>
#include <memory>
#include "cell.h"
#include <tuple>
#include <random>

////////////////////////////////////////////////////////////////////////////////

class LEM {


    //////////////////// DATA MEMBERS //////////////////////

    public: 

        size_t                                 ngrd;        ///< number of grid cells
        double                                 Ldomain;     ///< domain length
        double                                 dx;          ///< dx = Ldomain / ngrd
        std::vector<std::shared_ptr<cell>>     cells;       ///< array of pointers to cells

        std::uniform_real_distribution<double> rand01;      ///< random on [0,1]; call as rand01(MT);
        std::mt19937                           MT;          ///< Mersenne Twister random number generator

        double                                 eta;         ///< smallest eddy
        double                                 Li;          ///< largest eddy

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:

        void tripletMap(size_t istart, size_t ntm);
        std::tuple<size_t, size_t> sampleEddyLocationSize();
        double sampleEddyTime();


    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
    
        LEM(size_t _ngrd, double _Ldomain, double _eta, double _Li);

        ~LEM(){}

};
