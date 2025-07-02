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

        size_t                             ngrd;        ///< number of grid cells
        double                             Ldomain;     ///< domain length
        std::vector<std::shared_ptr<cell>> cells;       ///< array of pointers to cells

        std::uniform_real_distribution<double> rand01; ///< random on [0,1]; call as rand01(MT);
        std::mt19937                           MT;     ///< Mersenne Twister random number generator

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:

        void tripletMap(size_t istart, size_t ntm);
        std::tuple<size_t, size_t> sampleEddyLocationSize();
        double sampleEddyTime();


    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
    
        LEM(size_t _ngrd, double _Ldomain);

        ~LEM(){}

};
