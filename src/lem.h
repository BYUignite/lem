#pragma once

#include <vector>
#include <memory>
#include "cell.h"

////////////////////////////////////////////////////////////////////////////////

class LEM {


    //////////////////// DATA MEMBERS //////////////////////

    public: 

        size_t                             ngrd;        ///< number of grid cells
        double                             Ldomain;     ///< domain length
        std::vector<std::shared_ptr<cell>> cells;       ///< array of pointers to cells

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:

        void tripletMap(size_t istart, size_t ntm);

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
    
        LEM(size_t _ngrd, double _Ldomain);

        ~LEM(){}

};
