#pragma once

#include <memory>
#include <vector>

////////////////////////////////////////////////////////////////////////////////

class data {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        size_t               ngrd;    ///< number of grid points on domain
        double               dx;      ///< cell size (m)
        std::vector<size_t>  I;       ///< index array

        std::vector<double>  rates;   ///< rates of solved variables (size: ngrd*nvars)

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:
        virtual void setRates(){};

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
        data(){}
        data(size_t _ngrd, double _dx) : ngrd(_ngrd), 
                                         dx(_dx), 
                                         I(std::vector<size_t>(ngrd)) {
            for(size_t i=0; i<ngrd; i++)
                I[i] = i;
    }

};
