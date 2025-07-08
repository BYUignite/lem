#pragma once

#include <memory>
#include <vector>

#include <iostream>

////////////////////////////////////////////////////////////////////////////////

class data {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        size_t                            ngrd;      ///< number of grid points on domain
        double                            dx;        ///< cell size (m)
        std::vector<size_t>               I;         ///< index array

        size_t                            nvars;     ///< number of transported variables
        std::vector<std::vector<double>*> vars;      ///< vector of pointers to transported variable data
        std::vector<std::vector<double>*> rates_Trn; ///< vector of pointers to transported variable rates

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:
        virtual void setRatesTrn(){};           ///< tranport portion of variable rates
        virtual double get_dtmin(){ return 0; } ///< minimum transport-based timestep size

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
