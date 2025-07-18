#pragma once

#include <memory>
#include <vector>
#include <string>

#include <iostream>

////////////////////////////////////////////////////////////////////////////////

class data {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        size_t                 ngrd;                 ///< number of grid points on domain
        std::vector<size_t>    I;                    ///< index array

        size_t                 nvars;                ///< number of transported variables
        bool                   squishyGrid = false;  ///< true when Lagangian dx changes during advancement

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:
        virtual void   advance_trn(double dt){}
        virtual void   advance_src(double dt){}
        virtual double get_dtmin(){ return 0; }           ///< minimum transport-based timestep size
        virtual void   writeDataFile(const std::string dataDir, 
                                     const double time, 
                                     const std::string prefix="data"){} ///< minimum transport-based timestep size
        virtual void setRhoDx(){};
        virtual void interpolateBackToUniformGrid(const std::vector<double> &xu){}

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
        data(){}
        data(const size_t _ngrd) : 
            ngrd(_ngrd), 
            I(std::vector<size_t>(ngrd)) {

            for(size_t i=0; i<ngrd; i++)
                I[i] = i;
         }
};
