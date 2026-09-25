#pragma once

#include <memory>
#include <vector>
#include <string>

#include <iostream>

////////////////////////////////////////////////////////////////////////////////

class data {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        inline static size_t                            ngrd = 0;    ///< number of grid points on domain
        inline static double                            dx = 0.0;    ///< cell size (m)
        inline static std::vector<size_t>               I{};         ///< index array

        inline static size_t                            nvars = 0;   ///< number of transported variables
        inline static std::vector<std::vector<double>*> vars{};      ///< vector of pointers to transported variable data
        inline static std::vector<std::vector<double>*> rates_Trn{}; ///< vector of pointers to transported variable rates

        std::string name;                                            ///< data name

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:
        virtual void setRatesTrn(){};                     ///< tranport portion of variable rates
        virtual double get_dtmin(){ return 0; }           ///< minimum transport-based timestep size
        virtual void writeDataFile(const std::string dataDir, 
                                   const double time, 
                                   const std::string prefix="data"){} ///< minimum transport-based timestep size

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
        data(){}
        data(const size_t _ngrd, const double _dx) {
            ngrd = _ngrd;
            dx = _dx;
            I.resize(ngrd);

            for(size_t i=0; i<ngrd; i++)
                I[i] = i;
         }

};
