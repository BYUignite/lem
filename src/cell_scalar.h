#pragma once

#include "cell.h"

////////////////////////////////////////////////////////////////////////////////

class cell_scalar : public cell {


    //////////////////// DATA MEMBERS //////////////////////

    public: 
        double mixf;
        static inline double mixf_bclo = 0.0;    ///< left boundary condition
        static inline double mixf_bchi = 1.0;    ///< right boundary condition
        static inline double D = 1.0;            ///< diffusivity (m2/s)

    private: 
        static inline std::vector<double> flux_mixf;

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:
        virtual void setSizes();
        virtual void setRates();

    private: 
        void setFlux();

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
    
        cell_scalar(){};
        cell_scalar(size_t _ime, double _mixf) : mixf(_mixf) {
            ime = _ime;
        } 

};
