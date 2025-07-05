#pragma once

#include <memory>
#include <vector>

////////////////////////////////////////////////////////////////////////////////

class cell {


    //////////////////// DATA MEMBERS //////////////////////

    public: 

        std::shared_ptr<cell> lo;      ///< pointer to lower neighbor
        std::shared_ptr<cell> hi;      ///< pointer to upper neighbor
        size_t                ime;     ///< index of cell "me" in the list along domain

        static inline double  dx;      ///< cell size
        static inline size_t  ncells;  ///< number of cells

        std::vector<double>   rates;   ///< rates of solved scalars

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:

        virtual void setSizes(){};
        virtual void setRates(){};

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 

};
