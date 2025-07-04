#pragma once

#include "cell.h"

////////////////////////////////////////////////////////////////////////////////

class cell_scalar : public cell{


    //////////////////// DATA MEMBERS //////////////////////

    public: 

        double mixf;

    //////////////////// MEMBER FUNCTIONS /////////////////

    public:

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
    
        cell_scalar(){};
        cell_scalar(double _mixf) : mixf(_mixf) {};

};
