#pragma once

////////////////////////////////////////////////////////////////////////////////

class cell {


    //////////////////// DATA MEMBERS //////////////////////

    public: 

        double xgrd;
        double mixf;


    //////////////////// MEMBER FUNCTIONS /////////////////

    public:

    //////////////////// CONSTRUCTOR FUNCTIONS /////////////////
    
    public: 
    
        cell(){};
        cell(double _xgrd, double _mixf) : xgrd(_xgrd), mixf(_mixf) {};

         ~cell(){}

};
