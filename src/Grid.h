#pragma once

#include <vector>

////////////////////////////////////////////////////////////////////////////////

class Grid {

    //////////////////// DATA MEMBERS

    public: 

        size_t                ngrd;        ///< number of grid points on domain
        double                Ldomain;     ///< domain length (m)
        std::vector<double>   dx;          ///< cell size (m)
        std::vector<size_t>   I;           ///< index array
        std::vector<double>   xpos;        ///< grid cell center positions

    //////////////////// CONSTRUCTOR FUNCTIONS

        Grid(){}

        Grid(const size_t _ngrd, const double _Ldomain) :
            ngrd(_ngrd),
            Ldomain(_Ldomain),
            dx(std::vector<double>(_ngrd, _Ldomain/_ngrd)),
            I(std::vector<size_t>(_ngrd)),
            xpos(std::vector<double>(_ngrd)) {

            //------------

            I[0] = 0;
            xpos[0] = dx[0]*0.5;
            for(size_t i=1; i<ngrd; i++) {
                I[i] = i;
                xpos[i] = (i==0 ? 0.5*dx[0] : xpos[i-1] + 0.5*(dx[i-1]+dx[i]));
            }
        }
};
