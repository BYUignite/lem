#pragma once

////////////////////////////////////////////////////////////////////////////////

struct BC {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        
        double lo = 0.0;        ///< lo bc value
        double hi = 1.0;        ///< hi bc value
        char   loType = 'd';    ///< 'd' or 'n' = Dirichlet or Neumann boundaries on left/lo
        char   hiType = 'd';    ///< 'd' or 'n' = Dirichlet or Neumann boundaries on right/hi
};
