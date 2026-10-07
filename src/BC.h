#pragma once

#include <vector>

enum class BCT { D, N, P, size };         ///< Dirichlet, Neumann, Periodic

////////////////////////////////////////////////////////////////////////////////

struct BC {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        
        std::vector<double> lo;      ///< lo/left bc value
        std::vector<double> hi;      ///< hi/right bc value
        BCT                 loType;  ///< lo/left boundary
        BCT                 hiType;  ///< hi/right boundary
};
