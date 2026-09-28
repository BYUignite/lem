#pragma once

enum class BCT { D, N, P, size };         ///< Dirichlet, Neumann, Periodic

////////////////////////////////////////////////////////////////////////////////

struct BC {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        
        double lo = 0.0;        ///< lo/left bc value
        double hi = 1.0;        ///< hi/right bc value
        BCT    loType = BCT::D; ///< lo/left boundary
        BCT    hiType = BCT::D; ///< hi/right boundary
};
