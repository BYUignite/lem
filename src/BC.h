#pragma once

#include <vector>

////////////////////////////////////////////////////////////////////////////////
/// @file BC.h
/// @brief Boundary condition types and data structures for LEM variables.
////////////////////////////////////////////////////////////////////////////////

/// @brief Enumeration of boundary condition types.
enum class BCT { D, N, P, size };         ///< Dirichlet, Neumann, Periodic

////////////////////////////////////////////////////////////////////////////////
/// @brief Struct storing boundary condition values and types for a variable.
///
/// TODO: Expand detailed description of boundary condition handling if needed.
////////////////////////////////////////////////////////////////////////////////

struct BC {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        
        std::vector<double> lo;      ///< lo/left bc value
        std::vector<double> hi;      ///< hi/right bc value
        BCT                 loType;  ///< lo/left boundary
        BCT                 hiType;  ///< hi/right boundary
};
