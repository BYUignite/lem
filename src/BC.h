#pragma once

#include <vector>

////////////////////////////////////////////////////////////////////////////////
/// @file BC.h
/// @brief Boundary condition types and data structures for LEM variables.
////////////////////////////////////////////////////////////////////////////////

/// @brief Boundary condition types supported by LEM variables.
enum class BCT { D, N, P, size };         ///< Dirichlet, Neumann, Periodic; `size` is a count sentinel.

////////////////////////////////////////////////////////////////////////////////
/// @brief Stores left and right boundary types and their associated values.
///
/// For Dirichlet conditions, values specify the boundary state. For Neumann
/// conditions, values specify the imposed face flux. Periodic conditions do
/// not use the value vectors. Vector-valued variables store one value per
/// component; scalar variables store a single value.
////////////////////////////////////////////////////////////////////////////////

struct BC {

    //////////////////// DATA MEMBERS //////////////////////

    public: 
        
        std::vector<double> lo;      ///< left boundary value or flux
        std::vector<double> hi;      ///< right boundary value or flux
        BCT                 loType;  ///< lo/left boundary
        BCT                 hiType;  ///< hi/right boundary
};
