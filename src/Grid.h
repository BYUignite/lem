#pragma once

#include <vector>

////////////////////////////////////////////////////////////////////////////////
/// @file Grid.h
/// @brief 1D spatial grid representation for the Linear Eddy Model.
////////////////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////////////////
/// @brief Class representing the 1D spatial grid for LEM simulations.
///
/// Stores grid cell sizes, cell-center coordinates, and the permutation index
/// array `I` used for triplet mapping.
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

        /// @brief Default constructor.
        Grid(){}

        ////////////////////////////////////////////////////////////////////////
        /// @brief Constructs a uniform 1D grid with the specified number of cells and domain length.
        ///
        /// @param _ngrd    @input Number of grid points on the domain.
        /// @param _Ldomain @input Physical length of the domain (m).
        ////////////////////////////////////////////////////////////////////////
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
