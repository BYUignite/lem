# Model Description

<!-- TODO: Fill in the detailed mathematical and physical formulation of the Linear Eddy Model (LEM). -->

## Overview of the Linear Eddy Model

The Linear Eddy Model (LEM) is a stochastic one-dimensional model for turbulent reactive and non-reactive flows. It resolves all relevant length and time scales along a 1D line of sight by combining deterministic molecular diffusion and chemical reaction with stochastic rearrangement events ("triplet maps") that represent turbulent advection.

## Turbulent Advection and Triplet Mapping

<!-- TODO: Document the triplet map formulation, eddy size distribution f(l), eddy frequency parameter lambda, and Kolmogorov/integral length scale scaling (eta, Li, N_eta, C_lambda). -->

### Eddy Size Distribution and Rate

In LEM, the smallest eddy scale @f$\eta@f$ and total eddy event rate are determined from the integral length scale @f$L_i@f$, turbulent kinetic energy @f$k@f$, kinematic viscosity @f$\nu@f$, and model constants @f$N_\eta@f$ and @f$C_\lambda@f$:

@f[
u' = \sqrt{\frac{2}{3}k}, \quad Re = \frac{u' L_i}{\nu}, \quad \eta = N_\eta L_i Re^{-3/4}.
@f]

<!-- TODO: Add equations for eddy size PDF, CDF sampling, and triplet map permutation. -->

## Diffusive Transport and Chemistry

<!-- TODO: Document the 1D conservation equations for passive scalar, species mass fractions, and enthalpy (both unity Lewis number and mixture-averaged transport), Strang operator splitting, and batch reactor integration. -->

## Thermal Expansion and Regridding

<!-- TODO: Document the variable-density dilatation (dx update) and the conservative regridding procedure (see notes/simple_mixing.qmd and notes/regrid.qmd):
1. Constant-volume adiabatic projection onto a uniform grid conserving mass, internal energy, and species mass.
2. Isentropic expansion/contraction back to system pressure P. -->
