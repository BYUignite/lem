@mainpage

<!-- #################################################################### -->

# Overview

[LEM] (Linear Eddy Model) is an open-source C++ implementation of the one-dimensional Linear Eddy Model for turbulent mixing and reacting flows.

<!-- TODO: Add citations (e.g., @cite Kerstein_1988) and expand the overview of LEM. -->

# Dependencies and Installation

LEM is designed for Linux-based systems, including macOS and the Linux subsystem for Windows.

## Required Software:
* CMake 3.30+
* C++17 compiler
* Cantera (for thermochemistry, transport, and reaction kinetics)
* yaml-cpp (for parsing input configuration files)

## Optional Software:
* Doxygen (for building documentation)
* Graphviz (for Doxygen graphs)

## Build and Installation Instructions:
1. Create and navigate to a top-level `build` directory: `mkdir build && cd build`
2. Configure CMake: `cmake ..` (or `cmake -DBUILD_DOCS=ON ..` to enable documentation)
3. Build LEM: `make`
4. Install the executable to `run/`: `make install`
5. Generate documentation (if `BUILD_DOCS=ON`): `make docs`

## CMake Configuration Variables

CMake configuration options can be modified by editing the top-level `CMakeLists.txt`, the `CMakeCache.txt` (generated in the `build` directory after running CMake once), or by specifying them on the command line during configuration:

```
cmake -DBUILD_DOCS=ON ..
```

The following project-specific CMake variables can be set by the user:

| CMake variable | Default | Description |
| -------------- | ------- | ----------- |
| `BUILD_DOCS`   | `OFF`   | Build LEM documentation with Doxygen |

# Running LEM

1. Navigate to the `run` directory: `cd ../run`
2. Execute the compiled binary with a case name argument: `./lem.x caseName`

User parameters are read from `../input/input.yaml`. Simulation results (and a copy of `input.yaml`) are written to `../data/caseName/`. Note that an existing case directory is replaced when its name is reused.

# Code Architecture

LEM consists of the following primary classes and components:
* `LEM`: Top-level driver class managing the grid, variables, eddy sampling, triplet mapping, operator-split transport/reaction advancement, and file output.
* `Grid`: 1D spatial grid representation storing cell sizes (`dx`), cell-center positions (`xpos`), and the parcel/cell permutation index array (`I`).
* `BC` / `BCT`: Boundary condition structure and enumeration (`Dirichlet`, `Neumann`, `Periodic`).
* `Thermo`: Helper class wrapping Cantera `ThermoPhase`, `Kinetics`, and `Transport` objects and providing two-stream mixture fraction, equilibrium, and complete combustion calculations.
* `Variable`: Base class for transported variables on the 1D LEM domain, with derived classes:
  * `Variable_scal`: Passive scalar transport (`VT::scal`).
  * `Variable_enth`: Enthalpy transport with unity or non-unity Lewis number (`VT::enth`).
  * `Variable_ygas`: Gas species mass fraction transport and reaction advancement (`VT::ygas`).
* `batchReactor`: Constant-pressure, adiabatic batch reactor integrator using Cantera's CVODE wrapper (`Cantera::FuncEval`).
* `regrid.cc`: Conservative grid regularization (projection to uniform grid conserving mass, internal energy, and species, followed by isentropic expansion/contraction to constant pressure).

## Examples and Usage

Documented examples and input configurations are available on the [Examples](pages/Examples.md) page.
