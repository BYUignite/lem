# Linear Eddy Model

## Build, run

Requires CMake 3.30 or newer, a C++17 compiler, Cantera, and yaml-cpp.

- `mkdir build`
- `cd build`
- `cmake ..`
- `make`
- `make install`
- `cd ../run`
- `./lem.x caseName`

The user parameters are read from `../input/input.yaml`. Simulation results are
written to `../data/caseName/`; an existing case directory is replaced when its
name is reused.
