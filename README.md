# Linear Eddy Model

## Directory Structure

* `src/`: Contains the standalone LEM source code.
* `input/`: Contains the simulation settings in `input.yaml`.
* `build/`: Created when compiling the code; Docker builds compile inside the image.
* `run/`: Contains the compiled `lem.x` executable. Run simulations from this directory.
* `data/`: Contains simulation output in a subfolder for each case name.
* `docker/`: Contains the Dockerfile and a shell script to easily use LEM with Docker. See [Using LEM with Docker](docker/README.md) for instructions.
