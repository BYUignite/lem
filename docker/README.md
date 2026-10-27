# Using LEM with Docker

## Quick Start

1. Install [Docker](https://www.docker.com/get-started/) and make sure it is up and running.
2. Clone [LEM](https://github.com/BYUignite/lem) to the desired host folder.
3. Navigate to `path_to_lem/lem/docker/`.
4. Run `./launch_lem.sh`, which will:
   - Build the Docker dependency image if it has not been built yet or the Dockerfile has changed.
   - Configure and incrementally build LEM.
   - Open a shell in the container's `run/` directory, ready to run the executable.
5. Inside the container, run `./lem.x docker_example` to verify the setup. The code reads `input/input.yaml`, and data is kept on the host in `lem/data/docker_example/`. Choose a new case name to retain earlier results; LEM replaces the output directory when a name is reused.
6. View and analyze results on the host. The container includes the C++ build dependencies but does not include Python plotting or analysis packages.
7. Run `exit` to close the container.

## How It Works

**Docker Setup:**

- The `launch_lem.sh` script initializes the Docker setup and can be used to enter the container at any time. It also works from the repository root as `./docker/launch_lem.sh`, or by its path from another directory.
- The container provides the complete build environment for standalone LEM: Alpine 3.22, CMake, a C++17 compiler, yaml-cpp 0.8.0, and Cantera 3.1.0 with its compatible bundled SUNDIALS dependency.
- Builds use the host's native ARM64 or AMD64 architecture without forcing emulation.

**File Sharing & Workflow:**

- All LEM files, including source, input, and output, are shared between the host and container through a bind mount at `/app/lem`.
- Source and input changes on the host are immediately visible in the container.
- Data processing and analysis should be done on the host.
- The container runs as your host UID/GID so generated files remain owned by you on Linux. It is removed when you exit; files in the mounted checkout persist.
- Avoid simultaneous builds or runs using the same case name in the same checkout.

**Building & Rebuilding:**

- LEM configures and incrementally builds on every launch through `launch_lem.sh`; unchanged source files do not need recompilation.
- Docker reuses cached dependency layers. If the Dockerfile is modified, running `launch_lem.sh` updates the image with those changes.
- Docker builds use `build/docker/` to keep their CMake cache separate from native builds, and install the executable to `run/lem.x`.
- The build explicitly selects Cantera's shared library so LEM's existing CMake files can link its dependencies without modification.
- **When source code is modified:** Relaunch the container, or run these commands from its `run/` directory:

  ```sh
  cmake --build ../build/docker --parallel 2
  cmake --install ../build/docker
  ```

- For a clean LEM build, remove `build/docker/` and launch again. To rebuild the dependency image without cached layers, run `docker build --no-cache -t lem_img docker` from the repository root.
- The Docker build context is limited to `docker/`; simulation data and local OpenFOAM experiments are not copied into the image.

**Optional Commands & Settings:**

- To run a command directly from the repository root:

  ```sh
  ./docker/launch_lem.sh ./lem.x docker_example
  ```

- `BUILD_JOBS` controls image and LEM build parallelism (default 2). `LEM_DOCKER_IMAGE` changes the local image tag (default `lem_img`):

  ```sh
  BUILD_JOBS=4 LEM_DOCKER_IMAGE=lem_dev ./docker/launch_lem.sh
  ```

- Equivalent manual commands, from the repository root:

  ```sh
  docker build -t lem_img docker
  docker run --rm -it --user "$(id -u):$(id -g)" --env HOME=/tmp \
    --mount "type=bind,source=$(pwd),target=/app/lem" lem_img
  ```
