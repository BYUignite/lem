# Using LEM with Docker

## Quick Start

1. Install [Docker](https://www.docker.com/get-started/) and make sure it is up and running.
2. Clone [LEM](https://github.com/BYUignite/lem) to the desired host folder.
3. Navigate to `path_to_lem/lem/docker/`.
4. Run `./launch_lem.sh`, which will:
   - Build an image containing LEM and its dependencies, reusing cached layers when possible.
   - Open a shell in the container's `run/` directory, ready to run the compiled executable.
5. Inside the container, run `./lem.x docker_example`. The code reads the host's `input/input.yaml`, and results are kept on the host in `lem/data/docker_example/`. Choose a new case name to retain earlier results; LEM replaces the output directory when a name is reused.
6. View and analyze results on the host. The image does not include Python plotting or analysis packages.
7. Run `exit` to close the container.

## How It Works

**Docker Setup:**

- This follows [BYUignite/Bones](https://github.com/BYUignite/Bones/blob/master/docker/Dockerfile): Ubuntu 24.04, Cantera 3.2 from the Cantera team's package repository, and code compiled when the image is built.
- Ubuntu provides yaml-cpp and the compiler. CMake 3.31.6 is installed in a separate Python environment because LEM requires CMake 3.30 or newer.
- Cantera's package supplies its runtime dependencies. Unlike Bones, LEM does not directly use SUNDIALS KINSOL, so no separate SUNDIALS source build is needed.
- LEM's source and executable are included in the image. The build copies the local checkout's standalone source instead of cloning a release tag, so it includes the exact source being built on this branch.
- The image selects the shared Cantera library explicitly without changing LEM's CMake configuration.

**File Sharing & Workflow:**

- The launcher mounts the host's `input/` directory read-only at `/app/lem/input` and its `data/` directory at `/app/lem/data`.
- Input edits on the host are immediately visible inside the container. Simulation outputs persist after it exits.
- The compiled code stays inside the image. Mounting the entire checkout over `/app/lem` would hide that executable.
- The launcher runs as your host UID/GID so output files remain owned by you on Linux. It removes the container when the command exits.
- Avoid simultaneous runs using the same case name in the same checkout.
- The launcher also works from the repository root as `./docker/launch_lem.sh`, or by its path from another directory.

**Building & Rebuilding:**

- LEM compiles during `docker build`, rather than at container startup. Source changes take effect after rebuilding the image; running the launcher does this automatically.
- Docker caches dependency installation separately from LEM source compilation. Changing source does not require reinstalling Cantera.
- A Dockerfile-specific ignore file limits the build context to standalone source, CMake configuration, and default input. Host build products, results, and OpenFOAM experiments are excluded.
- To rebuild without cached layers, run `docker build --no-cache -f docker/Dockerfile -t lem_img .` from the repository root.
- The older setup's host `build/docker/` directory and `run/lem.x` are no longer used by the launcher.

**Optional Commands & Settings:**

- To run a command directly from the repository root:

  ```sh
  ./docker/launch_lem.sh ./lem.x docker_example
  ```

- `BUILD_JOBS` controls image build parallelism (default 2). `LEM_DOCKER_IMAGE` changes the local image tag (default `lem_img`):

  ```sh
  BUILD_JOBS=4 LEM_DOCKER_IMAGE=lem_dev ./docker/launch_lem.sh
  ```

- Equivalent manual commands, from the repository root:

  ```sh
  docker build -f docker/Dockerfile -t lem_img .
  mkdir -p data
  docker run --rm -it --user "$(id -u):$(id -g)" --env HOME=/tmp \
    --mount "type=bind,source=$(pwd)/input,target=/app/lem/input,readonly" \
    --mount "type=bind,source=$(pwd)/data,target=/app/lem/data" lem_img
  ```

The image can also run without a source checkout. In that case its bundled default
input is used; mount a writable output directory at `/app/lem/data` to keep results.
The Ubuntu tag and package repositories can change over time. For reproducing a
particular study, retain the built image by its digest along with the LEM commit,
input settings, and results.
