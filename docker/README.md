# LEM with Docker

This follows the dependency-image and mounted-checkout workflow in
[BYUignite/hips](https://github.com/BYUignite/hips/tree/master/docker) and
[BYUignite/ignis](https://github.com/BYUignite/ignis/tree/master/docker).
It builds the standalone LEM code in this repository, including its chemistry
dependencies.

## Start

Install Docker Desktop (macOS/Windows) or Docker Engine (Linux), and start it.
From the repository root:

```sh
./docker/launch_lem.sh
```

The launcher also works from another directory. On the first launch Docker builds
an Alpine 3.22 image with CMake, a C++17 compiler, yaml-cpp 0.8.0, and Cantera 3.1.0.
Cantera builds its compatible bundled SUNDIALS dependency. Subsequent launches use
Docker's layer cache. The image supports native ARM64 and AMD64 builds without
forcing emulation.

The checkout is mounted at `/app/lem`. Each launch configures and incrementally
builds LEM in `build/docker/`, installs `run/lem.x`, and opens a shell in `run/`.
This keeps the CMake cache separate from native builds. Run a case there:

```sh
./lem.x docker_example
exit
```

The Docker build selects Cantera's shared library explicitly, so the existing
LEM CMake files do not need changes to link Cantera's dependencies.

The executable reads `input/input.yaml`; results persist on the host under
`data/docker_example/`. LEM replaces the output directory when a case name is
reused, so choose a new name when retaining earlier results. Source and input
edits on the host are immediately visible inside the container.

## Run commands directly

```sh
./docker/launch_lem.sh ./lem.x docker_example
./docker/launch_lem.sh sh -c 'pwd && ls -l ./lem.x'
```

Commands run from `/app/lem/run` after the build. To rebuild without leaving an
interactive shell:

```sh
cmake --build ../build/docker --parallel 2
cmake --install ../build/docker
```

The launcher runs as your host UID/GID so generated files remain owned by you on
Linux, and removes the container when the command exits. No fixed container name
is reserved. Avoid simultaneous builds or runs using the same case name in the
same checkout.

## Options and manual launch

`BUILD_JOBS` controls image and LEM build parallelism (default 2).
`LEM_DOCKER_IMAGE` changes the local image tag (default `lem_img`). For example:

```sh
BUILD_JOBS=4 LEM_DOCKER_IMAGE=lem_dev ./docker/launch_lem.sh
```

Equivalent manual commands, from the repository root:

```sh
docker build -t lem_img docker
docker run --rm -it --user "$(id -u):$(id -g)" --env HOME=/tmp \
  --mount "type=bind,source=$(pwd),target=/app/lem" lem_img
```

For a clean container build, remove `build/docker/` and launch again. To rebuild
the dependency image without cached layers, run
`docker build --no-cache -t lem_img docker`. The Docker build context is limited
to `docker/`; simulation data and the local OpenFOAM experiments are not copied
into the image.
