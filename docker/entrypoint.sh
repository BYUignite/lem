#!/bin/sh
set -eu

cd /app/lem
if [ ! -f CMakeLists.txt ]; then
    echo "Mount the LEM checkout at /app/lem, or use docker/launch_lem.sh." >&2
    exit 1
fi

# Keep the container's CMake cache separate from native builds.
# Cantera names its shared library cantera_shared; LEM's find_library(cantera)
# otherwise selects the static archive without its transitive dependencies.
cmake -S . -B build/docker -DCMAKE_BUILD_TYPE=Release -DBUILD_DOCS=OFF \
    -DCANTERA=/usr/local/lib/libcantera_shared.so
cmake --build build/docker --parallel "${BUILD_JOBS:-2}"
cmake --install build/docker

mkdir -p data
cd run
exec "$@"
