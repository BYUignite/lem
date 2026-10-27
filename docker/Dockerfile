# Build from the repository root: docker build -f docker/Dockerfile -t lem_img .
# Ubuntu and packaged Cantera follow BYUignite/Bones/docker/Dockerfile.
FROM ubuntu:24.04

ARG BUILD_JOBS=2

RUN apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        ca-certificates software-properties-common \
        make g++ pkg-config libyaml-cpp-dev libfmt-dev \
        python3-venv \
    && add-apt-repository -y ppa:cantera-team/cantera \
    && apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        libcantera3.2 libcantera-dev \
    && rm -rf /var/lib/apt/lists/*

# Ubuntu 24.04's CMake is older than LEM's required 3.30.
RUN python3 -m venv /opt/cmake \
    && /opt/cmake/bin/pip install --no-cache-dir cmake==3.31.6
ENV PATH=/opt/cmake/bin:$PATH

WORKDIR /app/lem
COPY CMakeLists.txt ./
COPY src/ ./src/
COPY input/ ./input/

# Bake this checkout's LEM source and executable into the image. Select the
# shared Cantera library as in Bones, rather than a static archive.
RUN cantera_lib_dir=/usr/lib/$(gcc -print-multiarch) \
    && cantera_shared_lib=$(find "$cantera_lib_dir" -maxdepth 1 -type f -name 'libcantera.so.*' -print -quit) \
    && test -n "$cantera_shared_lib" \
    && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_DOCS=OFF \
        -DCANTERA="$cantera_shared_lib" \
    && cmake --build build --parallel "${BUILD_JOBS}" \
    && cmake --install build \
    && mkdir -p data

WORKDIR /app/lem/run
CMD ["/bin/bash"]
