# Dependency image for the bind-mounted LEM checkout. See README.md.
FROM alpine:3.22

ARG BUILD_JOBS=2

RUN apk add --no-cache \
    cmake make g++ git ca-certificates \
    scons python3 py3-setuptools boost-dev eigen-dev lapack-dev hdf5-dev

WORKDIR /app

# Match the yaml-cpp version used by BYUignite/hips.
RUN git clone --branch 0.8.0 --depth 1 https://github.com/jbeder/yaml-cpp.git \
    && cmake -S yaml-cpp -B yaml-cpp/build \
        -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON \
        -DYAML_CPP_BUILD_TESTS=OFF -DYAML_CPP_BUILD_TOOLS=OFF \
    && cmake --build yaml-cpp/build --parallel "${BUILD_JOBS}" \
    && cmake --install yaml-cpp/build \
    && rm -rf yaml-cpp

# Cantera supplies its compatible SUNDIALS version through its submodules.
RUN git clone --branch v3.1.0 --depth 1 https://github.com/Cantera/cantera.git \
    && cd cantera \
    && scons build -j"${BUILD_JOBS}" python_package=n f90_interface=n \
        system_yamlcpp=y system_eigen=y system_sundials=n prefix=/usr/local \
    && scons install \
    && cd /app \
    && rm -rf cantera

# LEM's existing CMake configuration searches this include directory.
ENV CONDA_PREFIX=/usr/local \
    CMAKE_PREFIX_PATH=/usr/local \
    LD_LIBRARY_PATH=/usr/local/lib \
    CANTERA_DATA=/usr/local/share/cantera/data

COPY entrypoint.sh /usr/local/bin/lem-entrypoint
RUN chmod +x /usr/local/bin/lem-entrypoint

WORKDIR /app/lem
ENTRYPOINT ["/usr/local/bin/lem-entrypoint"]
CMD ["/bin/sh"]
