# syntax=docker/dockerfile:1
# Build the image:
#     Start Docker, then run these commands from the docker directory:
#     docker build -t lem_img .
#
# While the repository is private, authenticate with GitHub CLI on the host:
#     gh auth login
#     GITHUB_TOKEN="$(gh auth token)" docker build \
#         --secret id=github_token,env=GITHUB_TOKEN -t lem_img .
# The token is available only during the clone and is not stored in the image.
# A token with read access may also be supplied from an existing environment:
#     docker build --secret id=github_token,env=GITHUB_TOKEN -t lem_img .
#
# Create and run a container:
#     docker run --name lem_container -v /path/to/lem/docker:/home --hostname docker -it lem_img
#
# This is set up for an interactive shell. Replace /path/to/lem/docker with
# the absolute path of the host folder to share with /home in the container.
# Add --rm to remove the container on exit if you do not want to keep it.
#
# Reconnect to an existing container:
#     docker start -ai lem_container
#
# When entering the container you start in /app, where LEM is installed.
# Run the installed code with:
#     cd /app/lem/run
#     ./lem.x caseName
#
# To work with files shared with the host, first copy the installation:
#     cp -r /app/lem /home
#     cd /home/lem/run
#     ./lem.x caseName
#
# The shared copy is visible on the host at /path/to/lem/docker/lem.
# Edit its input/input.yaml to change simulation settings. Results are written
# to data/caseName; an existing case directory is replaced when its name is reused.
# View and plot results on the host. Run exit to leave the container.
#
# Source is cloned from master. To use a release tag later, replace master in
# the clone command below with the tag (for example, v1.0).
# To fetch newer source, rebuild with --no-cache and supply the secret if private.
#
#################################################################################

FROM ubuntu:24.04 AS buildit

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update \
&& apt-get install -y --no-install-recommends \
    ca-certificates \
    software-properties-common \
    git \
    make \
    g++ \
    pkg-config \
    libyaml-cpp-dev \
    libfmt-dev \
    python3-venv \
    vim \
&& add-apt-repository -y ppa:cantera-team/cantera \
&& apt-get update \
&& apt-get install -y --no-install-recommends libcantera3.2 libcantera-dev \
&& CANTERA_LIB_DIR=/usr/lib/$(gcc -print-multiarch) \
&& CANTERA_SHARED_LIB=$(find "$CANTERA_LIB_DIR" -maxdepth 1 -type f -name 'libcantera.so.*' -print -quit) \
&& test -n "$CANTERA_SHARED_LIB" \
&& ln -s "$CANTERA_SHARED_LIB" /usr/local/lib/libcantera.so \
&& ldconfig \
&& rm -rf /var/lib/apt/lists/*

ENV CANTERA_INCLUDE_PATH=/usr/include

# LEM requires CMake >= 3.30; Ubuntu 24.04's packaged version is older.
RUN python3 -m venv /opt/cmake \
&& /opt/cmake/bin/pip install --no-cache-dir cmake==3.31.6
ENV PATH=/opt/cmake/bin:$PATH

# LEM uses Cantera's packaged SUNDIALS dependencies and needs no separate build.
WORKDIR /app/

############## Build LEM

# The optional secret enables private clones; public clones need no secret.
# Git reads the token through a temporary credential helper, not from the URL.
RUN --mount=type=secret,id=github_token \
    GIT_TERMINAL_PROMPT=0 git \
    -c credential.helper='!f() { if [ "$1" = get ] && [ -f /run/secrets/github_token ]; then printf "%s\n" "username=x-access-token"; printf "password=%s\n" "$(cat /run/secrets/github_token)"; fi; }; f' \
    clone https://github.com/BYUignite/lem.git -b master --depth=1 \
&& cd lem \
&& mkdir -p data build \
&& cd build \
&& cmake .. -DCMAKE_FIND_LIBRARY_SUFFIXES=.so \
&& make -j2 \
&& make install \
&& cd ../
