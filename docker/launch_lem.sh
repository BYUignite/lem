#!/bin/sh
set -eu

docker_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(dirname -- "$docker_dir")
image=${LEM_DOCKER_IMAGE:-lem_img}
build_jobs=${BUILD_JOBS:-2}

if ! command -v docker >/dev/null 2>&1; then
    echo "Docker is required. Install Docker and start its engine first." >&2
    exit 1
fi
if ! docker info >/dev/null 2>&1; then
    echo "Docker is not running. Start Docker Desktop or the Docker engine first." >&2
    exit 1
fi

docker build --build-arg "BUILD_JOBS=$build_jobs" \
    -f "$docker_dir/Dockerfile" -t "$image" "$repo_dir"
mkdir -p "$repo_dir/data"

# Allocate a terminal only for interactive launches; support scripts and CI too.
if [ -t 0 ] && [ -t 1 ]; then
    terminal_flag=-it
else
    terminal_flag=-i
fi

exec docker run --rm "$terminal_flag" \
    --user "$(id -u):$(id -g)" \
    --env HOME=/tmp \
    --mount "type=bind,source=$repo_dir/input,target=/app/lem/input,readonly" \
    --mount "type=bind,source=$repo_dir/data,target=/app/lem/data" \
    "$image" "$@"
