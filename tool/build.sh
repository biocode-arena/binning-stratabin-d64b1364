#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ -n "${CXX:-}" ]]; then
    COMPILER="${CXX}"
elif [[ -x /opt/nbb-agent-env/bin/g++ ]]; then
    COMPILER="/opt/nbb-agent-env/bin/g++"
elif command -v g++ >/dev/null 2>&1; then
    COMPILER="$(command -v g++)"
else
    echo "No C++ compiler found." >&2
    exit 1
fi

SRC_FILES=()
for f in "${SCRIPT_DIR}"/src/*.cpp; do
    SRC_FILES+=("${f}")
done

EXTRA_FLAGS=()
if [[ "${COMPILER}" == */bin/g++ ]]; then
    PREFIX_LIB="$(cd "$(dirname "${COMPILER}")/.." && pwd)/lib"
    if [[ -d "${PREFIX_LIB}" ]]; then
        EXTRA_FLAGS+=("-Wl,-rpath,${PREFIX_LIB}")
    fi
fi

"${COMPILER}" -O3 -std=c++17 -pthread -Wall -Wextra \
    -I"${SCRIPT_DIR}/src" \
    "${SRC_FILES[@]}" \
    "${EXTRA_FLAGS[@]}" \
    -o "${SCRIPT_DIR}/stratabin"
