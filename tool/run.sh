#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="${SCRIPT_DIR}/stratabin"

if [[ ! -x "${BIN}" ]]; then
    echo "Error: ${BIN} not found or not executable. Run build.sh first." >&2
    exit 1
fi

if [[ $# -ne 5 ]]; then
    echo "usage: $0 <contigs.fna> <depth.tsv> <bams_manifest> <out.tsv> <threads>" >&2
    exit 2
fi

exec "${BIN}" "$1" "$2" "$3" "$4" "$5"
