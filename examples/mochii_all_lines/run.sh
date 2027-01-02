#!/usr/bin/env bash
set -eu
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 /path/to/MoCHII_v1.20/examples/clump_escape/fcov1_dust_emis.h5 [launcher ...]" >&2
    echo "Example: $0 /path/to/fcov1_dust_emis.h5 mpirun -np 8" >&2
    exit 2
fi
source_file=$(realpath -e -- "$1")
shift
cd -- "$(dirname -- "$0")"
if [[ ! -e fcov1_dust_emis.h5 ]]; then
    ln -s -- "$source_file" fcov1_dust_emis.h5
elif [[ ! fcov1_dust_emis.h5 -ef "$source_file" ]]; then
    echo "This directory already contains a different MoCHII input." >&2
    exit 1
fi
exec "$@" ../../MoCafe.x all_lines.in
