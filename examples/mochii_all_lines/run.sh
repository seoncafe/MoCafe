#!/usr/bin/env bash
# Image every line of fcov1_dust_emis.h5 (MoCHII v1.20 examples/clump_escape).
# An MPI launcher may follow, for example: ./run.sh mpirun -np 8
set -eu
cd -- "$(dirname -- "$0")"
exec "$@" ../../MoCafe.x all_lines.in
