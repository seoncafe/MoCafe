#!/usr/bin/env bash
# Image the H-beta line of hei_high_density_emis.h5 (MoCHII v1.00
# examples/hei_metastable).  An MPI launcher may follow, for example:
# ./run.sh mpirun -np 8
set -eu
cd -- "$(dirname -- "$0")"
exec "$@" ../../MoCafe.x hbeta.in
