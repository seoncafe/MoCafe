#!/usr/bin/env bash
set -eu
if [[ $# -ne 1 ]]; then
    echo "Usage: $0 /path/to/MoCHII_v1.00/examples/hei_metastable/hei_high_density_emis.h5" >&2
    exit 2
fi
source_file=$(realpath -e -- "$1")
cd -- "$(dirname -- "$0")"
if [[ ! -e hei_high_density_emis.h5 ]]; then
    ln -s -- "$source_file" hei_high_density_emis.h5
elif [[ ! hei_high_density_emis.h5 -ef "$source_file" ]]; then
    echo "This directory already contains a different MoCHII input." >&2
    exit 1
fi
exec ../../MoCafe.x hbeta.in
