#!/bin/bash
#--- Clumpy-dust-medium examples for MoCafe (docs/MoCafe_clump.tex).
#
#   smooth_ref      homogeneous dust sphere (Cartesian grid) -- reference
#   clump_giant     one centered clump filling the sphere (file-loaded);
#                   must reproduce smooth_ref (the ray-tracer validation)
#   clump_basic     uniform random non-overlapping clump population
#   clump_powerlaw  clumps with a centrally-concentrated dust-opacity profile
#   clump_cone      biconical clump distribution
#   clump_dustemis     Lucy radiation field and thermal dust emission
#   clump_dustemis_bw  BW01 equilibrium dust temperature and absorbed power
#
# After running, inspect the results with plot_clumps.ipynb (figures) or
# python3 plot_clumps.py (validation table and image montage).
EXEC=../../MoCafe.x
HOST=`hostname`
UNAME=`uname`
case $UNAME in
'Linux')  NTHREADS=`nproc --all` ;;
'Darwin') NTHREADS=`sysctl -n hw.ncpu` ;;
*)        NTHREADS=8 ;;
esac
if [ "$NTHREADS" -gt 16 ]; then NTHREADS=16; fi
echo "Running $EXEC on $HOST with $NTHREADS processes."

#--- generate the single centered giant clump loaded by clump_giant.in
python3 ../../python/make_clumps.py --single --rmax 1.0 --clump-radius 1.0 \
        --tau0 1.0 --out clump_giant.fits

mpirun -np $NTHREADS $EXEC smooth_ref.in
mpirun -np $NTHREADS $EXEC clump_giant.in
mpirun -np $NTHREADS $EXEC clump_basic.in
mpirun -np $NTHREADS $EXEC clump_powerlaw.in
mpirun -np $NTHREADS $EXEC clump_cone.in
mpirun -np "$NTHREADS" "$EXEC" clump_dustemis.in
mpirun -np "$NTHREADS" "$EXEC" clump_dustemis_bw.in
