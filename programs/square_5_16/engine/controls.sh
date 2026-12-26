#!/bin/sh
# controls.sh DIR: DIR must hold the binary and tiles made by run.sh.  f above the optimum must leave nothing; a planted defect must lose the known packing.
cd "$1"; export WLP=0.2 BUD=400000; n=0
go() { MUT=$1 WID=$2 ./torus $3 $4 t$5.txt c_$1_$3.log 0/1 > c_$1_$3.out; echo "MUT=$1 WID=$2 $(tail -1 c_$1_$3.out)"; }
for a in "5 0.447215 9" "6 0.400407 12" "8 0.366027 12" "9 0.343725 14" "10 0.316229 16" "11 0.305450 18" "12 0.300464 18" "15 0.274875 22" "14 0.276180 22"; do go 0 8192 $a & n=$((n+1)); [ $((n%4)) = 0 ] && wait; done; wait
# WID: at 262144 the defect 1 is not resolved for N = 15 (one box stays); at 8192 it is
for M in 1 4; do for a in "5 0.447213 9" "6 0.400405 12" "8 0.366025 12" "9 0.343723 14" "10 0.316227 16" "11 0.305448 18" "12 0.300462 18" "15 0.274873 22"; do w=262144; [ "${a%% *}" = 15 ] && w=8192; go $M $w $a & n=$((n+1)); [ $((n%4)) = 0 ] && wait; done; wait; done
