#!/bin/sh
# run.sh OUTDIR "N f T slices" ...   builds the frozen source and runs it, 4 slices at a time.  Finished slices are kept, so a stopped run can be started again.
# BOXW: width (units of 1/P) at which a box is no longer cut; it decides only how small the logged boxes are.
# Every slice must end with COMPLETE; exact/check.py re-checks the logs.
set -e; cd "$(dirname "$0")"; sha256sum -c --quiet SHA256SUMS; O=$1; shift; mkdir -p "$O"
g++ -O3 -march=native -std=c++17 -w -o "$O/torus" torus.cpp
export WLP=0.12 SPL=${SPL:-17} WID=${BOXW:-262144} BUD=400000 O; unset MUT PAT WIDE
for j in "$@"; do set -- $j; N=$1 f=$2 T=$3 m=$4
  python3 tiles.py $T "$O/t$T.txt" > "$O/t$T.out"
  i=0; while [ $i -lt $m ]; do echo "$N $f $T $i $m"; i=$((i+1)); done; done > "$O/todo"
xargs -P4 -L1 sh -c 'b="$O/n$0_t$2_$3of$4"; grep -qs " COMPLETE " "$b.out" && exit 0
  { echo "TILES $(sha256sum < "$O/t$2.txt" | cut -c1-64) SOURCE $(sha256sum < SHA256SUMS | cut -c1-64)"; "$O/torus" $0 $1 "$O/t$2.txt" "$b.log" $3/$4; } > "$b.out"' < "$O/todo"
grep -h RESULT "$O"/n*_t*of*.out
