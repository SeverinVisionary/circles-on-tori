#!/bin/sh
# run.sh OUTDIR "N f T slices" ...   builds the frozen source and runs it.  Every slice must end with COMPLETE; check.py re-checks the logs.
set -e; cd "$(dirname "$0")"; sha256sum -c --quiet SHA256SUMS; O=$1; shift; mkdir -p "$O"
g++ -O3 -march=native -std=c++17 -o "$O/torus" torus.cpp
export WLP=0.2 WID=262144 BUD=400000; unset MUT PAT WIDE
for j in "$@"; do set -- $j; N=$1 f=$2 T=$3 m=$4
  python3 tiles.py $T "$O/t$T.txt" > "$O/t$T.out"
  i=0; while [ $i -lt $m ]; do { echo "TILES $(sha256sum < "$O/t$T.txt" | cut -c1-64) SOURCE $(sha256sum < SHA256SUMS | cut -c1-64)"; "$O/torus" $N $f "$O/t$T.txt" "$O/n${N}_t${T}_${i}of$m.log" $i/$m; } > "$O/n${N}_t${T}_${i}of$m.out" & i=$((i+1)); [ $((i % 4)) -eq 0 ] && wait; done; wait
  grep -h RESULT "$O"/n${N}_t${T}_*of$m.out; done
