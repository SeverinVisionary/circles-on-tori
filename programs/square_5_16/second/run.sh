#!/bin/bash
# run.sh CERTDIR [WORKDIR] [N ...]: tiles, search, check for each case of cases.txt, then controls.  About 45 CPU minutes (N=16: about half).
cd "$(dirname "$0")"; C=$(realpath "$1"); W=${2:-/tmp/torus_second}; shift 2; mkdir -p "$W" logs; export PYTHONDONTWRITEBYTECODE=1
rustc -C opt-level=3 -C target-cpu=native -o "$W/search" search.rs || exit 1
while read -r n spec small; do
  [ $# -gt 0 ] && [[ " $* " != *" $n "* ]] && continue
  { python3 tiles.py $n $spec "$W/t$n.txt" && "$W/search" "$W/t$n.txt" "$W/o$n.txt" small=$small budget=100000 depth=13 threads=${THREADS:-4} 2>"$W/progress$n" &&
  python3 check.py $n $spec "$W/t$n.txt" "$W/o$n.txt" "$C/n$n.json"; } 2>&1 | tee logs/n$n.txt
  if [ $(stat -c %s "$W/o$n.txt") -gt 200000 ]; then gzip -9nc "$W/o$n.txt" > logs/n$n.log.gz; else cp "$W/o$n.txt" logs/n$n.log; fi
done < cases.txt
[ $# -gt 0 ] || python3 controls.py "$W/search" "$W" "$C" | tee logs/controls.txt
