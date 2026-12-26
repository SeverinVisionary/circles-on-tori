#!/bin/bash
# verify.sh [case ...]   Reads the stored output of the first search program with the exact checker (Python 3, standard library only; no search is repeated).
# cases: sq9 ... sq18 tri8 tri10 tri11 tri14 tri15 tri17 tri18 tri20, and the known ones sq5 sq6 sq8 tri2 ... tri7 tri9 tri12.  Default: the eighteen of the paper.
# For each case: the packings, the tiles, the completeness of the patterns, every box system (check.py), and that no image of a packing is missing (images.py).
cd "$(dirname "$0")" || exit 1; export PYTHONDONTWRITEBYTECODE=1 D=$(mktemp -d); trap 'rm -r "$D"' EXIT
one() { c=$1; k=${c%%[0-9]*}; n=${c##*[a-z]}
  case $c in sq17|sq18|tri17|tri18|tri20) G=larger/$k; L=larger/results/first/$c;; sq*) G=square_5_16; L=$G/results/logs;; tri*) G=triangular_2_15; L=$G/results/logs;; *) echo "unknown case $c"; return 1;; esac
  (cd $G/engine && sha256sum -c --quiet SHA256SUMS) || { echo "$c: FAILED, engine changed"; return 1; }
  for T in $(ls $L/n${n}_t*of*.log.gz | sed 's/.*_t\([0-9]*\)_.*/\1/' | sort -u); do W=$D/$c.$T; mkdir "$W"; cp $L/n${n}_t${T}_*.out "$W"; for f in $L/n${n}_t${T}_*.log.gz; do gzip -dc "$f" > "$W/$(basename "$f" .gz)"; done
    A="$G/exact/cert/n$n.json $L/t$T.txt $W/n${n}_t${T}_*.log"; python3 $G/exact/check.py $A > "$W/o1" 2>&1 & python3 $G/exact/images.py $A > "$W/o2" 2>&1; wait
    if grep -q ^VERIFIED "$W/o1" && grep -q '^IMAGES.*OK' "$W/o2"; then echo "$c, $T tiles: OK   $(grep ^VERIFIED "$W/o1")"; else echo "$c, $T tiles: FAILED"; tail -n 3 "$W/o1" "$W/o2"; fi; done; }
export -f one; [ $# -gt 0 ] || set -- sq17 sq18 tri20 sq9 sq10 sq11 sq12 sq13 sq14 sq15 sq16 tri8 tri10 tri11 tri14 tri15 tri17 tri18
printf '%s\n' "$@" | xargs -P${JOBS:-2} -I{} bash -c 'one {}' | tee "$D/all"
for c in "$@"; do grep -q "^$c, .*: OK" "$D/all" || { echo "$c: no run found"; echo FAILED >> "$D/all"; }; done
if grep -q "FAILED\|unknown" "$D/all"; then echo "NOT ALL OK"; exit 1; else echo "ALL $(grep -c ': OK' "$D/all") RUNS OK"; fi
