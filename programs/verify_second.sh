#!/bin/bash
# verify_second.sh [case ...]   Reads the stored output of the second search program with its own checker (Python 3 with scipy; no search is repeated).
cd "$(dirname "$0")" || exit 1; export PYTHONDONTWRITEBYTECODE=1 D=$(mktemp -d); trap 'rm -r "$D"' EXIT
one() { c=$1; k=${c%%[0-9]*}; n=${c##*[a-z]}
  case $c in sq17|sq18|tri17|tri18|tri20) G=larger/$k;; sq*) G=square_5_16;; tri*) G=triangular_2_15;; esac
  S=$G/second; read -r _ spec small < <(grep "^$n " $S/cases.txt); python3 $S/tiles.py $n $spec "$D/t$c.txt" > /dev/null || return 1
  if [ -f $S/logs/n$n.log.gz ]; then gzip -dc $S/logs/n$n.log.gz > "$D/o$c.txt"; else cp $S/logs/n$n.log "$D/o$c.txt"; fi
  r=$(python3 $S/check.py $n $spec "$D/t$c.txt" "$D/o$c.txt" $G/exact/cert/n$n.json 2>&1); if echo "$r" | grep -q "^RESULT $n OK"; then echo "$c: OK   $(echo "$r" | grep UNMATCHED | cut -d'|' -f1)"; else echo "$c: FAILED"; echo "$r" | tail -n 3; fi; }
export -f one; [ $# -gt 0 ] || set -- sq17 tri17 sq18 tri20 sq9 sq10 sq11 sq12 sq13 sq14 sq15 sq16 tri8 tri10 tri11 tri14 tri15 tri18
printf '%s\n' "$@" | xargs -P${JOBS:-2} -I{} bash -c 'one {}' | tee "$D/all"
if grep -q "FAILED" "$D/all" || [ "$(grep -c ': OK' "$D/all")" != $# ]; then echo "NOT ALL OK"; exit 1; else echo "ALL $# RUNS OK"; fi
