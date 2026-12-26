#!/bin/bash
# second.sh tri|sq N WORKDIR SLICES   second program for one case, in slices, 4 at a time; finished slices are kept, so it can be started again.
K=$1; N=$2; W=$3; M=$4; R=$(cd "$(dirname "$0")" && pwd); export PYTHONDONTWRITEBYTECODE=1; mkdir -p "$W" "$R/$K/second/logs"; cd "$R/$K/second" || exit 1
[ -x "$W/search_$K" ] || { rustc -C opt-level=3 -C target-cpu=native -o "$W/search_$K.tmp" search.rs && mv "$W/search_$K.tmp" "$W/search_$K"; } || exit 1
read -r _ spec small < <(grep "^$N " cases.txt); python3 tiles.py $N $spec "$W/t$K$N.txt" || exit 1
export W K N M small
seq 0 $((M-1)) | xargs -P4 -I{} sh -c 'o="$W/$K${N}_{}of$M.txt"; [ -f "$o" ] || { "$W/search_$K" "$W/t$K$N.txt" "$o.tmp" small=$small budget=20000000 depth=14 threads=1 slice={}/$M >/dev/null 2>&1 && mv "$o.tmp" "$o"; }'
python3 "$R/merge.py" "$W/o$K$N.txt" "$W/$K${N}"_*of$M.txt && { python3 check.py $N $spec "$W/t$K$N.txt" "$W/o$K$N.txt" "$R/$K/exact/cert/n$N.json" 2>&1 | tee logs/n$N.txt; head -1 "$W/o$K$N.txt" >> logs/n$N.txt; gzip -9nc "$W/o$K$N.txt" > logs/n$N.log.gz; }
