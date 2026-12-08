#!/bin/bash
# usage: timing.sh "8 64 512" "LUN LLN ..." "col row" reps
cd "$(dirname "$0")"
for n in $1; do for c in $2; do for lay in $3; do
  o=(); w=()
  for r in $(seq 1 $4); do o+=( $(node bench3.mjs ./old-base.js $n $c $lay) ); w+=( $(node bench3.mjs ../../../lib/blas/dtrsm/lib/base.js $n $c $lay) ); done
  mo=$(printf "%s\n" "${o[@]}" | sort -g | awk '{a[NR]=$1} END{print a[int((NR+1)/2)]}')
  mw=$(printf "%s\n" "${w[@]}" | sort -g | awk '{a[NR]=$1} END{print a[int((NR+1)/2)]}')
  echo "$n $c $lay old=$mo new=$mw ratio=$(echo "scale=3; $mw/$mo" | bc)"
done; done; done
