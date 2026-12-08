#!/bin/bash
# usage: timing-nrhs.sh "n:nrhs ..." "combos" "col row" reps
cd "$(dirname "$0")"
for nn in $1; do n=${nn%%:*}; nr=${nn##*:}; for c in $2; do for lay in $3; do
  o=(); w=()
  for r in $(seq 1 $4); do o+=( $(node bench4.mjs ./old-base.js $n $c $lay $nr) ); w+=( $(node bench4.mjs ../../../lib/blas/dtrsm/lib/base.js $n $c $lay $nr) ); done
  mo=$(printf "%s\n" "${o[@]}" | sort -g | awk '{a[NR]=$1} END{print a[int((NR+1)/2)]}')
  mw=$(printf "%s\n" "${w[@]}" | sort -g | awk '{a[NR]=$1} END{print a[int((NR+1)/2)]}')
  echo "n=$n nrhs=$nr $c $lay old=$mo new=$mw ratio=$(echo "scale=3; $mw/$mo" | bc)"
done; done; done
