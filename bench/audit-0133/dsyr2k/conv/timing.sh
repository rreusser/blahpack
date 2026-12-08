#!/bin/bash
# usage: timing.sh rounds "n ..." "N T" variantA variantB  -> n uplo trans layout medA medB medB/medA (interleaved runs, K = n)
R=${1:-5}; NS=${2:-"8 64 512"}; TS=${3:-"N T"}; VA=${4:-old}; VB=${5:-new}
for n in $NS; do for u in upper lower; do for t in $TS; do for l in col row; do
  o=(); w=()
  for r in $(seq $R); do o+=($(node bench1.mjs $VA $n $u $t $l)); w+=($(node bench1.mjs $VB $n $u $t $l)); done
  mo=$(printf "%s\n" "${o[@]}" | sort -g | sed -n "$(( (R+1)/2 ))p"); mw=$(printf "%s\n" "${w[@]}" | sort -g | sed -n "$(( (R+1)/2 ))p")
  echo "$n $u $t $l $mo $mw $(echo "scale=3; $mw/$mo" | bc)"
done; done; done; done
