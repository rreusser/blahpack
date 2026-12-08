#!/bin/sh
# interleaved old/new, ROUNDS rounds; prints median per config
ROUNDS=${ROUNDS:-5}
cd "$(dirname "$0")"
for cfg in "$@"; do
  set -- $cfg
  o=""; w=""
  for r in $(seq $ROUNDS); do
    o="$o $(node bench.mjs old $cfg)"; w="$w $(node bench.mjs new $cfg)"
  done
  mo=$(echo $o | tr ' ' '\n' | sort -g | awk '{a[NR]=$1} END{print a[int((NR+1)/2)]}')
  mw=$(echo $w | tr ' ' '\n' | sort -g | awk '{a[NR]=$1} END{print a[int((NR+1)/2)]}')
  echo "$cfg old $mo new $mw ratio $(echo "$mw / $mo" | bc -l | cut -c1-5)"
done
