#!/bin/bash
# Re-time chosen cases: median of 9 interleaved processes each; prints new/old.
cd "$(dirname "$0")"
while read lay u t n; do
  o=(); c=()
  for r in 1 2 3 4 5 6 7 8 9; do o+=($(node bench.mjs old $n $u $t $lay)); c+=($(node bench.mjs current $n $u $t $lay)); done
  mo=$(printf '%s\n' "${o[@]}" | sort -g | sed -n 5p); mc=$(printf '%s\n' "${c[@]}" | sort -g | sed -n 5p)
  echo "$lay $u $t $n old=$mo new=$mc ratio=$(echo "scale=3; $mc/$mo" | bc)"
done
