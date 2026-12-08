#!/bin/bash
# Interleaved old vs new (current) timing: median of 5 processes each; prints new/old.
cd "$(dirname "$0")"
for lay in col row; do for u in upper lower; do for t in no-transpose transpose; do for n in 8 64 512 2048; do
  o=(); c=()
  for r in 1 2 3 4 5; do o+=($(node bench.mjs old $n $u $t $lay)); c+=($(node bench.mjs current $n $u $t $lay)); done
  mo=$(printf '%s\n' "${o[@]}" | sort -g | sed -n 3p); mc=$(printf '%s\n' "${c[@]}" | sort -g | sed -n 3p)
  echo "$lay $u $t $n old=$mo new=$mc ratio=$(echo "scale=3; $mc/$mo" | bc)"
done; done; done; done
