#!/bin/bash
# Interleaved timing: rounds x sizes x trans x variants, one process per measurement.
cd "$(dirname "$0")"
OUT=${1:-timing.txt}; : > $OUT
for round in 1 2 3 4 5; do
  for n in 8 32 128 512; do
    for tr in LU LL RU RL; do
      for v in current proto ref; do
        echo "$round $n $tr $v $(node bench.mjs $v $n $tr)" >> $OUT
      done
    done
  done
done
