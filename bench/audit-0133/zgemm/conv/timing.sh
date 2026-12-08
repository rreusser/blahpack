#!/bin/bash
cd "$(dirname "$0")"
OUT=${1:-timing.txt}; : > $OUT
for round in 1 2 3 4 5; do
  for n in 8 64 512; do
    for tr in NN NC TN CN; do
      for lay in col row; do
        for v in current old; do
          echo "$round $n $tr $lay $v $(node bench.mjs $v $n $tr $lay)" >> $OUT
        done
      done
    done
  done
done
