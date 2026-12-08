#!/bin/bash
# Interleaved timing, old-base.js against the shipped kernel: one process per measurement.
# usage: ./timing.sh [out]   (SIZES="8 64 512" by default); node summarize.mjs timing.txt
cd "$(dirname "$0")"
OUT=${1:-timing.txt}; : > $OUT
SIZES=${SIZES:-"8 64 512"}
for round in 1 2 3 4 5; do
  for n in $SIZES; do
    for tr in NN NT TN TT; do
      for lay in col row; do
        for v in old new; do
          echo "$round $n $tr $lay $v $(node bench.mjs $v $n $tr $lay)" >> $OUT
        done
      done
    done
  done
done
