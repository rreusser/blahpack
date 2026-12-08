#!/bin/bash
# usage: timing.sh out "sizes" "ops" "layouts" rounds
cd "$(dirname "$0")"
OUT=$1; : > $OUT
for round in $(seq 1 ${5:-5}); do
  for n in $2; do
    for tr in $3; do
      for lay in $4; do
        for v in old conv; do
          echo "$round $n $tr $lay $v $(node bench.mjs $v $n $tr $lay)" >> $OUT
        done
      done
    done
  done
done
