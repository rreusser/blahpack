#!/bin/bash
# grid.sh rounds sizes...  (old vs new, all branches/layouts)
R=$1; shift
for n in "$@"; do for up in upper lower; do for tr in N C; do for lay in col row; do
  node cmp.mjs $R $n $up $tr $lay old new | tail -1
done; done; done; done
