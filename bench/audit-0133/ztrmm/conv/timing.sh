#!/bin/bash
# Old (HEAD~ base.js, ./old-base.js) against the shipped base.js: interleaved processes, CPU time, median of 5.
cd "$(dirname "$0")"
for n in 8 64 512; do for lay in col row; do for c in all LUN LLN LUC RUN RLT RUT; do
	node cmp.mjs $n $c $lay 5 old-base.js ../../../../lib/blas/ztrmm/lib/base.js | tail -1
done; done; done
