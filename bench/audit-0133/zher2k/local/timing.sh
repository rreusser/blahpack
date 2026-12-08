#!/bin/bash
# interleaved: old/new per (n, uplo, trans, layout), R rounds; prints medians
cd "$(dirname "$0")"
R=${R:-5}
for n in ${NS:-8 64 512}; do for u in upper lower; do for t in N T; do for lay in col row; do
  o=(); w=()
  for r in $(seq $R); do
    if [ $lay = col ]; then a=old; b=new; else a=rowold; b=rownew; fi
    o+=($(node bench.mjs $a $n $u $t)); w+=($(node bench.mjs $b $n $u $t))
  done
  mo=$(printf '%s\n' "${o[@]}" | sort -g | sed -n "$(( (R+1)/2 ))p"); mw=$(printf '%s\n' "${w[@]}" | sort -g | sed -n "$(( (R+1)/2 ))p")
  echo "$n $u $t $lay $mo $mw $(echo "scale=3; $mw/$mo" | bc)"
done; done; done; done
