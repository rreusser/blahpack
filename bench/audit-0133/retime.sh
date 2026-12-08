#!/bin/bash
# Quiet-machine re-time: current vs proto, interleaved, 7 rounds, median ratio.
cd ../../bench/audit-0133
cases=(
"dnrm2/bench.mjs|4096"
"dznrm2/bench.mjs|4096"
"dtrsm/bench.mjs|512 LLT"
"dtrsm/bench.mjs|512 RLN"
"dtrsm/bench.mjs|512 LUN"
"dtrsm/bench.mjs|512 RUT"
"ztrsm/bench.mjs|512 LLT"
"ztrsm/bench.mjs|512 RLN"
"dtrmm/bench.mjs|512 all"
"ztrmm/bench.mjs|512 all"
"zhemv/bench.mjs|2048 upper col"
"dsymm/bench.mjs|512 LU"
"zhemm/bench.mjs|512 LU"
"dsyr2k/bench.mjs|128 lower N"
"dgemm/bench.mjs|512 TT"
"dgemm/bench.mjs|512 NN"
)
for c in "${cases[@]}"; do
  f=${c%%|*}; a=${c#*|}
  cur=(); pro=()
  for k in 1 2 3 4 5 6 7; do
    cur+=( $(node $f current $a 2>/dev/null | tail -1) ); pro+=( $(node $f proto $a 2>/dev/null | tail -1) )
  done
  node -e "const s=x=>x.split(' ').map(Number).sort((a,b)=>a-b)[3]; const c=s(process.argv[1]), p=s(process.argv[2]); console.log(process.argv[3].padEnd(34), 'current', c, 'proto', p, 'ratio', (p/c).toFixed(3))" "${cur[*]}" "${pro[*]}" "$f $a"
done
