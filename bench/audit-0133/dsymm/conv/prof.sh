#!/bin/bash
cd "$(dirname "$0")"; rm -rf prof; node --cpu-prof --cpu-prof-dir=prof b2.mjs $1 $2 $3 $4 >/dev/null; node -e "
const fs=require('fs');const f=fs.readdirSync('prof')[0];const p=JSON.parse(fs.readFileSync('prof/'+f));
const idx={};p.nodes.forEach(n=>idx[n.id]=n);
const cnt={};p.samples.forEach(s=>{const n=idx[s];const k=n.callFrame.functionName+':'+n.callFrame.lineNumber;cnt[k]=(cnt[k]||0)+1;});
Object.entries(cnt).sort((a,b)=>b[1]-a[1]).slice(0,6).forEach(e=>console.log(e.join(' ')));"; rm -rf prof
