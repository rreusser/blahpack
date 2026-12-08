import * as H from './harness.mjs';
const REPO='../../..';
for (const kern of ['dtrmm','dtrsm','ztrmm','ztrsm']) {
const cx = kern[0]==='z', w = cx?2:1, kind = kern.includes('trsm')?'sm':'mm';
const v0=(await import(`${REPO}/bench/${kern}-opt/variants/v0-reference.js`)).default;
const cur=(await import(`${REPO}/lib/blas/${kern}/lib/base.js`)).default;
const r=H.rng(3); const out=[];
for (const c of H.combos(cx)) { if (c.diag==='unit') continue;
  // M,N = 11 so 4-tiles leave 3 remainder rows/cols (2-tiles: 1)
  const M=11,N=11; const diffRows=new Set(); let tot=0;
  for (let t=0;t<20;t++){ const K=M; const k={c,M,N,alpha:[0.7364589123091, cx?-1.3:0],A:H.genA(r,K,c.uplo,c.diag,kind,cx),B:H.genB(r,M,N,cx)};
    const a=H.extract(...Object.values(H.callJS(v0,k,'col','col',cx,r)).slice(0,2),M,N,w); const b=H.extract(...Object.values(H.callJS(cur,k,'col','col',cx,r)).slice(0,2),M,N,w);
    for(let j=0;j<N;j++)for(let i=0;i<M;i++)for(let q=0;q<w;q++){const p=(i+j*M)*w+q; if(!Object.is(a[p],b[p])){ diffRows.add(c.side==='left'?i:j); tot++; }}}
  const tag=c.side[0]+c.uplo[0]+c.transa[0];
  const same=[...Array(M).keys()].filter(x=>!diffRows.has(x));
  out.push(`${tag}: identical ${c.side==='left'?'rows':'cols'} [${same}] ndiff=${tot}`);
}
console.log(kern, out.join(' | '));
}
