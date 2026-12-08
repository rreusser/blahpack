import * as H from './harness.mjs';
const v0 = (await import('../../../bench/dtrmm-opt/variants/v0-reference.js')).default;
const r = H.rng(5);
const c = {side:'left',uplo:'upper',transa:'no-transpose',diag:'non-unit'};
const k = {c, M:2, N:1, alpha:[0.5,0], A:H.genA(r,2,'upper','non-unit','mm',false), B:H.genB(r,2,1,false)};
const F = H.runFortran('../dtrmm/fort',[k],false,'../dtrmm/dbg');
const a = H.callJS(v0,k,'col','col',false,r);
console.log(k.A,k.B,F[0],H.extract(a.Bs,a.LB,2,1,1));
