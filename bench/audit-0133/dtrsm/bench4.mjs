// node bench2.mjs <path> <n> <combo e.g. LUN> <col|row> [alpha] : median us per call (non-unit).
import { rng } from '../common/harness.mjs';
const [ , , path, nS, combo, lay, nrS ] = process.argv;
const fn = ( await import( path ) ).default;
const n = Number( nS ); const alpha = 0.7; const nr = Number( nrS || nS );
const r = rng( 7 );
const K = n;
const uplo = combo[ 1 ] === 'U' ? 'upper' : 'lower';
const A = new Float64Array( K * K );
for ( let j = 0; j < K; j++ ) for ( let i = 0; i < K; i++ ) {
	const stored = uplo === 'upper' ? i <= j : i >= j;
	let v = ( 2 * r() ) - 1;
	if ( stored ) v = i === j ? 1 + ( 0.1 * r() ) : v / K;
	A[ i + ( j * K ) ] = v;
}
const left0 = combo[ 0 ] === 'L'; const Mb = left0 ? n : nr; const Nb = left0 ? nr : n; const B0 = new Float64Array( Mb * Nb );
for ( let i = 0; i < B0.length; i++ ) B0[ i ] = ( 2 * r() ) - 1;
const B = B0.slice();
const side = combo[ 0 ] === 'L' ? 'left' : 'right';
const transa = combo[ 2 ] === 'N' ? 'no-transpose' : 'transpose';
const row = lay === 'row';
const call = () => { B.set( B0 ); fn( side, uplo, transa, 'non-unit', Mb, Nb, alpha, A, row ? K : 1, row ? 1 : K, 0, B, row ? Nb : 1, row ? 1 : Mb, 0 ); };
let t0 = performance.now(); let reps = 0;
while ( performance.now() - t0 < ( n * nr <= 512 ? 1500 : 300 ) ) { call(); reps++; }
const per = ( performance.now() - t0 ) / reps;
const batch = Math.max( 1, Math.round( ( n * nr <= 512 ? 100 : 40 ) / per ) );
const res = [];
for ( let t = 0; t < ( n * nr <= 512 ? 15 : 9 ); t++ ) { t0 = performance.now(); for ( let k = 0; k < batch; k++ ) call(); res.push( ( performance.now() - t0 ) / batch ); }
res.sort( ( a, b ) => a - b );
console.log( ( res[ res.length >> 1 ] * 1000 ).toFixed( 3 ) );
