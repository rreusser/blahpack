// node bench.mjs <old|new> <n> <upper|lower> <N|C> <col|row>  -> median microseconds per call (K = n)
import Complex128Array from '../../../../node_modules/@stdlib/array/complex128/lib/index.js';
const [ v, ns, uplo, tr, lay ] = process.argv.slice( 2 );
const fn = ( await import( v === 'old' ? './old-base.js' : ( v === 'new' ? '../../../../lib/blas/zherk/lib/base.js' : v ) ) ).default;
const n = Number( ns ), K = n;
let s = 7;
const rand = () => { s = ( s * 16807 ) % 2147483647; return ( 2 * s / 2147483647 ) - 1; };
const mk = ( m ) => { const b = new Float64Array( 2 * m ); for ( let i = 0; i < b.length; i++ ) b[ i ] = rand(); return new Complex128Array( b.buffer ); };
const A = mk( n * K ), C = mk( n * n );
const trans = ( tr === 'N' ) ? 'no-transpose' : 'conjugate-transpose';
const R = ( tr === 'N' ) ? n : K, Cc = ( tr === 'N' ) ? K : n;
const [ a1, a2 ] = ( lay === 'col' ) ? [ 1, R ] : [ Cc, 1 ];
const [ c1, c2 ] = ( lay === 'col' ) ? [ 1, n ] : [ n, 1 ];
const call = () => fn( uplo, trans, n, K, 0.7, A, a1, a2, 0, 0.3, C, c1, c2, 0 );
let t0 = performance.now(), reps = 0;
while ( performance.now() - t0 < 150 ) { call(); reps++; }
const batch = Math.max( 1, Math.round( reps * 25 / ( performance.now() - t0 ) ) );
const samples = [];
for ( let k = 0; k < 9; k++ ) { t0 = performance.now(); for ( let r = 0; r < batch; r++ ) call(); samples.push( ( performance.now() - t0 ) * 1000 / batch ); }
samples.sort( ( a, b ) => a - b );
console.log( samples[ 4 ].toPrecision( 6 ) );
