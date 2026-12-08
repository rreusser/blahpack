// usage: node bench.mjs <current|proto|ref> <n> [NN|NT|TN|TT] [col|row]
// Prints the median microseconds per call of an n x n x n dgemm (alpha=0.7, beta=0.9).
const ROOT = '../../..';
const V = { current: ROOT + '/lib/blas/dgemm/lib/base.js', proto: new URL( './proto.js', import.meta.url ).pathname, 'proto-inline': new URL( './proto-inline.js', import.meta.url ).pathname, ref: ROOT + '/bench/dgemm-opt/variants/v0-reference.js' };
const [ variant, ns, tr = 'NN', layout = 'col' ] = process.argv.slice( 2 );
const f = ( await import( V[ variant ] ) ).default;
const n = +ns;
const ta = tr[ 0 ] === 'N' ? 'no-transpose' : 'transpose';
const tb = tr[ 1 ] === 'N' ? 'no-transpose' : 'transpose';
let s = 1;
const rand = ( k ) => { const a = new Float64Array( k ); for ( let i = 0; i < k; i++ ) { s = ( s * 16807 ) % 2147483647; a[ i ] = ( s / 2147483647 ) - 0.5; } return a; };
const A = rand( n * n ); const B = rand( n * n ); const C0 = rand( n * n ); const C = C0.slice();
const [ s1, s2 ] = layout === 'col' ? [ 1, n ] : [ n, 1 ];
const run = () => f( ta, tb, n, n, n, 0.7, A, s1, s2, 0, B, s1, s2, 0, 0.9, C, s1, s2, 0 );
let t0 = performance.now(); let reps = 0;
while ( performance.now() - t0 < 200 ) { C.set( C0 ); run(); reps++; }
const per = Math.max( 1, Math.round( reps * 25 / ( performance.now() - t0 ) ) );
const samples = [];
for ( let k = 0; k < 9; k++ ) {
	C.set( C0 );
	t0 = performance.now();
	for ( let r = 0; r < per; r++ ) run();
	samples.push( ( performance.now() - t0 ) * 1000 / per );
}
samples.sort( ( a, b ) => a - b );
console.log( samples[ 4 ].toPrecision( 4 ) );
