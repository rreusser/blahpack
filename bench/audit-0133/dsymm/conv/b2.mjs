// usage: node bench.mjs <current|proto|ref> <n> [LU|LL|RU|RL] [col|row]
// Prints the median microseconds per call of an n x n dsymm (alpha=0.7, beta=0.9).
const D = new URL( './', import.meta.url ).pathname;
const V = { old: D + 'old.js', conv: D + 'base.js', e1: D + 'e1.js', e2: D + 'e2.js', e3: D + 'e3.js', e4: D + 'e4.js', e5: D + 'e5.js', e6: D + 'e6.js', e7: D + 'e7.js', proto: D + '../proto.js' };
const [ variant, ns, su = 'LU', layout = 'col' ] = process.argv.slice( 2 );
const f = ( await import( V[ variant ] ) ).default;
const n = +ns;
const side = su[ 0 ] === 'L' ? 'left' : 'right';
const uplo = su[ 1 ] === 'U' ? 'upper' : 'lower';
let s = 1;
const rand = ( k ) => { const a = new Float64Array( k ); for ( let i = 0; i < k; i++ ) { s = ( s * 16807 ) % 2147483647; a[ i ] = ( s / 2147483647 ) - 0.5; } return a; };
const A = rand( n * n ); const B = rand( n * n ); const C0 = rand( n * n ); const C = C0.slice();
const [ s1, s2 ] = layout === 'col' ? [ 1, n ] : [ n, 1 ];
const run = () => f( side, uplo, n, n, 0.7, A, s1, s2, 0, B, s1, s2, 0, 0.9, C, s1, s2, 0 );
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
