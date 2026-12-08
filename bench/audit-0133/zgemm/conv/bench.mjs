// usage: node bench.mjs <current|proto|ref> <n> [NN|NT|NC|TN|CN|CC|...] [col|row]
// Prints the median microseconds per call of an n x n x n zgemm (alpha=(0.7,0.2), beta=(0.9,-0.1)).
const ROOT = '../../../..';
const V = { current: ROOT + '/lib/blas/zgemm/lib/base.js', old: new URL( './old-base.js', import.meta.url ).pathname, ref: ROOT + '/bench/zgemm-opt/variants/v0-reference.js' };
const Complex128Array = ( await import( ROOT + '/node_modules/@stdlib/array/complex128/lib/index.js' ) ).default;
const Complex128 = ( await import( ROOT + '/node_modules/@stdlib/complex/float64/ctor/lib/index.js' ) ).default;
const [ variant, ns, tr = 'NN', layout = 'col' ] = process.argv.slice( 2 );
const f = ( await import( V[ variant ] ) ).default;
const n = +ns;
const T = { N: 'no-transpose', T: 'transpose', C: 'conjugate-transpose' };
let s = 1;
const rand = ( k ) => { const a = new Float64Array( 2 * k ); for ( let i = 0; i < 2 * k; i++ ) { s = ( s * 16807 ) % 2147483647; a[ i ] = ( s / 2147483647 ) - 0.5; } return a; };
const A = new Complex128Array( rand( n * n ).buffer ); const B = new Complex128Array( rand( n * n ).buffer );
const C0 = rand( n * n ); const Cf = C0.slice(); const C = new Complex128Array( Cf.buffer );
const [ s1, s2 ] = layout === 'col' ? [ 1, n ] : [ n, 1 ];
const alpha = new Complex128( 0.7, 0.2 ); const beta = new Complex128( 0.9, -0.1 );
const run = () => f( T[ tr[ 0 ] ], T[ tr[ 1 ] ], n, n, n, alpha, A, s1, s2, 0, B, s1, s2, 0, beta, C, s1, s2, 0 );
let t0 = performance.now(); let reps = 0;
while ( performance.now() - t0 < 200 ) { Cf.set( C0 ); run(); reps++; }
const per = Math.max( 1, Math.round( reps * 25 / ( performance.now() - t0 ) ) );
const samples = [];
for ( let k = 0; k < 9; k++ ) {
	Cf.set( C0 );
	t0 = performance.now();
	for ( let r = 0; r < per; r++ ) run();
	samples.push( ( performance.now() - t0 ) * 1000 / per );
}
samples.sort( ( a, b ) => a - b );
console.log( samples[ 4 ].toPrecision( 4 ) );
