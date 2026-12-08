// Usage: node bench.mjs <current|proto|ref> <n> [op] [layout]
//   op: no-transpose (default) | transpose | conjugate-transpose ; layout: col (default) | row
// Prints one number: median microseconds per call (n-by-n complex, unit strides, alpha=(0.7,0.2), beta=(0.3,-0.1)).
import { createRequire } from 'node:module';
const require = createRequire( import.meta.url );
const Complex128 = require( '@stdlib/complex/float64/ctor' );
const Complex128Array = require( '@stdlib/array/complex128' );
const [ variant, nStr, op = 'no-transpose', layout = 'col' ] = process.argv.slice( 2 );
const paths = {
	old: new URL( './base-old.js', import.meta.url ).href, new: new URL( './new-default.js', import.meta.url ).href,
	ref: '../../../bench/zgemv-opt/variants/v0-reference.js',
	proto: new URL( './proto.js', import.meta.url ).href
};
const fn = ( await import( paths[ variant ] || new URL( './' + variant + '.js', import.meta.url ).href ) ).default;
const n = Number( nStr );
const rnd = ( k ) => new Float64Array( k ).map( () => Math.random() - 0.5 );
const A = new Complex128Array( rnd( 2 * n * n ).buffer );
const x = new Complex128Array( rnd( 2 * n ).buffer );
const y0 = rnd( 2 * n );
const yb = y0.slice();
const y = new Complex128Array( yb.buffer );
const alpha = new Complex128( 0.7, 0.2 );
const beta = new Complex128( 0.3, -0.1 );
const [ s1, s2 ] = layout === 'col' ? [ 1, n ] : [ n, 1 ];
const call = () => fn( op, n, n, alpha, A, s1, s2, 0, x, 1, 0, beta, y, 1, 0 );
let reps = 1;
for ( ;; ) { const t = performance.now(); for ( let k = 0; k < reps; k++ ) call(); if ( performance.now() - t > 20 ) break; reps *= 2; yb.set( y0 ); }
const times = [];
for ( let t = 0; t < 9; t++ ) {
	yb.set( y0 );
	const t0 = performance.now();
	for ( let k = 0; k < reps; k++ ) call();
	times.push( ( performance.now() - t0 ) * 1000 / reps );
}
times.sort( ( a, b ) => a - b );
console.log( times[ 4 ].toPrecision( 4 ) );
