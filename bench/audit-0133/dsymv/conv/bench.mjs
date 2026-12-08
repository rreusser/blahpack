// Usage: node bench.mjs <current|proto|ref> <n> [op] [layout]
//   op: upper (default) | lower ; layout: col (default) | row
// Prints one number: median microseconds per call (n-by-n symmetric, full storage, unit strides, alpha=0.7, beta=0.3).
const [ variant, nStr, op = 'upper', layout = 'col' ] = process.argv.slice( 2 );
const paths = {
	new: '../../../../lib/blas/dsymv/lib/base.js', old: new URL( './base-old.js', import.meta.url ).href, ns256: new URL( './ns256.js', import.meta.url ).href, ns1024: new URL( './ns1024.js', import.meta.url ).href,
	ref: '../../../../bench/dsymv-opt/variants/v0-reference.js',
	proto: new URL( '../proto.js', import.meta.url ).href
};
const fn = ( await import( paths[ variant ] ) ).default;
const n = Number( nStr );
const A = new Float64Array( n * n ).map( () => Math.random() - 0.5 );
const x = new Float64Array( n ).map( () => Math.random() - 0.5 );
const y0 = new Float64Array( n ).map( () => Math.random() - 0.5 );
const y = y0.slice();
const [ s1, s2 ] = layout === 'col' ? [ 1, n ] : [ n, 1 ];
const call = () => fn( op, n, 0.7, A, s1, s2, 0, x, 1, 0, 0.3, y, 1, 0 );
let reps = 1;
for ( ;; ) { const t = performance.now(); for ( let k = 0; k < reps; k++ ) call(); if ( performance.now() - t > 20 ) break; reps *= 2; y.set( y0 ); }
const times = [];
for ( let t = 0; t < 9; t++ ) {
	y.set( y0 );
	const t0 = performance.now();
	for ( let k = 0; k < reps; k++ ) call();
	times.push( ( performance.now() - t0 ) * 1000 / reps );
}
times.sort( ( a, b ) => a - b );
console.log( times[ 4 ].toPrecision( 4 ) );
