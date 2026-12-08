// usage: node bench.mjs <current|proto|proto2|ref> <n> [stride]
// prints the median microseconds per call over 11 timed batches (stride 1 default, uniform data in [-1,1]).
const K = 'dnrm2';
const REPO = '../../..';
const DIR = '../../../bench/audit-0133/' + K;
const v = process.argv[ 2 ], n = +process.argv[ 3 ], stride = +( process.argv[ 4 ] || 1 );
const file = { current: REPO + '/lib/blas/' + K + '/lib/base.js', ref: REPO + '/bench/' + K + '-opt/variants/v0-reference.js', proto: DIR + '/proto.js', proto1: DIR + '/proto1.js', proto2: DIR + '/proto2.js' }[ v ];
const f = ( await import( file ) ).default;
const CPLX = K === 'dznrm2';
const len = n * stride * ( CPLX ? 2 : 1 );
const d = new Float64Array( len );
for ( let i = 0; i < len; i++ ) d[ i ] = 2 * Math.random() - 1;
let x = d;
if ( CPLX ) { const C = ( await import( REPO + '/node_modules/@stdlib/array/complex128/lib/index.js' ) ).default; x = new C( d.buffer ); }
let sink = 0;
const reps = Math.max( 1, Math.round( 2e6 / n ) );
for ( let w = 0; w < 5; w++ ) for ( let r = 0; r < reps; r++ ) sink += f( n, x, stride, 0 );
const t = [];
for ( let k = 0; k < 11; k++ ) {
	const t0 = process.hrtime.bigint();
	for ( let r = 0; r < reps; r++ ) sink += f( n, x, stride, 0 );
	t.push( Number( process.hrtime.bigint() - t0 ) / 1e3 / reps );
}
t.sort( ( a, b ) => a - b );
if ( sink === 42 ) console.error( sink );
console.log( t[ 5 ].toFixed( 4 ) );
