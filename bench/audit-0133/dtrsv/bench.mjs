// usage: node bench.mjs <current|proto|ref|old> <n> [upper|lower] [no-transpose|transpose] [col|row]
// prints the median microseconds per call over 11 timed batches (non-unit diag, strideX 1; x reset each call).
const K = 'dtrsv';
const REPO = '../../..';
const DIR = '../../../bench/audit-0133/' + K;
const [ v, ns, uplo = 'upper', trans = 'no-transpose', lay = 'col' ] = process.argv.slice( 2 );
const n = +ns;
const file = { current: REPO + '/lib/blas/' + K + '/lib/base.js', ref: REPO + '/bench/' + K + '-opt/variants/v0-reference.js', proto: DIR + '/proto.js', old: DIR + '/old/base.js' }[ v ];
const f = ( await import( file ) ).default;
const A = new Float64Array( n * n );
for ( let i = 0; i < n * n; i++ ) A[ i ] = ( 2 * Math.random() - 1 ) / n;
for ( let i = 0; i < n; i++ ) A[ i * ( n + 1 ) ] = 1 + Math.random();
const sa1 = lay === 'col' ? 1 : n, sa2 = lay === 'col' ? n : 1;
const x0 = new Float64Array( n );
for ( let i = 0; i < n; i++ ) x0[ i ] = 2 * Math.random() - 1;
const x = new Float64Array( n );
let sink = 0;
const reps = Math.max( 1, Math.round( 4e6 / ( n * n + 50 ) ) );
const run = () => { for ( let r = 0; r < reps; r++ ) { x.set( x0 ); f( uplo, trans, 'non-unit', n, A, sa1, sa2, 0, x, 1, 0 ); sink += x[ 0 ]; } };
for ( let w = 0; w < 4; w++ ) run();
const t = [];
for ( let k = 0; k < 11; k++ ) { const t0 = process.hrtime.bigint(); run(); t.push( Number( process.hrtime.bigint() - t0 ) / 1e3 / reps ); }
t.sort( ( a, b ) => a - b );
if ( sink === 42 ) console.error( sink );
console.log( t[ 5 ].toFixed( 4 ) );
