const f = ( await import( '/private/tmp/claude-501/s/791664313767/scratchpad/dgemm-old.js' ) ).default;
const n = +process.argv[ 2 ];
let s = 1;
const rand = ( k ) => { const a = new Float64Array( k ); for ( let i = 0; i < k; i++ ) { s = ( s * 16807 ) % 2147483647; a[ i ] = ( s / 2147483647 ) - 0.5; } return a; };
const A = rand( n * n ); const B = rand( n * n ); const C0 = rand( n * n ); const C = C0.slice();
const run = () => f( 'no-transpose', 'no-transpose', n, n, n, 0.7, A, 1, n, 0, B, 1, n, 0, 0.9, C, 1, n, 0 );
let t0 = performance.now(); let reps = 0;
while ( performance.now() - t0 < 200 ) { C.set( C0 ); run(); reps++; }
const per = Math.max( 1, Math.round( reps * 25 / ( performance.now() - t0 ) ) );
const samples = [];
for ( let k = 0; k < 9; k++ ) { C.set( C0 ); t0 = performance.now(); for ( let r = 0; r < per; r++ ) run(); samples.push( ( performance.now() - t0 ) * 1000 / per ); }
samples.sort( ( a, b ) => a - b ); console.log( samples[ 4 ].toPrecision( 4 ) );
