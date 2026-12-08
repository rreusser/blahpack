// node zbench.mjs <impl> <n> <mode>   mode: rand | zero (A,B in {+-0,+-1}, C = -0, beta = 1: every result exact, many zeros)
const R = '../../../..';
const impl = process.argv[2], n = +process.argv[3], mode = process.argv[4];
const f = ( await import( impl === 'old' ? './old-base.js' : R + '/lib/blas/dsyr2k/lib/base.js' ) ).default;
const K = n; let s = 7;
const rnd = () => ( s = ( s * 16807 ) % 2147483647 ) / 2147483647;
const v = [ 0, -0, 1, -1, -0, 0, 0, -0 ];
const A = new Float64Array( n * K ).map( () => mode === 'zero' ? v[ ( rnd() * 8 ) | 0 ] : rnd() - 0.5 );
const B = new Float64Array( n * K ).map( () => mode === 'zero' ? v[ ( rnd() * 8 ) | 0 ] : rnd() - 0.5 );
const C = new Float64Array( n * n );
const reps = Math.max( 1, Math.round( 4e8 / ( n * n * K * 2 ) ) );
let zeros = 0;
for ( let r = 0; r < 3; r++ ) { C.fill( mode === 'zero' ? -0 : 0.5 ); f( 'lower', 'no-transpose', n, K, 1.0, A, 1, n, 0, B, 1, n, 0, 1.0, C, 1, n, 0 ); }
for ( let k = 0; k < n * n; k++ ) if ( C[ k ] === 0 ) zeros++;
const t0 = performance.now();
for ( let r = 0; r < reps; r++ ) { C.fill( mode === 'zero' ? -0 : 0.5 ); f( 'lower', 'no-transpose', n, K, 1.0, A, 1, n, 0, B, 1, n, 0, 1.0, C, 1, n, 0 ); }
console.log( impl, n, mode, ( ( performance.now() - t0 ) / reps ).toFixed( 4 ), 'ms/call', 'zero frac', ( zeros / ( n * n ) ).toFixed( 3 ) );
