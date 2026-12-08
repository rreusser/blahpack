// node bench1.mjs <old|new|exact> <n> <upper|lower> <N|T> <col|row>  -> median us per call (K = n)
const [ variant, ns, uplo, tr, lay ] = process.argv.slice( 2 );
const path = { old: './old-base.js', exact: './exact-base.js', new: '../../../../lib/blas/dsyr2k/lib/base.js' }[ variant ];
const fn = ( await import( new URL( path, import.meta.url ).pathname ) ).default;
const n = Number( ns ), K = n;
const trans = ( tr === 'N' ) ? 'no-transpose' : 'transpose';
let s = 7;
const rand = () => { s = ( s * 16807 ) % 2147483647; return ( 2 * s / 2147483647 ) - 1; };
const mk = ( m ) => { const b = new Float64Array( m ); for ( let i = 0; i < m; i++ ) b[ i ] = rand(); return b; };
const A = mk( n * K ), B = mk( n * K ), C = mk( n * n );
const nr = ( tr === 'N' ) ? n : K, nc = ( tr === 'N' ) ? K : n;
const [ sa1, sa2 ] = ( lay === 'col' ) ? [ 1, nr ] : [ nc, 1 ];
const [ sc1, sc2 ] = ( lay === 'col' ) ? [ 1, n ] : [ n, 1 ];
const call = () => fn( uplo, trans, n, K, 0.7, A, sa1, sa2, 0, B, sa1, sa2, 0, 0.3, C, sc1, sc2, 0 );
let t0 = performance.now(), reps = 0;
while ( performance.now() - t0 < 150 ) { call(); reps++; }
const batch = Math.max( 1, Math.round( reps * 25 / ( performance.now() - t0 ) ) );
const samples = [];
for ( let k = 0; k < 9; k++ ) { t0 = performance.now(); for ( let r = 0; r < batch; r++ ) call(); samples.push( ( performance.now() - t0 ) * 1000 / batch ); }
samples.sort( ( a, b ) => a - b );
console.log( samples[ 4 ].toPrecision( 6 ) );
