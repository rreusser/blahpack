// node bench.mjs <old|new> <n> <upper|lower> <N|T> <col|row> [zeros]  -> median us/call (K = n)
const [ v, ns, uplo, tr, lay, zf ] = process.argv.slice( 2 );
const fn = ( await import( { old: './old-base.mjs', proto: '../proto.mjs', nows: '../proto-nows.mjs', exp: './exp.mjs', exp2: './exp2.mjs', exp3: './exp3.mjs', exp4: './exp4.mjs', exp5: './exp5.mjs', exp6: './exp6.mjs', exp7: './exp7.mjs', exp8: './exp8.mjs', exp9: './exp9.mjs', ref: '../ref.mjs', v0: '../../../dsyrk-opt/variants/v0-reference.js' }[ v ] || '../../../../lib/blas/dsyrk/lib/base.js' ) ).default;
const n = Number( ns ), K = n;
let s = 7;
const rand = () => { s = ( s * 16807 ) % 2147483647; return ( 2 * s / 2147483647 ) - 1; };
const mk = ( m ) => { const b = new Float64Array( m ); for ( let i = 0; i < m; i++ ) b[ i ] = ( zf && rand() < Number( zf ) - 1 ) ? 0 : rand(); return b; };
const A = mk( n * K ), C = mk( n * n );
const nra = ( tr === 'N' ) ? n : K, nca = ( tr === 'N' ) ? K : n;
const [ sa1, sa2 ] = ( lay === 'col' ) ? [ 1, nra ] : [ nca, 1 ];
const [ sc1, sc2 ] = ( lay === 'col' ) ? [ 1, n ] : [ n, 1 ];
const trans = ( tr === 'N' ) ? 'no-transpose' : 'transpose';
const call = () => fn( uplo, trans, n, K, 0.7, A, sa1, sa2, 0, 0.3, C, sc1, sc2, 0 );
let t0 = performance.now(), reps = 0;
while ( performance.now() - t0 < 150 ) { call(); reps++; }
const batch = Math.max( 1, Math.round( reps * 25 / ( performance.now() - t0 ) ) );
const samples = [];
for ( let k = 0; k < 9; k++ ) { t0 = performance.now(); for ( let r = 0; r < batch; r++ ) call(); samples.push( ( performance.now() - t0 ) * 1000 / batch ); }
samples.sort( ( a, b ) => a - b );
console.log( samples[ 4 ].toPrecision( 6 ) );
