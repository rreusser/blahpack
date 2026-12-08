// node ab.mjs n combo alpha layout rounds  -> min us/call for old-base and cur, alternating in one process
const [ , , nArg, combo = 'all', alArg = '0.7', lay = 'col', rArg = '40' ] = process.argv;
const S = '/private/tmp/claude-501/s/791664313767/scratchpad/dtrmm';
const fns = { old: ( await import( S + '/old-base.js' ) ).default, cur: ( await import( S + '/cur.js' ) ).default };
let s = 7; const r = () => { s = ( s * 1103515245 + 12345 ) % 2147483648; return s / 2147483648; };
const n = Number( nArg ), K = n, M = n, N = n, alpha = Number( alArg );
const mk = ( u ) => { const A = new Float64Array( K * K ); for ( let j = 0; j < K; j++ ) for ( let i = 0; i < K; i++ ) { const st = u === 'U' ? i <= j : i >= j; A[ i + j * K ] = st ? ( i === j ? 1 + 0.1 * r() : ( 2 * r() - 1 ) / K ) : 2 * r() - 1; } return A; };
const AU = mk( 'U' ), AL = mk( 'L' );
const B0 = new Float64Array( M * N ).map( () => 2 * r() - 1 ); const B = B0.slice();
let list = []; for ( const a of 'LR' ) for ( const u of 'UL' ) for ( const t of 'NT' ) list.push( a + u + t );
if ( combo !== 'all' ) list = [ combo ];
const sa1 = lay === 'col' ? 1 : K, sa2 = lay === 'col' ? K : 1, sb1 = lay === 'col' ? 1 : N, sb2 = lay === 'col' ? M : 1;
const mkcalls = ( fn ) => list.map( ( c ) => { const side = c[ 0 ] === 'L' ? 'left' : 'right', uplo = c[ 1 ] === 'U' ? 'upper' : 'lower', tr = c[ 2 ] === 'N' ? 'no-transpose' : 'transpose', A = c[ 1 ] === 'U' ? AU : AL; return () => { B.set( B0 ); fn( side, uplo, tr, 'non-unit', M, N, alpha, A, sa1, sa2, 0, B, sb1, sb2, 0 ); }; } );
const C = { old: mkcalls( fns.old ), cur: mkcalls( fns.cur ) };
const once = ( k ) => { for ( const f of C[ k ] ) f(); };
let t0 = performance.now(), reps = 0; while ( performance.now() - t0 < 400 ) { once( 'old' ); once( 'cur' ); reps++; }
const batch = Math.max( 1, Math.round( 10 / ( ( performance.now() - t0 ) / reps / 2 ) ) );
const best = { old: Infinity, cur: Infinity };
for ( let i = 0; i < Number( rArg ); i++ ) for ( const k of ( i % 2 ? [ 'old', 'cur' ] : [ 'cur', 'old' ] ) ) { t0 = performance.now(); for ( let b = 0; b < batch; b++ ) once( k ); best[ k ] = Math.min( best[ k ], ( performance.now() - t0 ) / batch / list.length * 1000 ); }
console.log( `n=${n} ${combo} a=${alpha} ${lay}: old=${best.old.toFixed( 3 )} new=${best.cur.toFixed( 3 )} ratio=${( best.cur / best.old ).toFixed( 3 )}` );
