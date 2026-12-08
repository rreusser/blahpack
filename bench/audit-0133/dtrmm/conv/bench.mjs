// node bench.mjs <path> <n> <combo|all> <alpha> <col|row>
const [ , , path, nArg, combo = 'all', alArg = '0.7', lay = 'col' ] = process.argv;
const fn = ( await import( path ) ).default;
let s = 7; const r = () => { s = ( s * 1103515245 + 12345 ) % 2147483648; return s / 2147483648; };
const n = Number( nArg ), K = n, M = n, N = n, alpha = Number( alArg );
const mk = ( u ) => { const A = new Float64Array( K * K ); for ( let j = 0; j < K; j++ ) for ( let i = 0; i < K; i++ ) { const st = u === 'U' ? i <= j : i >= j; A[ i + j * K ] = st ? ( i === j ? 1 + 0.1 * r() : ( 2 * r() - 1 ) / K ) : 2 * r() - 1; } return A; };
const AU = mk( 'U' ), AL = mk( 'L' );
const B0 = new Float64Array( M * N ).map( () => 2 * r() - 1 ); const B = B0.slice();
let list = []; for ( const a of 'LR' ) for ( const u of 'UL' ) for ( const t of 'NT' ) list.push( a + u + t );
if ( combo !== 'all' ) list = [ combo ];
const sa1 = lay === 'col' ? 1 : K, sa2 = lay === 'col' ? K : 1, sb1 = lay === 'col' ? 1 : N, sb2 = lay === 'col' ? M : 1;
const calls = list.map( ( c ) => { const side = c[ 0 ] === 'L' ? 'left' : 'right', uplo = c[ 1 ] === 'U' ? 'upper' : 'lower', tr = c[ 2 ] === 'N' ? 'no-transpose' : 'transpose', A = c[ 1 ] === 'U' ? AU : AL; return () => { B.set( B0 ); fn( side, uplo, tr, 'non-unit', M, N, alpha, A, sa1, sa2, 0, B, sb1, sb2, 0 ); }; } );
const once = () => { for ( const f of calls ) f(); };
let t0 = performance.now(), reps = 0; while ( performance.now() - t0 < 300 ) { once(); reps++; }
const batch = Math.max( 1, Math.round( 40 / ( ( performance.now() - t0 ) / reps ) ) );
const res = []; for ( let t = 0; t < 9; t++ ) { t0 = performance.now(); for ( let k = 0; k < batch; k++ ) once(); res.push( ( performance.now() - t0 ) / batch / calls.length ); }
res.sort( ( a, b ) => a - b ); console.log( ( res[ 4 ] * 1000 ).toFixed( 3 ) );
