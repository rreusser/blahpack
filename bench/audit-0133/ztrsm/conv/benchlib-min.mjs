// Shared bench: run( kernel, variant, n, combo, alpha ) prints median microseconds per call.
// combo: 'all' (the 8 side x uplo x transa combos, non-unit, averaged per call) or e.g. 'LUN', 'RLT', 'LUC'.
// B is reset from a pristine copy before every call (same cost for every variant).
import { Complex128Array, Complex128, rng } from '../../common/harness.mjs';

const REPO = '../../..';
const SCR = '../../../bench/audit-0133';

export async function run( kernel, argv ) {
	const variant = argv[ 2 ] || 'current';
	const n = Number( argv[ 3 ] || 128 );
	const combo = argv[ 4 ] || 'all';
	const alphaArg = Number( argv[ 5 ] || 0.7 );
	const ROW = ( argv[ 6 ] === 'row' );
	const complex = kernel[ 0 ] === 'z';
	let path;
	if ( variant === 'current' ) path = `${REPO}/lib/blas/${kernel}/lib/base.js`;
	else if ( variant === 'ref' ) path = `${REPO}/bench/${kernel}-opt/variants/v0-reference.js`;
	else if ( variant === 'proto' ) path = `${SCR}/${kernel}/proto.js`;
	else path = variant;
	const fn = ( await import( path ) ).default;
	const r = rng( 7 );
	const w = complex ? 2 : 1;
	const M = n;
	const N = n;
	const K = n;
	const mk = ( uplo ) => {
		const A = new Float64Array( K * K * w );
		for ( let j = 0; j < K; j++ ) for ( let i = 0; i < K; i++ ) for ( let c = 0; c < w; c++ ) {
			const stored = ( uplo === 'U' ) ? ( i <= j ) : ( i >= j );
			let v = ( 2 * r() ) - 1;
			if ( stored ) v = ( i === j ) ? ( c === 0 ? 1 + ( 0.1 * r() ) : 0.05 * r() ) : ( v / K );
			A[ ( ( i + ( j * K ) ) * w ) + c ] = v;
		}
		return A;
	};
	const AU = mk( 'U' );
	const AL = mk( 'L' );
	const B0 = new Float64Array( M * N * w );
	for ( let i = 0; i < B0.length; i++ ) B0[ i ] = ( 2 * r() ) - 1;
	const B = B0.slice();
	const T = complex ? [ 'N', 'T', 'C' ] : [ 'N', 'T' ];
	let list = [];
	for ( const s of [ 'L', 'R' ] ) for ( const u of [ 'U', 'L' ] ) for ( const t of T ) list.push( s + u + t );
	if ( combo !== 'all' ) list = [ combo ];
	if ( complex && combo === 'all' ) list = list.filter( ( c ) => c[ 2 ] !== 'C' ).concat( [ 'LUC', 'RLC' ] );
	const TR = { N: 'no-transpose', T: 'transpose', C: 'conjugate-transpose' };
	const calls = list.map( ( c ) => {
		const side = c[ 0 ] === 'L' ? 'left' : 'right';
		const uplo = c[ 1 ] === 'U' ? 'upper' : 'lower';
		const transa = TR[ c[ 2 ] ];
		const A = c[ 1 ] === 'U' ? AU : AL;
		if ( complex ) {
			const Ac = new Complex128Array( A.buffer );
			const Bc = new Complex128Array( B.buffer );
			const al = new Complex128( alphaArg, alphaArg === 1 ? 0 : 0.3 );
			return () => { B.set( B0 ); ( ROW ? fn( side, uplo, transa, "non-unit", M, N, al, Ac, K, 1, 0, Bc, N, 1, 0 ) : fn( side, uplo, transa, "non-unit", M, N, al, Ac, 1, K, 0, Bc, 1, M, 0 ) ); };
		}
		return () => { B.set( B0 ); fn( side, uplo, transa, 'non-unit', M, N, alphaArg, A, 1, K, 0, B, 1, M, 0 ); };
	} );
	const once = () => { for ( const f of calls ) f(); };
	// Warm up, then size a batch to ~40 ms.
	let t0 = performance.now();
	let reps = 0;
	while ( performance.now() - t0 < 300 ) { once(); reps++; }
	const per = ( performance.now() - t0 ) / reps;
	const batch = Math.max( 1, Math.round( 15 / per ) );
	const res = [];
	for ( let t = 0; t < 25; t++ ) {
		t0 = performance.now();
		for ( let k = 0; k < batch; k++ ) once();
		res.push( ( performance.now() - t0 ) / batch / calls.length );
	}
	res.sort( ( a, b ) => a - b );
	let chk = 0;
	for ( let i = 0; i < B.length; i++ ) chk += B[ i ];
	if ( !Number.isFinite( chk ) ) throw new Error( 'non-finite B' );
	console.log( ( res[ 1 ] * 1000 ).toFixed( 3 ) );
}
