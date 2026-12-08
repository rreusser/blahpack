// node bench.mjs <current|proto|ref> <n> [upper|lower] [N|T]   -> median microseconds per call (col-major, K = n)
import Complex128Array from '../../../../node_modules/@stdlib/array/complex128/lib/index.js';
import Complex128 from '../../../../node_modules/@stdlib/complex/float64/ctor/lib/index.js';
export async function main( kernel, dir ) {
	const R = '../../../..';
	const [ variant, ns, uplo = 'upper', tr = 'N' ] = process.argv.slice( 2 );
	const path = { current: `${R}/lib/blas/${kernel}/lib/base.js`, proto: `${dir}/proto.mjs`, nows: `${dir}/proto-nows.mjs`, ref: `${R}/bench/${kernel}-opt/variants/v0-reference.js`, exact: `${dir}/ref.mjs`, old: `${dir}/old-base.js`, new: `${R}/lib/blas/${kernel}/lib/base.js`, rowold: `${dir}/old-base.js`, rownew: `${R}/lib/blas/${kernel}/lib/base.js` }[ variant ];
	const fn = ( await import( path ) ).default;
	const n = Number( ns ), K = n;
	const cx = kernel[ 0 ] === 'z', two = kernel.endsWith( '2k' );
	const trans = ( tr === 'N' ) ? 'no-transpose' : ( cx ? 'conjugate-transpose' : 'transpose' );
	const ne = cx ? 2 : 1;
	let s = 7;
	const rand = () => { s = ( s * 16807 ) % 2147483647; return ( 2 * s / 2147483647 ) - 1; };
	const mk = ( m ) => { const b = new Float64Array( m * ne ); for ( let i = 0; i < b.length; i++ ) b[ i ] = rand(); return cx ? new Complex128Array( b.buffer ) : b; };
	const A = mk( n * K ), B = two ? mk( n * K ) : null, C = mk( n * n );
	const lda = ( tr === 'N' ) ? n : K;
	const alpha = ( kernel === 'zher2k' ) ? new Complex128( 0.7, -0.2 ) : 0.7;
	const beta = 0.3;
	const call = two ?
		( variant.startsWith( "row" ) ? () => fn( uplo, trans, n, K, alpha, A, lda, 1, 0, B, lda, 1, 0, beta, C, n, 1, 0 ) : () => fn( uplo, trans, n, K, alpha, A, 1, lda, 0, B, 1, lda, 0, beta, C, 1, n, 0 ) ) :
		() => fn( uplo, trans, n, K, alpha, A, 1, lda, 0, beta, C, 1, n, 0 );
	// warm up and calibrate a batch of >= ~25 ms
	let t0 = performance.now(), reps = 0;
	while ( performance.now() - t0 < 150 ) { call(); reps++; }
	const batch = Math.max( 1, Math.round( reps * 25 / ( performance.now() - t0 ) ) );
	const samples = [];
	for ( let k = 0; k < 9; k++ ) {
		t0 = performance.now();
		for ( let r = 0; r < batch; r++ ) call();
		samples.push( ( performance.now() - t0 ) * 1000 / batch );
	}
	samples.sort( ( a, b ) => a - b );
	console.log( samples[ 4 ].toPrecision( 6 ) );
}
