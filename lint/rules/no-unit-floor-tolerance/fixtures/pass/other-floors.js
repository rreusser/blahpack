// target: lib/lapack/dpptrf/test/test.strided.js
// A tiny floor, a max of sizes, and a max of two magnitudes are not the unit floor.
function check( actual, expected, tol, a, b, M, N ) {
	var lda = Math.max( 1, M );
	var s = Math.max( Math.abs( a ), Math.abs( b ) );
	return lda > 0 && s >= 0 && N >= 0 && Math.abs( actual - expected ) / Math.max( Math.abs( expected ), 1e-14 ) <= tol;
}

export default check;
