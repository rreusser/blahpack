// target: lib/lapack/zlansf/lib/base.js
// expect: accessor
// An RFP accessor whose stride multiplies a nested sum (zlansf's `cab`).
function zlansf( N, Av, oA, sa, lda ) {
	var j;
	var s = 0.0;
	function cab( ii, jj ) {
		const p = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
		return Math.abs( Av[ p ] ) + Math.abs( Av[ p + 1 ] );
	}
	for ( j = 0; j < N; j++ ) {
		s += cab( j, j );
	}
	return s;
}

export default zlansf;
