// target: lib/lapack/dlaqr0/lib/base.js
// expect: accessor
// A nested 1-based accessor over the enclosing function's strides (dlaqr0's `hij` before ticket 0164).
function dlaqr0( N, H, strideH1, strideH2, offsetH ) {
	var s = 0.0;
	var j;
	function hij( r, c ) {
		return offsetH + ( ( r - 1 ) * strideH1 ) + ( ( c - 1 ) * strideH2 );
	}
	for ( j = 1; j <= N; j++ ) {
		s += H[ hij( j, j ) ];
	}
	return s;
}

export default dlaqr0;
