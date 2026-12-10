// target: lib/blas/dtrmv/lib/base.js
// A short function whose statements are loops is a kernel, not an accessor.
function upperColumns( N, A, strideA1, strideA2, offsetA, x ) {
	var j;
	for ( j = 0; j < N; j++ ) {
		x[ j ] *= A[ offsetA + ( j * strideA1 ) + ( j * strideA2 ) ];
	}
}

export default upperColumns;
