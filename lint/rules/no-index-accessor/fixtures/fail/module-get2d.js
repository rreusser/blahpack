// target: lib/lapack/dlaqr5/lib/base.js
// expect: accessor
// A module-level helper taking the array, strides and offset (dlaqr5's `get2d`).
function get2d( A, sA1, sA2, oA, i, j ) {
	return A[ oA + ( ( i - 1 ) * sA1 ) + ( ( j - 1 ) * sA2 ) ];
}

export default get2d;
