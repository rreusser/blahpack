// target: lib/lapack/zptrfs/lib/base.js
// expect: naive
function abs( v, k ) {
	return Math.sqrt( v[ k ] * v[ k ] + v[ k + 1 ] * v[ k + 1 ] );
}

export default abs;
