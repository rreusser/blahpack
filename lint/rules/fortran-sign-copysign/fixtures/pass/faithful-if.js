// target: lib/lapack/dgetrf/lib/base.js
// The reference dgetrf calls no SIGN: a ternary on a zero test is a faithful IF.
function pick( x, a ) {
	return ( x >= 0.0 ) ? a : -a;
}

export default pick;
