// target: lib/lapack/dormtr/test/test.dormtr.js
// expect: unitFloor
// The same floor with its arguments the other way round, and an integer 1.
function close( a, b, tol ) {
	return Math.abs( a - b ) <= tol * Math.max( 1, Math.abs( b ) );
}

export default close;
