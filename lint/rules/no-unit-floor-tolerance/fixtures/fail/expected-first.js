// target: lib/lapack/dgerfs/test/test.strided.js
// expect: unitFloor
// The usual helper: an absolute check whenever |expected| < 1.
function assertClose( actual, expected, tol ) {
	return Math.abs( actual - expected ) / Math.max( Math.abs( expected ), 1.0 ) <= tol;
}

export default assertClose;
