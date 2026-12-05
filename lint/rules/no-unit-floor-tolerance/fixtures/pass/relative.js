// target: lib/lapack/dgerfs/test/test.strided.js
// Relative to |expected|, with 1 only when expected is exactly 0.
function assertClose( actual, expected, tol ) {
	return Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ) <= tol;
}

export default assertClose;
