// target: lib/lapack/dfoo/lib/base.js
// expect: scratch
// A literal array built on every call.
function dfoo( N ) {
	const iseed = new Int32Array( [ 1, 1, 1, 1 ] );
	return iseed[ 0 ] + N;
}

export default dfoo;
