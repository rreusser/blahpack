// target: lib/lapack/dfoo/lib/ndarray.js
// Wrappers may allocate.
function dfoo( N ) {
	const info = new Int32Array( 1 );
	return info[ 0 ] + N;
}

export default dfoo;
