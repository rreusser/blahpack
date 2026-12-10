// target: lib/lapack/zfoo/lib/ndarray.js
// Wrappers may allocate.
function zfoo( re, im ) {
	const x = new Complex128Array( 1 );
	return new Complex128( re + x.length, im );
}

export default zfoo;
