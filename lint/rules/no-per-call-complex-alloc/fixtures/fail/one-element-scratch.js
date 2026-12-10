// target: lib/lapack/zfoo/lib/base.js
// expect: scratch
// One-element scratch allocated on every call.
function zfoo( N ) {
	const tau = new Complex128Array( 1 );
	return tau;
}

export default zfoo;
